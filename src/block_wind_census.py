#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""block_wind_census.py —— 块级格点风普查（不碰影像）

为什么必须做
------------
我们此前把「一景」当成「一个风速」，风带普查用的是整帧标量 `wind_ms` / `w_t0_ms`。
实测两景证明这个假设不成立：

    景 AC3C   ：wind_ms = 4.13，而块级格点风 1.34 / 2.0 / 2.0
    景 015491 ：wind_ms = 17.03，而块级格点风 7.46（帧内极差 17.38）

`patch_wind_grid.py` 的源码里本来就写着「整帧标量会引入污染，配对必须用
wind_grid_ms」——我们在风带普查时用错了列。于是「1,249 个油块中 99.1% 在
8 m/s 以下」这条统计**口径不成立，必须用块级风重算**。

本脚本做什么
------------
1. 读 `pangaea_980773_meta.tsv`，按 `(Sentinel_ID, patch_name)` 归并成块，取四角
   坐标算块中心（与 `build_blocks.py` 同一套归并规则）；
2. 从产品名解析过境 UTC（复用 `patch_wind_grid.py` 的 `scene_utc`/`nearest_hour`）；
3. 把块中心量化到 0.25° 格点，按格点批量向 Open-Meteo（ERA5 存档）取 10 m 风速；
4. 给每个块配一个**当地风**，顺带记下该格点的 `elevation`（陆地代理）；
5. 按风带统计块数 / 油块数 / 无油块数，并报**每个景的块覆盖了几个风带**。

判读规则（先写死，看到数不得改）
--------------------------------
  高风段油块 ≥ 每箱门槛  → 之前的低风结论是口径造成的假象 ⇒ 边界结论撤回，
                            用 PANGAEA 自身即可做跨风带审计，不必换数据集
  高风段仍 < 门槛        → 低风是真事实，只是数字要改 ⇒ 终判保留、数字更新
  海面格点也跨多带       → 风带应按**块**而非**景**定义 ⇒ 分箱口径升级

三条必须随结果一起报的限制
--------------------------
· `elevation` 只是陆地**代理**（海平面陆地会被漏判），本脚本只标不计权；
· ERA5 0.25°（≈25 km）会平滑小尺度风场，10 m 风也不是 SAR 面风；
· 抓取需要联网；缓存后重跑不再消耗请求。

用法
----
  python block_wind_census.py --dry-run                    # 只报要做多少次请求
  python block_wind_census.py                              # 真实抓取 + 普查
  python block_wind_census.py --self-test                  # 合成数据，不联网
  python block_wind_census.py --bin-edges "3,8,12,16" --target-pos 30

输出
----
  results/block_wind.csv              逐块：场景风 / 格点风 / elevation / 标签 / 格点
  results/block_wind_census.txt       每箱块数、跨带统计、判读
  results/_om_cache/*.json            Open-Meteo 原始缓存（可删，重跑会重建）
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import json
import math
import os
import re
import sys
import urllib.parse
import urllib.request


def _rel_path(p):
    """对外展示路径统一相对项目根（物理条件化感知/），避免输出机绝对盘符。"""
    s = str(p)
    if not os.path.isabs(s):
        return s.replace("\\", "/")
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    try:
        return os.path.relpath(s, root).replace("\\", "/")
    except ValueError:
        return s

CELL = 0.25
CELLS_PER_REQ = 10          # 每次请求的格点数（多坐标 + 整年时段）
CACHE_TAG = "v1"


def norm_scene(s):
    s = (s or "").strip()
    return s[:-5] if s.upper().endswith(".SAFE") else s


def parse_header(cells):
    out = []
    for c in cells:
        m = re.search(r"\(([^)]+)\)\s*$", c.strip())
        out.append(m.group(1) if m else c.strip())
    return out


def quantize(lat, lon):
    return (round(round(lat / CELL) * CELL, 4), round(round(lon / CELL) * CELL, 4))


def scene_utc(scene_id):
    m = re.search(r"(\d{4})(\d{2})(\d{2})T(\d{2})(\d{2})(\d{2})", scene_id or "")
    if not m:
        return None
    y, mo, d, hh, mi, ss = m.groups()
    return f"{y}-{mo}-{d}T{hh}:{mi}:{ss}"


def nearest_hour(utc):
    try:
        d = utc[0:10]
        hh, mi = int(utc[11:13]), int(utc[14:16])
    except (ValueError, IndexError):
        return None, None
    if mi >= 30:
        hh = min(23, hh + 1)
    return d, hh


# ------------------------------------------------------------------ 读 meta
def read_blocks(meta_path):
    """返回 [(scene, patch_name, has_obj, clat, clon)]"""
    with open(meta_path, "r", encoding="utf-8") as fh:
        lines = fh.readlines()
    hdr_i = None
    for i, ln in enumerate(lines):
        if ln.startswith("Image set"):
            hdr_i = i
            break
    if hdr_i is None:
        sys.exit("[FATAL] meta tsv 找不到表头行（应以 'Image set' 开头）")
    hdr = parse_header(lines[hdr_i].rstrip("\n").split("\t"))
    idx = {n: k for k, n in enumerate(hdr)}
    need = ["Sentinel_ID", "patch_name", "obj_ul_lon",
            "patch_ul_lon", "patch_ul_lat", "patch_ur_lon", "patch_ur_lat",
            "patch_br_lon", "patch_br_lat", "patch_bl_lon", "patch_bl_lat"]
    miss = [n for n in need if n not in idx]
    if miss:
        sys.exit(f"[FATAL] meta tsv 缺列：{miss}")

    blocks = {}
    for ln in lines[hdr_i + 1:]:
        if not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < len(hdr):
            f += [""] * (len(hdr) - len(f))
        scene = norm_scene(f[idx["Sentinel_ID"]])
        pname = f[idx["patch_name"]].strip()
        if not scene or not pname:
            continue
        try:
            lons = [float(f[idx[c]]) for c in
                    ("patch_ul_lon", "patch_ur_lon", "patch_br_lon", "patch_bl_lon")]
            lats = [float(f[idx[c]]) for c in
                    ("patch_ul_lat", "patch_ur_lat", "patch_br_lat", "patch_bl_lat")]
        except ValueError:
            continue
        has_obj = bool(f[idx["obj_ul_lon"]].strip())
        k = (scene, pname)
        prev = blocks.get(k)
        blocks[k] = dict(has_obj=(prev["has_obj"] if prev else False) or has_obj,
                         clat=sum(lats) / 4.0, clon=sum(lons) / 4.0)
    return [(s, p, b["has_obj"], b["clat"], b["clon"]) for (s, p), b in blocks.items()]


def read_manifest(path):
    """景 → (w_t0_ms, name_safe)"""
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            k = norm_scene(r.get("name_safe") or r.get("scene_id") or "")
            try:
                w = float(r["w_t0_ms"])
            except (KeyError, TypeError, ValueError):
                continue
            if k:
                out[k] = w
    return out


# ------------------------------------------------------------------ 抓风
def om_fetch_cells(cells, d0, d1, cache_dir, timeout=90):
    """批量取多个格点的 wind_speed_10m（整段日期）。返回 {(lat,lon): {date:hour: v}},
    以及 {(lat,lon): elevation}。带磁盘缓存。"""
    os.makedirs(cache_dir, exist_ok=True)
    tag = hashlib.sha1(
        ("|".join(f"{a:.4f},{b:.4f}" for a, b in cells) + f"*{d0}*{d1}*{CACHE_TAG}")
        .encode("utf-8")).hexdigest()[:16]
    cpath = os.path.join(cache_dir, f"cells_{tag}.json")
    if os.path.exists(cpath):
        with open(cpath, "r", encoding="utf-8") as fh:
            js = json.load(fh)
    else:
        q = urllib.parse.urlencode({
            "latitude": ",".join(f"{a:.4f}" for a, _ in cells),
            "longitude": ",".join(f"{b:.4f}" for _, b in cells),
            "start_date": d0, "end_date": d1,
            "hourly": "wind_speed_10m", "wind_speed_unit": "ms", "timezone": "UTC",
        })
        url = "https://archive-api.open-meteo.com/v1/archive?" + q
        with urllib.request.urlopen(url, timeout=timeout) as r:
            js = json.loads(r.read().decode("utf-8"))
        with open(cpath, "w", encoding="utf-8") as fh:
            json.dump(js, fh)

    # 单点请求返回 dict；多点返回 list（顺序与请求一致）
    items = js if isinstance(js, list) else [js]
    series, elev = {}, {}
    for (a, b), it in zip(cells, items):
        h = it.get("hourly", {})
        times, vals = h.get("time", []), h.get("wind_speed_10m", [])
        d = {}
        for t, v in zip(times, vals):
            if v is None:
                continue
            d[t] = float(v)                      # key: "YYYY-MM-DDTHH:00"
        series[(a, b)] = d
        elev[(a, b)] = it.get("elevation")
    return series, elev


def synthetic_blocks():
    """自检：3 个景 × 3 个块，构造出「同景跨三带」的情形。"""
    out = []
    for si, base in enumerate((0.5, 5.0, 12.0)):
        scene = f"S1A_TEST_{si:02d}_20190101T000000"
        for k, off in enumerate((-0.3, 0.0, 0.3)):
            out.append((scene, f"S1_{si}_p{k}", k == 1, 33.0 + off, 30.0 + off))
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="块级格点风普查（不碰影像）")
    ap.add_argument("--meta", default=os.path.join(here, "..", "data", "refs",
                                                  "pangaea_980773_meta.tsv"))
    ap.add_argument("--manifest", default="")
    ap.add_argument("--bin-edges", default="3,8,12,16",
                    help="内部风带边界（逗号分隔，默认项目既有带 3/8/12/16）")
    ap.add_argument("--target-pos", type=int, default=30, help="每箱目标油块数")
    ap.add_argument("--dry-run", action="store_true", help="只统计请求数，不联网")
    ap.add_argument("--self-test", action="store_true", help="合成数据，不联网")
    ap.add_argument("--cache-dir", default=os.path.join(here, "..", "results", "_om_cache"))
    ap.add_argument("--outdir", default=os.path.join(here, "..", "results"))
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    suffix = "_selftest" if args.self_test else ("" if not args.dry_run else "_dryrun")

    # ---- 取块 ----
    if args.self_test:
        blocks = synthetic_blocks()
        meta_src = "<self-test：9 块 / 3 景>"
    else:
        if not os.path.exists(args.meta):
            sys.exit(f"[FATAL] 读不到 meta：{args.meta}")
        blocks = read_blocks(args.meta)
        meta_src = args.meta
    if not blocks:
        sys.exit("[FATAL] 没有解析出任何块")

    man = args.manifest
    if not man:
        cand = os.path.join(here, "..", "..", "风历程条件化", "download-data",
                            "results", "download_manifest.csv")
        man = cand if os.path.exists(cand) else ""
    winds_scene = read_manifest(man)

    # ---- 块 → (cell, date, hour) ----
    cell_of, need = {}, {}
    utc_missing = 0
    for scene, pname, has_obj, clat, clon in blocks:
        utc = scene_utc(scene)
        d, hh = nearest_hour(utc) if utc else (None, None)
        if d is None:
            utc_missing += 1
            continue
        cell = quantize(clat, clon)
        cell_of[(scene, pname)] = (cell, d, hh)
        need.setdefault(cell, set()).add(d)

    cells = sorted(need)
    dates = sorted({d for s in need.values() for d in s})
    n_req = math.ceil(len(cells) / CELLS_PER_REQ) if cells else 0

    L = []
    L.append("=== 块级格点风普查（不碰影像）===")
    L.append(f"meta：{_rel_path(meta_src)}")
    L.append(f"块数 {len(blocks)}；可用 UTC 的块 {sum(1 for b in blocks if (b[0], b[1]) in cell_of)}；"
             f"UTC 缺失 {utc_missing}")
    L.append(f"独立 0.25° 格点 {len(cells)}；涉及日期 {len(dates)}"
             f"（{dates[0] if dates else '—'} — {dates[-1] if dates else '—'}）")
    L.append(f"**需要 {n_req} 次 Open-Meteo 请求**（每批 {CELLS_PER_REQ} 个格点、整段日期一次取完）")
    if args.dry_run:
        L.append("")
        L.append("（--dry-run：到此为止，未联网、未写结果。去掉该参数即真跑。）")
        txt = "\n".join(L)
        print(txt)
        return

    # ---- 抓风 ----
    series, elev = {}, {}
    if args.self_test:
        # 合成：第 i 个格点给 0.5/5/12 三档风，且同景内三块跨三档
        for i, (scene, pname, _h, clat, clon) in enumerate(blocks):
            cell = quantize(clat, clon)
            series[cell] = {}
            elev[cell] = 0.0
        for cell in series:
            lat = cell[0]
            v = 0.5 if lat < 33.0 else (5.0 if lat < 33.2 else 12.0)
            for d in dates:
                for hh in range(24):
                    series[cell][f"{d}T{hh:02d}:00"] = v
    else:
        for i in range(0, len(cells), CELLS_PER_REQ):
            chunk = cells[i:i + CELLS_PER_REQ]
            print(f"[fetch] {i + 1}-{i + len(chunk)} / {len(cells)} 个格点 …", flush=True)
            s, e = om_fetch_cells(chunk, dates[0], dates[-1], args.cache_dir)
            series.update(s)
            elev.update(e)

    # ---- 逐块配风 ----
    edges = sorted(float(x) for x in args.bin_edges.replace("，", ",").split(",") if x.strip())
    edges = [e for e in edges] or []
    rows = []
    for scene, pname, has_obj, clat, clon in blocks:
        key = (scene, pname)
        if key not in cell_of:
            continue
        cell, d, hh = cell_of[key]
        v = series.get(cell, {}).get(f"{d}T{hh:02d}:00")
        if v is None:
            continue
        rows.append(dict(block_id=f"{scene}_{pname}", scene_id=scene,
                         label=1 if has_obj else 0,
                         wind_scene=winds_scene.get(scene, ""),
                         wind_grid=v, elevation=elev.get(cell, ""),
                         clat=f"{clat:.5f}", clon=f"{clon:.5f}",
                         cell=f"{cell[0]:.2f},{cell[1]:.2f}",
                         utc=f"{d}T{hh:02d}"))
    if not rows:
        sys.exit("[FATAL] 一个块都没配上风；检查 UTC 与 cache/网络")

    # ---- 风带普查 ----
    if edges:
        nb = len(edges) + 1
    else:
        nb = 1
    bin_of = [[0, 0, 0] for _ in range(nb)]      # 块, 油, 无油
    sea_only = [[0, 0, 0] for _ in range(nb)]
    land_flag = 0
    for r in rows:
        w = r["wind_grid"]
        b = 0
        while b < len(edges) and w > edges[b]:
            b += 1
        b = min(b, nb - 1)
        bin_of[b][0] += 1
        if r["label"] == 1:
            bin_of[b][1] += 1
        else:
            bin_of[b][2] += 1
        el = r["elevation"]
        is_land = isinstance(el, (int, float)) and el is not None and el > 1.0
        if is_land:
            land_flag += 1
        else:
            sea_only[b][0] += 1
            if r["label"] == 1:
                sea_only[b][1] += 1
            else:
                sea_only[b][2] += 1

    L.append("")
    L.append("--- 每箱块数（全部格点）---")
    L.append("bin   风速段(m/s)      块数   油块   无油   够不够")
    short = []
    lo0 = min(r["wind_grid"] for r in rows)
    hi0 = max(r["wind_grid"] for r in rows)
    for b in range(nb):
        lo = lo0 if b == 0 else edges[b - 1]
        hi = edges[b] if b < len(edges) else hi0
        ok = "✔ 够" if bin_of[b][1] >= args.target_pos else f"✘ 差 {args.target_pos - bin_of[b][1]}"
        if bin_of[b][1] < args.target_pos:
            short.append(b + 1)
        L.append(f"{b+1:3d}   {lo:6.2f}—{hi:6.2f}   {bin_of[b][0]:6d}   "
                 f"{bin_of[b][1]:5d}   {bin_of[b][2]:5d}   {ok}")
    # 1.20 新增：把「above 8 m/s 高风端标签供给」直接落成脚本输出（原为读者从分带表相减推算），
    # 供论文 §V 归因句「82 labelled oil-free blocks but only 14 labelled oil blocks」溯源。
    # 分带口径为 w > edges[b] 才进下一箱，故 8 m/s 以上的箱从 edges.index(8.0)+1 起。
    if 8.0 in edges:
        k8 = edges.index(8.0) + 1
        hi_oil = sum(b[1] for b in bin_of[k8:])
        hi_free = sum(b[2] for b in bin_of[k8:])
        L.append("")
        L.append("--- above 8 m/s 汇总（高风端标注层，全部格点口径）---")
        L.append(f"油块 {hi_oil}；无油块 {hi_free}（全部 {len(rows)} 块，含未用于评估的块）")
    L.append("")
    L.append(f"--- 海面格点子集（elevation ≤ 1 m，陆地代理）---")
    L.append(f"elevation > 1 m 被标记的块 {land_flag}（{100.0 * land_flag / len(rows):.2f}%）；"
             f"仅为代理，海平面陆地会漏判")
    L.append("bin   风速段(m/s)      块数   油块   无油")
    for b in range(nb):
        lo = lo0 if b == 0 else edges[b - 1]
        hi = edges[b] if b < len(edges) else hi0
        L.append(f"{b+1:3d}   {lo:6.2f}—{hi:6.2f}   {sea_only[b][0]:6d}   "
                 f"{sea_only[b][1]:5d}   {sea_only[b][2]:5d}")

    # ---- 场景风 vs 格点风 ----
    deltas = []
    for r in rows:
        try:
            ws = float(r["wind_scene"])
        except (TypeError, ValueError):
            continue
        deltas.append(r["wind_grid"] - ws)
    L.append("")
    L.append("--- 场景标量风 vs 块级格点风 ---")
    if deltas:
        deltas.sort()
        med = deltas[len(deltas) // 2]
        L.append(f"差值（格点 − 场景）：中位 {med:+.2f} m/s、"
                 f"最小 {deltas[0]:+.2f}、最大 {deltas[-1]:+.2f}、样本 {len(deltas)}")
        L.append(f"|差值| > 2 m/s 的块占 "
                 f"{100.0 * sum(1 for d in deltas if abs(d) > 2) / len(deltas):.1f}%"
                 f"（若占比高，说明整帧标量确实不能代表块级风）")
    else:
        L.append("（无 manifest 场景风可比）")

    # ---- 每景跨几个带 ----
    span = {}
    for r in rows:
        w = r["wind_grid"]
        b = 0
        while b < len(edges) and w > edges[b]:
            b += 1
        span.setdefault(r["scene_id"], set()).add(min(b, nb - 1))
    if span:
        cnt = {}
        for s, bs in span.items():
            k = len(bs)
            cnt[k] = cnt.get(k, 0) + 1      # v1.1 修：原为 setdefault，只建键不计数
        L.append("")
        L.append("--- 每个景的块覆盖了几个风带 ---")
        n_sc = sum(cnt.values())
        for k in sorted(cnt):
            L.append(f"  跨 {k} 个带：{cnt[k]} 个景（{100.0 * cnt[k] / n_sc:.1f}%）")
        multi = sum(v for k, v in cnt.items() if k >= 2)
        L.append(f"  跨 ≥2 带合计 {multi} 个景（{100.0 * multi / n_sc:.1f}%）")
        L.append("  （多数景跨 ≥2 带 ⇒ 风带必须按**块**定义；少数跨带则说明块级口径只是更准）")

    # ---- 判读 ----
    L.append("")
    L.append("--- 判读（预登记规则）---")
    if short:
        L.append(f"✘ 仍有 {len(short)} 个箱的油块 < {args.target_pos}（第 {', '.join(map(str, short))} 箱）")
        L.append("  → 低风是真事实，只是数字要改；`G2prime_终判` 的方向保留、数字更新。")
    else:
        L.append(f"✔ 全部风带的油块都 ≥ {args.target_pos}")
        L.append("  → 之前的低风结论是**口径造成的假象**，边界结论应撤回；")
        L.append("    用 PANGAEA 自身即可做跨风带审计，不必换数据集。")
    L.append("")
    L.append("--- 三条限制（须随结论一起报）---")
    L.append("1. `elevation` 只是陆地代理，海平面陆地会漏判；本表只标不计权。")
    L.append("2. ERA5 0.25°（≈25 km）平滑小尺度风场，且 10 m 风不是 SAR 面风。")
    L.append("3. 抓取需联网；缓存后重跑不再消耗请求（`results/_om_cache/`）。")

    txt = "\n".join(L)
    out_txt = os.path.join(args.outdir, f"block_wind_census{suffix}.txt")
    with open(out_txt, "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    out_csv = os.path.join(args.outdir, f"block_wind{suffix}.csv")
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["block_id", "scene_id", "label", "wind_scene",
                                           "wind_grid", "elevation", "clat", "clon",
                                           "cell", "utc"])
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(txt)
    print(f"\n[输出] {_rel_path(out_txt)}")
    print(f"[输出] {_rel_path(out_csv)}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""cantarell_band_census.py —— Cantarell 的风带容量 + 油/海对比度斜率（零影像）

为什么值得跑这一趟
------------------
Cantarell 的 67 列特征表里，**每个油多边形自带一对「油（FG）vs 海（BG）」辐射统计**。
配上从 `IMG_FNAME` 提取的秒级 UTC 与 ERA5 格点风，就能直接算出

    对比度 Δ = FG_mean − BG_mean（dB，油通常更暗 ⇒ 负）
    Δ 随风的斜率 ≈ −(a_c − a_o)

而 `a_c − a_o` 正是本课题从 G1b 一路卡到现在**估不出来**的那个量——此前只能用
「合理值 0.01—0.04」推测。**这一步不需要下任何影像**（CSV 只有几百 KB）。

本脚本回答三件事
----------------
1. **容量**：385 个多边形按风带分，每箱够不够（门槛默认 30）；
2. **信号**：每风带的 Δ 中位与 IQR —— 物理差异在不在；
3. **斜率**：Δ~风 的回归系数 + 95% CI，与两个参照比：
   - `0.20—0.31`：我们 `G2′` 判定里"可检出所需"的量级
   - `0.01—0.04`：油膜阻尼的合理量级
   若实测落在后者附近，说明 Cantarell 也救不了；落在前者附近，说明 B 路线真的能做。

口径与限制（须随结果一起报）
----------------------------
· 风速是**图（image）级**的：一景一个时刻 ⇒ 一景一个格点风。故斜率只能在**图间**估，
  不能在图内估（图内风速恒定，去均值会把风的信息全部消掉——这是本轮踩过的坑）；
· 因此先按图聚合：每图取 Δ 的中位，再跨 173 个图回归；样本单位是图，不是多边形；
· `CLASSE` 必须分层（`SEEPAGE SLICK` 等天然渗漏与事故溢油物理不同），默认只报全量与分层两张表；
· FG/BG 是特征表里给的窗口统计，**不是我们复算的**；与 PANGAEA 的块级 σ⁰ 不同源，不可混比。

用法
----
  python cantarell_band_census.py --csv ..\\data\\Oil_Stats_manual_windows_16bits_800x600.csv --dry-run
  python cantarell_band_census.py --csv ..\\data\\Oil_Stats_manual_windows_16bits_800x600.csv
  python cantarell_band_census.py --self-test

输出
----
  results/cantarell_band_census.txt
  results/cantarell_polys.csv      逐多边形：图名/时刻/风/风带/Δ/类别
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import statistics
import sys

# 复用已跑通的取风实现（同目录），避免两套 Open-Meteo 逻辑漂移
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from block_wind_census import (CELL, CELLS_PER_REQ, om_fetch_cells,  # noqa: E402
                               quantize, nearest_hour)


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


TIME_RE = re.compile(r"(\d{8})T(\d{6})")


def sniff_delim(line):
    return ";" if line.count(";") > line.count(",") else ","


def load_polys(path):
    with open(path, "r", encoding="utf-8-sig") as fh:
        first = fh.readline()
        delim = sniff_delim(first)
        fh.seek(0)
        rd = csv.DictReader(fh, delimiter=delim)
        cols = rd.fieldnames or []
        rows = list(rd)
    need = ["IMG_FNAME", "CENTR_KM_LAT", "CENTR_KM_LON", "FG_MEAN", "BG_MEAN"]
    miss = [c for c in need if c not in cols]
    if miss:
        sys.exit(f"[FATAL] CSV 缺列：{miss}\n实际列名（{len(cols)} 个）：{cols}")
    return rows, cols, delim


def utc_of(fname):
    m = TIME_RE.search(fname or "")
    if not m:
        return None
    d, t = m.group(1), m.group(2)
    return f"{d[0:4]}-{d[4:6]}-{d[6:8]}T{t[0:2]}:{t[2:4]}:{t[4:6]}"


def fnum(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return None


def band_of(w, edges):
    b = 0
    while b < len(edges) and w > edges[b]:
        b += 1
    return b


def ols_slope(xs, ys):
    """返回 (slope, se, n)。"""
    n = len(xs)
    if n < 3:
        return float("nan"), float("nan"), n
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        return float("nan"), float("nan"), n
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    resid = [y - (my + slope * (x - mx)) for x, y in zip(xs, ys)]
    s2 = sum(r * r for r in resid) / (n - 2)
    return slope, math.sqrt(s2 / sxx), n


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Cantarell 风带容量与对比度斜率（零影像）")
    ap.add_argument("--csv", default=os.path.join(here, "..", "data",
                                                 "Oil_Stats_manual_windows_16bits_800x600.csv"))
    ap.add_argument("--bin-edges", default="3,8,12")
    ap.add_argument("--target-pos", type=int, default=30)
    ap.add_argument("--split-w", type=float, default=8.0,
                    help="分段斜率的界（默认 8 m/s：文献上油膜约 6—10 m/s 被打散）")
    ap.add_argument("--cache-dir", default=os.path.join(here, "..", "results", "_om_cache"))
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--outdir", default=os.path.join(here, "..", "results"))
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    suffix = "_selftest" if args.self_test else ("" if not args.dry_run else "_dryrun")
    edges = sorted(float(x) for x in args.bin_edges.replace("，", ",").split(",") if x.strip())
    nb = len(edges) + 1

    # ---------------- 读数据 ----------------
    if args.self_test:
        # 构造：3 个图、风分别 1.5 / 6 / 12 m/s，每图 4 个多边形；Δ 随风线性变负
        rows = []
        for k, w in enumerate((1.5, 6.0, 12.0)):
            fname = f"{k+1:02d} S1A_IW_GRDH_1SDV_20200{k+1}15T001541_NR_Orb_Cal_TC.tif"
            for j in range(4):
                dm = -(0.5 + 0.12 * w) + 0.1 * j
                # 每图必须落在**不同的 0.25° 格点**，否则 self-test 会退化成单一风速
                rows.append({"IMG_FNAME": fname,
                             "CENTR_KM_LAT": f"{19.0 + 1.0 * k + 0.1 * j:.4f}",
                             "CENTR_KM_LON": f"{-92.0 + 1.0 * k + 0.1 * j:.4f}",
                             "FG_MEAN": f"{dm - 20.0:.4f}", "BG_MEAN": "-20.0",
                             "FG_MEDIAN": f"{dm - 20.0:.4f}", "BG_MEDIAN": "-20.0",
                             "CLASSE": "SEEPAGE SLICK"})
        cols = list(rows[0].keys())
        delim = ","
        src = "<self-test：12 多边形 / 3 图>"
    else:
        if not os.path.exists(args.csv):
            sys.exit(f"[FATAL] 读不到 CSV：{args.csv}")
        rows, cols, delim = load_polys(args.csv)
        src = args.csv

    # ---------------- 逐多边形算 Δ、时刻、格点 ----------------
    polys = []
    skipped = 0
    for r in rows:
        fg, bg = fnum(r, "FG_MEAN"), fnum(r, "BG_MEAN")
        lat, lon = fnum(r, "CENTR_KM_LAT"), fnum(r, "CENTR_KM_LON")
        utc = utc_of(r.get("IMG_FNAME", ""))
        if None in (fg, bg, lat, lon) or utc is None:
            skipped += 1
            continue
        d, hh = nearest_hour(utc)
        if d is None:
            skipped += 1
            continue
        fmed, bmed = fnum(r, "FG_MEDIAN"), fnum(r, "BG_MEDIAN")
        polys.append(dict(
            img=(r.get("IMG_FNAME") or "").strip(), utc=utc, date=d, hour=hh,
            cell=quantize(lat, lon), lat=lat, lon=lon,
            dm=fg - bg,                                   # 均值差（主指标）
            dmed=(fmed - bmed) if (fmed is not None and bmed is not None) else None,
            fgmin=(fnum(r, "FG_MIN") - bg) if fnum(r, "FG_MIN") is not None else None,
            cls=(r.get("CLASSE") or "").strip(),
            area=fnum(r, "AREA_KM2"),
        ))
    if not polys:
        sys.exit("[FATAL] 一个多边形都没解析出来（检查 IMG_FNAME 时刻格式与经纬度列）")

    imgs = sorted({p["img"] for p in polys})
    cells = sorted({p["cell"] for p in polys})
    dates = sorted({p["date"] for p in polys})
    n_req = math.ceil(len(cells) / CELLS_PER_REQ)

    L = []
    L.append("=== Cantarell 风带容量与油/海对比度斜率（零影像）===")
    L.append(f"数据：{_rel_path(src)}（分隔符 '{delim}'，{len(cols)} 列）")
    L.append(f"多边形 {len(polys)}｜图像 {len(imgs)}｜独立 0.25° 格点 {len(cells)}｜"
             f"日期 {len(dates)}（{dates[0]} — {dates[-1]}）")
    L.append(f"跳过（缺字段/无时刻）{skipped}｜需 Open-Meteo 请求 {n_req} 次")
    if args.dry_run:
        L.append("")
        L.append("（--dry-run：到此为止，未联网、未写结果。）")
        print("\n".join(L))
        return

    # ---------------- 取风 ----------------
    if args.self_test:
        fake = {}
        for p in polys:
            k = p["img"][:2]
            w = {"01": 1.5, "02": 6.0, "03": 12.0}.get(k, 3.0)
            fake[p["cell"]] = {f"{p['date']}T{p['hour']:02d}:00": w}
    else:
        fake = {}
        for i in range(0, len(cells), CELLS_PER_REQ):
            chunk = cells[i:i + CELLS_PER_REQ]
            print(f"[fetch] {i + 1}-{i + len(chunk)} / {len(cells)} …", flush=True)
            s, _e = om_fetch_cells(chunk, dates[0], dates[-1], args.cache_dir)
            fake.update(s)

    for p in polys:
        p["wind"] = fake.get(p["cell"], {}).get(f"{p['date']}T{p['hour']:02d}:00")
    ok = [p for p in polys if p["wind"] is not None]
    if not ok:
        sys.exit("[FATAL] 没有多边形配上风；检查日期范围与格点缓存")

    # ---------------- 每箱容量与 Δ ----------------
    def table(sub, title):
        out = [f"--- {title} ---", "bin   风速段(m/s)      多边形   图像    Δ中位(dB)   Δ IQR"]
        miss = 0
        for b in range(nb):
            ps = [p for p in sub if band_of(p["wind"], edges) == b]
            lo = min(p["wind"] for p in sub) if b == 0 else edges[b - 1]
            hi = edges[b] if b < len(edges) else max(p["wind"] for p in sub)
            if not ps:
                out.append(f"{b+1:3d}   {lo:6.2f}—{hi:6.2f}   {0:6d}   {0:5d}   "
                           f"—          —     ✘ 空箱")
                continue
            dms = sorted(p["dm"] for p in ps)
            med = dms[len(dms) // 2]
            iqr = (dms[int(0.75 * (len(dms) - 1))] - dms[int(0.25 * (len(dms) - 1))])
            flag = "" if len(ps) >= args.target_pos else f"  ✘ 差 {args.target_pos - len(ps)}"
            out.append(f"{b+1:3d}   {lo:6.2f}—{hi:6.2f}   {len(ps):6d}   "
                       f"{len({p['img'] for p in ps}):5d}   {med:9.3f}   {iqr:8.3f}{flag}")
        return out

    L.append("")
    L += table(ok, "全部多边形：每箱容量与 Δ = FG_mean − BG_mean")
    classes = {}
    for p in ok:
        classes.setdefault(p["cls"] or "(空)", []).append(p)
    if len(classes) > 1:
        L.append("")
        L.append(f"--- 按 CLASSE 分层（共 {len(classes)} 类）---")
        for c, ps in sorted(classes.items(), key=lambda kv: -len(kv[1])):
            L.append(f"  {c}：{len(ps)} 个多边形，{len({p['img'] for p in ps})} 图，"
                     f"Δ 中位 {statistics.median([p['dm'] for p in ps]):.3f} dB")

    # ---------------- 图级回归：Δ ~ 风 ----------------
    per_img = {}
    for p in ok:
        per_img.setdefault(p["img"], []).append(p)
    xs, ys = [], []
    for img, ps in per_img.items():
        xs.append(ps[0]["wind"])                       # 图内风恒定
        ys.append(statistics.median([p["dm"] for p in ps]))
    slope, se, n = ols_slope(xs, ys)
    a_est = -slope if slope == slope else float("nan")   # a_c − a_o ≈ −slope

    L.append("")
    L.append("--- 油/海对比度随风的斜率（图级回归，n = 图数）---")
    L.append(f"Δ ~ wind：slope = {slope:+.4f} dB/(m/s)，SE = {se:.4f}，n = {n} 图")
    L.append(f"⇒ 估计 (a_c − a_o) = −slope = **{a_est:+.4f}** dB/(m/s)"
             f"，95% CI ≈ [{a_est - 1.96 * se:+.4f}, {a_est + 1.96 * se:+.4f}]")
    L.append(f"风速范围 {min(xs):.2f} — {max(xs):.2f} m/s；Δ 范围 "
             f"{min(ys):.2f} — {max(ys):.2f} dB")

    L.append("")
    L.append("--- 判读（预登记）---")
    empty = [b + 1 for b in range(nb)
             if sum(1 for p in ok if band_of(p["wind"], edges) == b) < args.target_pos]
    if empty:
        L.append(f"✘ 容量：第 {', '.join(map(str, empty))} 箱的多边形 < {args.target_pos} "
                 f"⇒ 这些风带做不了 F1 对比，只能并箱或标样本不足。")
    else:
        L.append(f"✔ 容量：全部风带的多边形都 ≥ {args.target_pos}。")
    if a_est != a_est:
        L.append("（斜率不可估）")
    elif a_est >= 0.20:
        L.append(f"✔ 信号：实测 (a_c−a_o) = {a_est:.3f} ≥ 0.20 —— 达到 `G2′` 判据所需量级，"
                 f"**B 路线（Cantarell）真的能做**。")
    elif a_est >= 0.04:
        L.append(f"△ 临界：实测 {a_est:.3f} 落在 0.04—0.20 之间 —— 比 PANGAEA 的合理推测值大，"
                 f"但仍不到判据所需的 0.20—0.31；能否做取决于箱界宽度（Δw 越大越有利）。")
    else:
        L.append(f"✘ 信号：实测 {a_est:.3f} ≤ 0.04 —— 与 PANGAEA 的推测值同量级，"
                 f"Cantarell 也救不了这条判据。")

    L.append("")
    L.append("--- 独立单元提醒（读斜率前必看）---")
    L.append(f"**独立单元 = 图数 {n} 个，不是多边形 {len(ok)} 个**：一图一个风，图内 "
             f"{len(ok)/max(1,n):.1f} 个多边形共享同一风速，是伪重复。")
    L.append("  故任何跨带比较的有效自由度约等于图数；多边形数只影响精度、不影响独立性。")

    # ---- 分段斜率：低风段（膜存在）与高风段（膜被打破）物理不同，单一线性斜率会给出无意义符号 ----
    split = args.split_w
    lo_pts = [(x, y) for x, y in zip(xs, ys) if x <= split]
    hi_pts = [(x, y) for x, y in zip(xs, ys) if x > split]
    L.append("")
    L.append(f"--- 分段斜率（以 {split:g} m/s 为界；文献上油膜约 6—10 m/s 被打散）---")
    for tag, pts in (("低风段 ≤ split（膜存在）", lo_pts), ("高风段 > split（膜被打散）", hi_pts)):
        if len(pts) < 3:
            L.append(f"  {tag}：n={len(pts)} 图，样本不足，不估斜率")
            continue
        s, e, m = ols_slope([p[0] for p in pts], [p[1] for p in pts])
        L.append(f"  {tag}：slope = {s:+.4f} ± {e:.4f} dB/(m/s)，n = {m} 图"
                 f"（⇒ a_c−a_o = {-s:+.4f}）")
    L.append("  **读法**：若两段斜率符号/量级不同，说明单一线性拟合跨了两个物理段落，")
    L.append("  它的符号没有物理意义——只能分段解释，不能拿总斜率去和判据比。")

    L.append("")
    L.append("--- 三条限制（须随结论一起报）---")
    L.append("1. 风速是图级的（一景一时刻），斜率只能在**图间**估；图内去均值会把风的信息消掉。")
    L.append("2. Δ 来自特征表给出的 FG/BG 窗口统计，**不是我们复算的 σ⁰**；与 PANGAEA 块级值不同源。")
    L.append("3. `CLASSE` 含天然渗漏（SEEPAGE SLICK）等类别，物理上与事故溢油不同；跨类混算会引入偏差。")

    txt = "\n".join(L)
    out_txt = os.path.join(args.outdir, f"cantarell_band_census{suffix}.txt")
    with open(out_txt, "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    out_csv = os.path.join(args.outdir, f"cantarell_polys{suffix}.csv")
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["img", "utc", "wind_ms", "band", "dm_db", "dmed_db", "fgmin_minus_bg_db",
                    "classe", "area_km2", "lat", "lon"])
        for p in sorted(ok, key=lambda q: (q["wind"], q["img"])):
            w.writerow([p["img"], p["utc"], f"{p['wind']:.3f}", band_of(p["wind"], edges) + 1,
                        f"{p['dm']:.4f}",
                        "" if p["dmed"] is None else f"{p['dmed']:.4f}",
                        "" if p["fgmin"] is None else f"{p['fgmin']:.4f}",
                        p["cls"], "" if p["area"] is None else f"{p['area']:.4f}",
                        f"{p['lat']:.5f}", f"{p['lon']:.5f}"])

    print(txt)
    print(f"\n[输出] {_rel_path(out_txt)}")
    print(f"[输出] {_rel_path(out_csv)}")


if __name__ == "__main__":
    main()

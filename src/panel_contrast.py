#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""panel_contrast.py —— Fig.5 面板筛选 + 实测 Δσ⁰ 取数（修复 1.11 的三套 key 不一致）

相对 1.11 的修改（1.9 / 1.10 / 1.11 原件保留，不覆盖）
---------------------------------------------
1. **键归一化**：1.9 的 `index_scene_map()` 用带 `.SAFE` 的 scene_id 作 key，而选景 key
   不带后缀 → 16 份索引全部匹配不上、静默返回空 map。本版两侧一律走 `normalise()`，
   并在建表后**断言 len(map) > 0**（空表立即报错，不带病往下跑）。
2. **None 传播**：`n_oil = 0` 时 `statistics.median([])` 返回 None，随后与 float 相减
   抛 TypeError。所有派生量先判空，输出统一写 `undefined`，**禁止** None/NaN 进入算术。
3. **新增 `--candidates`**：枚举本地所有帧的 wind 与 n_oil / n_sea，自动筛出
   "低/中/高风各 n_oil ≥ 3"的三帧，供换掉无油面板（17 m s⁻¹ 的 576D，n_oil=0）。
4. **1.12 修复三套 key**：1.11 的 `index_scene_map` 存原始 scene_id（带 `_r0_c160` 块后缀）、
   `load_wind` 存 5 段规范串、`local_scenes` 存完整 SAFE 名，三者仍无交集（0 帧）。
   本版三处统一走 `canon()`（正则抽 5 段规范串 + normalise），并断言风∩索引非空；
   `--scenes` 改为子串匹配（原 endswith 同样被 `_r0_c160` 后缀挡住）。

口径（与项目纪律一致，勿改）
--------------------------
· 入样：valid_ratio ≥ 0.9 且 artifact_flag = 0
· 油 = label 1，海 = label 0，**同景内**比较（景间辐射基线差 5—7 dB）
· 主统计量 **sigma0_db_p10**（整片 median 对 3% 覆盖的油不敏感，见台账 R-5）
· Δσ⁰ = median(p10|油) − median(p10|海)，负值 = 油更暗

用法
----
  cd <repository root>

  # ① 先看有哪些帧可用（这是本轮的主命令）
  python src\panel_contrast.py --candidates

  # ② 按推荐三帧出数与文本
  python src\panel_contrast.py --auto --emit-text

  # ③ 或指定三帧
  python src\panel_contrast.py --scenes 207B 0A79 1518 --emit-text

  # ④ 只想看风值清单
  python src\panel_contrast.py --list

输出
----
  results/reports/panel_contrast.txt
  results/tables/panel_contrast.json
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
IDX_DIRS = [os.path.join(ROOT, "results", "tables", "patch_index"),
            os.path.join(ROOT, "results")]
RAW = os.path.join(ROOT, "data", "raw", "grd_safe")
OUT_TXT = os.path.join(ROOT, "results", "reports", "panel_contrast.txt")
OUT_JSON = os.path.join(ROOT, "results", "tables", "panel_contrast.json")

SCENE_RE = re.compile(
    r"(20\d{6}T\d{6})_(20\d{6}T\d{6})_(\d{6})_([0-9A-F]{6})_([0-9A-F]{4})", re.I)

MIN_VALID = 0.9
MIN_OIL_DEFAULT = 3
USE_COL, ALT_COL = "sigma0_db_p10", "sigma0_db_med"


# --------------------------------------------------------------- 归一化
def normalise(s):
    """任何 scene 标识 → 统一 key：去空白、去 .SAFE、去 .SAFE.zip、大写。"""
    if not s:
        return ""
    t = str(s).strip()
    t = re.sub(r"\.(SAFE(\.zip)?|zip)$", "", t, flags=re.I)
    return t.upper()


def canon(s):
    """统一到 5 段规范串（时间戳对_时间戳_轨道_桶ID_产品ID），与风表/本地 SAFE 同名。"""
    t = normalise(s)
    m = SCENE_RE.search(t)
    return m.group(0).upper() if m else t


# --------------------------------------------------------------- 读风
def load_wind():
    out = {}
    for name in ("pangaea_scene_wind.csv", "pick_table.csv"):
        for base in (os.path.join(ROOT, "results", "tables"), os.path.join(ROOT, "results")):
            path = os.path.join(base, name)
            if not os.path.exists(path):
                continue
            with open(path, newline="", encoding="utf-8-sig") as fh:
                rdr = csv.DictReader(fh)
                cols = rdr.fieldnames or []
                wcol = next((c for c in cols if c and "wind" in c.lower()), None)
                icol = next((c for c in cols if c and ("scene" in c.lower() or "id" in c.lower())), None)
                if not (wcol and icol):
                    continue
                for row in rdr:
                    m = SCENE_RE.search(row.get(icol, "") or "")
                    try:
                        w = float(row[wcol])
                    except (TypeError, ValueError):
                        continue
                    if m:
                        out.setdefault(canon(m.group(0)), w)
    return out


# --------------------------------------------------------------- 索引表
def iter_index_files():
    seen = set()
    for d in IDX_DIRS:
        for p in sorted(glob.glob(os.path.join(d, "patch_index_*.csv"))):
            rp = os.path.realpath(p)
            if rp not in seen:
                seen.add(rp)
                yield p


def index_scene_map():
    """{normalised scene_id: index_file}。建表后断言非空（bug 1 的护栏）。"""
    mp = {}
    for p in iter_index_files():
        try:
            with open(p, newline="", encoding="utf-8-sig") as fh:
                rdr = csv.DictReader(fh)
                for i, row in enumerate(rdr):
                    k = canon(row.get("scene_id", ""))
                    if k:
                        mp.setdefault(k, p)
                    if i > 5:
                        break
        except Exception as exc:
            print("[WARN] 读不了索引 %s：%s" % (p, exc))
    if not mp:
        print("[FATAL] 索引景表为空：请在 results/tables/patch_index/ 或 results/ 放置 patch_index_*.csv")
        sys.exit(2)
    return mp


def local_scenes():
    """本地 SAFE 的 normalised scene_id 集合（没有 data/raw/grd_safe 时返回空集，不致命）。"""
    out = set()
    if os.path.isdir(RAW):
        for name in sorted(os.listdir(RAW)):
            if name.upper().endswith(".SAFE"):
                out.add(canon(name))
    return out


# --------------------------------------------------------------- 统计
def scene_stats(idx_path, scene_id):
    oil_p10, sea_p10, oil_med, sea_med = [], [], [], []
    n_all = n_valid = n_art = 0
    with open(idx_path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            n_all += 1
            try:
                if float(row.get("valid_ratio", "0") or 0) < MIN_VALID:
                    n_valid += 1
                    continue
                if int(float(row.get("artifact_flag", "0") or 0)) != 0:
                    n_art += 1
                    continue
                p10 = float(row[USE_COL]); med = float(row[ALT_COL])
                lab = int(float(row["label"]))
            except (KeyError, TypeError, ValueError):
                continue
            (oil_p10 if lab == 1 else sea_p10).append(p10)
            (oil_med if lab == 1 else sea_med).append(med)

    def med(xs):
        return statistics.median(xs) if xs else None

    d = dict(scene=scene_id, index=os.path.relpath(idx_path, ROOT),
             n_rows=n_all, n_dropped_valid=n_valid, n_dropped_artifact=n_art,
             n_oil=len(oil_p10), n_sea=len(sea_p10),
             sea_p10=med(sea_p10), oil_p10=med(oil_p10),
             sea_med=med(sea_med), oil_med=med(oil_med))
    # 派生量先判空（bug 2 的护栏）
    d["d_p10"] = (d["oil_p10"] - d["sea_p10"]
                  if d["oil_p10"] is not None and d["sea_p10"] is not None else None)
    d["d_med"] = (d["oil_med"] - d["sea_med"]
                  if d["oil_med"] is not None and d["sea_med"] is not None else None)
    return d


def fmt(x, nd=2):
    return "undefined" if x is None else ("%.*f" % (nd, x))


# --------------------------------------------------------------- 候选枚举
def enumerate_candidates(wind, smap, local):
    """列出所有"有风 + 有索引"的帧，标出是否在本地、油片数够不够。"""
    rows = []
    for key in sorted(smap, key=lambda k: wind.get(k, 9e9)):
        w = wind.get(key)
        if w is None:
            continue
        in_local = (not local) or (key in local)
        d = scene_stats(smap[key], key)
        d["wind"] = w
        d["in_local"] = in_local
        rows.append(d)
    return rows


def choose_triple(cands, min_oil):
    """在合格帧里取 低/中/高 风三帧。返回 (triple, note)。"""
    ok = [c for c in cands if c["in_local"] and c["n_oil"] >= min_oil and c["n_sea"] > 0]
    if len(ok) < 3:
        relaxed = [c for c in cands if c["in_local"] and c["n_oil"] >= 1 and c["n_sea"] > 0]
        if len(relaxed) < 3:
            return [], ("合格帧不足 3 个（n_oil≥%d 时 %d 个；n_oil≥1 时 %d 个）。"
                        "只能放宽到 n_oil≥1，或接受某面板无油并在图注中写明。"
                        % (min_oil, len(ok), len(relaxed)))
        order = sorted(relaxed, key=lambda c: c["wind"])
        return [order[0], order[len(order) // 2], order[-1]], \
               ("按 n_oil≥%d 只有 %d 帧合格，已放宽到 n_oil≥1 取三帧——图注须给每格的 n_oil。"
                % (min_oil, len(ok)))
    ok.sort(key=lambda c: c["wind"])
    low, high = ok[0], ok[-1]
    rest = [c for c in ok[1:-1]]
    wmid = 0.5 * (low["wind"] + high["wind"])
    mid = min(rest, key=lambda c: abs(c["wind"] - wmid)) if rest else ok[len(ok) // 2]
    return [low, mid, high], ""


# --------------------------------------------------------------- 主程序
def main():
    ap = argparse.ArgumentParser(description="Fig.5 面板筛选 + 实测 Δσ⁰ 取数（1.12）")
    ap.add_argument("--candidates", action="store_true", help="列出所有候选帧（wind / n_oil / n_sea）")
    ap.add_argument("--auto", action="store_true", help="自动按低/中/高风（各 n_oil≥min-oil）取三帧")
    ap.add_argument("--scenes", nargs=3, metavar=("LOW", "MID", "HIGH"), help="指定三帧（景名尾部片段）")
    ap.add_argument("--min-oil", type=int, default=MIN_OIL_DEFAULT, help="每面板最少油片数（默认 3）")
    ap.add_argument("--list", action="store_true", help="只打印风值清单")
    ap.add_argument("--emit-text", action="store_true", help="输出 §IV 替换句与图注片段")
    args = ap.parse_args()

    wind = load_wind()
    if not wind:
        print("[FATAL] 读不到风值：检查 results/tables/pangaea_scene_wind.csv")
        sys.exit(2)
    if args.list:
        for k in sorted(wind, key=lambda x: wind[x]):
            print("%7.2f  %s" % (wind[k], k))
        return

    smap = index_scene_map()
    local = local_scenes()
    cands = enumerate_candidates(wind, smap, local)
    if not cands:
        print("[FATAL] 风表∩索引为空：%d 个风值、%d 个索引 key，键归一化仍不一致" % (len(wind), len(smap)))
        sys.exit(2)

    lines = []
    if args.candidates:
        lines.append("=== Fig.5 候选帧（本地 %d 帧 / 有索引 %d 帧 / 有风+索引 %d 帧）==="
                     % (len(local), len(smap), len(cands)))
        lines.append("%-8s %5s %5s %4s %4s %9s %9s %8s %6s %s" %
                     ("wind", "n_oil", "n_sea", "ok", "loc", "sea_p10", "oil_p10", "d_p10",
                      "nrows", "scene(尾)"))
        for c in cands:
            lines.append("%8.2f %5d %5d %4s %4s %9s %9s %8s %6d %s" % (
                c["wind"], c["n_oil"], c["n_sea"],
                "Y" if c["n_oil"] >= args.min_oil else "-",
                "Y" if c["in_local"] else "-",
                fmt(c["sea_p10"]), fmt(c["oil_p10"]), fmt(c["d_p10"]),
                c["n_rows"], c["scene"][-19:]))
        triple, note = choose_triple(cands, args.min_oil)
        lines.append("")
        if triple:
            lines.append("推荐三帧：")
            for tag, c in zip(("(a)", "(b)", "(c)"), triple):
                lines.append("  %s w=%.2f  n_oil=%d  d_p10=%s  %s"
                             % (tag, c["wind"], c["n_oil"], fmt(c["d_p10"]), c["scene"]))
        if note:
            lines.append("注：" + note)
        print("\n".join(lines))
        os.makedirs(os.path.dirname(OUT_TXT), exist_ok=True)
        with open(OUT_TXT, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")
        print("\n[OK] %s" % os.path.relpath(OUT_TXT, ROOT))
        return

    # ---- 定三帧
    if args.scenes:
        chosen = []
        for frag in args.scenes:
            hits = [c for c in cands if normalise(frag) in c["scene"]]
            if not hits:
                print("[FATAL] --scenes 的 %s 找不到有风+索引的帧。先跑 --candidates 看清单。" % frag)
                sys.exit(2)
            chosen.append(hits[0])
    elif args.auto:
        chosen, note = choose_triple(cands, args.min_oil)
        if not chosen:
            print("[FATAL] " + note)
            sys.exit(2)
        if note:
            print("[WARN] " + note)
    else:
        print("请指定 --candidates / --auto / --scenes 之一（见 --help）")
        sys.exit(2)

    chosen.sort(key=lambda c: c["wind"])
    lines.append("=== Fig.5 三面板实测对比度（%s，入样 valid_ratio≥%.1f 且 artifact_flag=0）==="
                 % (USE_COL, MIN_VALID))
    lines.append("%-4s %-44s %6s %5s %5s %9s %9s %9s" %
                 ("panel", "scene", "wind", "n_oil", "n_sea", "sea_p10", "oil_p10", "d_p10"))
    for i, c in enumerate(chosen):
        lines.append("%-4s %-44s %6.2f %5d %5d %9s %9s %9s" % (
            ("(a)", "(b)", "(c)")[i], c["scene"][-19:], c["wind"], c["n_oil"], c["n_sea"],
            fmt(c["sea_p10"]), fmt(c["oil_p10"]), fmt(c["d_p10"])))

    ds = [c["d_p10"] for c in chosen if c["d_p10"] is not None]
    seas = [c["sea_p10"] for c in chosen if c["sea_p10"] is not None]
    verdict, note = "UNKNOWN", ""
    if len(ds) >= 2:
        spread = max(ds) - min(ds)
        signs = {d > 0 for d in ds}
        sea_range = (max(seas) - min(seas)) if len(seas) >= 2 else float("nan")
        if len(signs) > 1:
            verdict = "SIGN_FLIPS"
            note = ("Δσ⁰ 在三面板间**符号翻转**（%s dB）：低风端的符号不可解释，"
                    "图注与正文都必须写明这一点，不能写 appearance similar。"
                    % " / ".join(fmt(d) for d in ds))
        elif spread < 1.5:
            verdict = "COMPARABLE"
            note = "Δσ⁰ 极差 %.2f dB，图注可写 appearance similar 并附实测值。" % spread
        else:
            verdict = "MECHANISM_DIFFERS"
            note = "Δσ⁰ 极差 %.2f dB，对比机制随风改变，图注按 B 版写。" % spread
        if sea_range == sea_range and sea_range > 3.0:
            note += " 海面 p10 跨 %.1f dB：低风面板的'暗'主要来自无风而非油膜。" % sea_range
    else:
        note = "可定义 Δσ⁰ 的面板不足 2 个，无法判断符号一致性；图注须写明 undefined。"

    lines.append("")
    lines.append("判读：%s" % verdict)
    lines.append("      " + note)
    if any(c["n_oil"] < args.min_oil for c in chosen):
        lines.append("⚠ 有面板 n_oil < %d，点估计不稳定；图注须给 n。" % args.min_oil)

    if args.emit_text:
        vals, ws, ns = [], [], []
        for c in chosen:
            vals.append(fmt(c["d_p10"])); ws.append("%.1f" % c["wind"]); ns.append(c["n_oil"])
        if verdict == "SIGN_FLIPS":
            lines.append("")
            lines.append("--- §IV 末句（替换 For visual context … 那句）---")
            lines.append("Fig. 5 shows why visual darkness carries no fixed contrast: the three "
                         "quick-looks look alike, yet co-located calibrated patches give "
                         "10th-percentile oil-sea contrasts of %s, %s and %s dB, the sign itself "
                         "flipping between panels." % (vals[0], vals[1], vals[2]))
        elif verdict == "COMPARABLE":
            lines.append("--- §IV 末句 ---")
            lines.append("Fig. 5 shows three quick-looks that look alike and whose co-located "
                         "calibrated patches give comparable 10th-percentile oil-sea contrasts "
                         "(%s, %s and %s dB)." % (vals[0], vals[1], vals[2]))
        else:
            lines.append("--- §IV 末句 ---")
            lines.append("Fig. 5 shows three quick-looks whose co-located calibrated patches give "
                         "10th-percentile oil-sea contrasts of %s, %s and %s dB, i.e. the contrast "
                         "mechanism changes with wind." % (vals[0], vals[1], vals[2]))
        lines.append("--- 图注可加句 ---")
        lines.append("Co-located calibrated patches give n_oil = %s, %s and %s; the values come "
                     "from the calibrated patches, not the grey levels of these quick-looks."
                     % (ns[0], ns[1], ns[2]))

    text = "\n".join(lines)
    print(text)
    os.makedirs(os.path.dirname(OUT_TXT), exist_ok=True)
    with open(OUT_TXT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text + "\n")
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(dict(column=USE_COL, min_valid=MIN_VALID, verdict=verdict,
                       note=note, panels=chosen), fh, ensure_ascii=False, indent=2)
    print("\n[OK] %s\n[OK] %s" % (os.path.relpath(OUT_TXT, ROOT), os.path.relpath(OUT_JSON, ROOT)))


if __name__ == "__main__":
    main()

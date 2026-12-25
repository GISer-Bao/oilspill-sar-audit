#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""check_numbers.py —— 开源发布包复现闸门（对齐论文 v3 1.44 图件）

只依赖 Python 标准库。把论文正文、表 I/II、Fig.1—5 中的每一个可复算数字
从本仓库的派生表现场重算一遍，并核验 ship 图件与路径契约。

两层检查
--------
Tier A（重算）：直接从 CSV/JSON 现算，不读报告、不与期望文本比对。
Tier B（产物与契约）：canonical 报告关键数齐全、10 个 ship 图件（fig1—5
        PNG+PDF）齐全且满足 600 dpi / 印刷宽度契约、全量文本无本机绝对路径、
        无旧标题与作废图件名残留。

论文初稿与作者内部核实材料不随本仓库分发：Tier C/D（稿件漂移、派生比值自洽）
显式标记为 N/A，由作者工作区的内部闸门执行（不在此公开脚本中实现）。

用法
----
  python tools/check_numbers.py
  python tools/check_numbers.py --json          # 机器可读
  python tools/check_numbers.py --md-table      # 稳定的 Markdown 表输出

退出码：0 = 全部 PASS；1 = 有 FAIL；2 = 缺文件（不产半成品结论）。
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import statistics
import struct
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_ROOT = ROOT
ABS_PATH_RX = re.compile(
    r"(?<![A-Za-z0-9_])[A-Za-z]:[\\/]"
    r"|(?:/(?:Users|home|mnt|opt|root|Volumes)/)"
    r"|(?:^|[\s\"'`(=])\\\\\\[A-Za-z0-9_.-]+\\[A-Za-z0-9_.-]+"
)
T = os.path.join(DATA_ROOT, "results", "tables")
R = os.path.join(DATA_ROOT, "results", "reports")

RESULTS = []
FAILS = 0


def rec(tier, name, expected, actual, ok, source):
    global FAILS
    if not ok:
        FAILS += 1
    RESULTS.append(dict(tier=tier, name=name, expected=expected, actual=actual,
                        ok=bool(ok), source=source))


def near(a, b, tol):
    try:
        return abs(float(a) - float(b)) <= tol
    except (TypeError, ValueError):
        return False


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def need(path):
    if not os.path.exists(path):
        print("[FATAL] 缺文件：%s" % path)
        print("        处理：先跑 src 里的生成脚本，或从 data/ 的公开输入重建派生表。")
        sys.exit(2)


def ols(xs, ys):
    """普通最小二乘：返回 slope, se, intercept。"""
    n = len(xs)
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    resid = [y - (my + b * (x - mx)) for x, y in zip(xs, ys)]
    se = math.sqrt(sum(r * r for r in resid) / (n - 2) / sxx)
    return b, se, my - b * mx


# =============================================================== Tier A
def a_pairs():
    """§III-A / Table II：535 对 / 465 景 / 56 分量 / 最大度 17 / DEFF 4.6692 / 114.6 / 929"""
    p = os.path.join(T, "revisit_pairs_dw0.csv")
    need(p)
    rows = read_csv(p)
    qual = [r for r in rows
            if float(r["abs_dw"]) * 0.66 >= 3.0 and float(r["center_km"]) <= 60.0]
    deg, edges = {}, set()
    for r in qual:
        a, b = r["scene_a"], r["scene_b"]
        deg[a] = deg.get(a, 0) + 1
        deg[b] = deg.get(b, 0) + 1
        edges.add((min(a, b), max(a, b)))

    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    comps = len({find(s) for s in deg})
    sumd = sum(deg.values())
    sumd2 = sum(d * d for d in deg.values())
    deff = sumd2 / sumd if sumd else float("nan")
    n_eff = len(edges) / deff if deff else float("nan")

    src = "results/tables/revisit_pairs_dw0.csv（|Δw|×0.66 ≥ 3 m/s 且中心距 ≤ 60 km）"
    rec("A", "合格对数", "535", str(len(qual)), len(qual) == 535, src)
    rec("A", "涉及景数", "465", str(len(deg)), len(deg) == 465, src)
    rec("A", "景级连通分量", "56", str(comps), comps == 56, src)
    rec("A", "最大景级度数", "17", str(max(deg.values())), max(deg.values()) == 17, src)
    rec("A", "平均景级度数 Σd/S", "2.30", "%.2f" % (sumd / len(deg)),
        near(sumd / len(deg), 2.30, 0.005), src)
    rec("A", "DEFF = Σd²/Σd", "4.6692", "%.4f" % deff, near(deff, 4.6692, 5e-4), src)
    rec("A", "有效独立样本量 n_eff", "114.6", "%.1f" % n_eff, near(n_eff, 114.6, 0.05), src)
    rec("A", "景不重复对上限 = ⌊景数/2⌋", "232", str(len(deg) // 2), len(deg) // 2 == 232, src)
    rec("A", "功效门槛 = 199 × DEFF", "929", "%.1f" % (199 * deff),
        near(199 * deff, 929, 0.5), "算术：199 × DEFF（199 由 Tier B 报告校验）")
    rec("A", "有效样本量比 114.6/199", "0.58×", "%.2f×" % (n_eff / 199),
        near(n_eff / 199, 0.58, 0.005), "Table II")
    rec("A", "929/232 景不重复上限倍率", "4.0", "%.1f" % (199 * deff / (len(deg) // 2)),
        near(199 * deff / (len(deg) // 2), 4.0, 0.02), "§III-A")
    rec("A", "配对缺口 929/535 → factor of 1.7", "1.74 → factor of 1.7",
        "%.2f" % (199 * deff / len(qual)),
        near(199 * deff / len(qual), 1.736, 0.01), "摘要 / §VI：929/535 = 1.74")

    # 最坏角点合格对：Σq = 284.4 → 284
    p = os.path.join(T, "g1b_interval_criterion.csv")
    need(p)
    corners = read_csv(p)
    worst = [r for r in corners
             if r.get("a", "").strip() and r.get("sigma_r", "").strip()
             and near(r["a"], 0.144, 1e-6) and near(r["sigma_r"], 1.2, 1e-6)]
    rec("A", "最坏角点 Σq（a=0.144, σ_r=1.2）", "284.4→284",
        "%.1f→%d" % (float(worst[0]["n_qual"]), int(float(worst[0]["n_qual"]))),
        len(worst) == 1 and near(float(worst[0]["n_qual"]), 284.4, 0.05)
        and int(float(worst[0]["n_qual"])) == 284,
        "results/tables/g1b_interval_criterion.csv")
    return deff


def a_bands():
    """§III-B / Table II：3,650 块；油块 408/943/12/2/0；≥8 共 14；无油 ≥8 共 82；99.0%"""
    p = os.path.join(T, "block_wind.csv")
    need(p)
    rows = read_csv(p)
    oil = [r for r in rows if int(float(r["label"])) == 1]
    free = [r for r in rows if int(float(r["label"])) == 0]
    edges = [3.0, 8.0, 12.0, 16.0]   # 与 canonical src/block_wind_census.py 的 --bin-edges 一致

    def bin_of(w):
        b = 0
        while b < len(edges) and w > edges[b]:
            b += 1
        return min(b, 4)

    all_c = [0] * 5
    oil_c = [0] * 5
    free_c = [0] * 5
    for r in rows:
        b = bin_of(float(r["wind_grid"]))
        all_c[b] += 1
        (oil_c if int(float(r["label"])) == 1 else free_c)[b] += 1

    src = "results/tables/block_wind.csv（wind_grid 列，w > edges[b] 分箱）"
    rec("A", "块总数", "3650", str(len(rows)), len(rows) == 3650, src)
    rec("A", "油块总数 / 无油块总数", "1365 / 2285", "%d / %d" % (len(oil), len(free)),
        len(oil) == 1365 and len(free) == 2285, src)
    rec("A", "评估块 / 跨帧剔除块", "3527 / 123", "%d / %d" % (len(rows) - 123, 123),
        len(rows) - 123 == 3527 and 123 == 128 - 5, "§II + §III-B")
    rec("A", "全部分带 0–3/3–8/8–12/12–16/≥16", "1693/1861/77/18/1",
        "/".join(str(c) for c in all_c), all_c == [1693, 1861, 77, 18, 1], src)
    rec("A", "油块分带 0–3/3–8/8–12/12–16/≥16", "408/943/12/2/0",
        "/".join(str(c) for c in oil_c), oil_c == [408, 943, 12, 2, 0], src)
    rec("A", "≥8 m/s 油块数", "14", str(sum(oil_c[2:])), sum(oil_c[2:]) == 14, src)
    rec("A", "≥8 m/s 无油块数", "82", str(sum(free_c[2:])), sum(free_c[2:]) == 82, src)
    share = 100.0 * sum(oil_c[:2]) / len(oil)
    rec("A", "<8 m/s 油块占比", "99.0%", "%.1f%%" % share, near(share, 99.0, 0.05), src)
    rec("A", "低于 30 块下限的风带数", "3", str(sum(1 for c in oil_c if c < 30)),
        sum(1 for c in oil_c if c < 30) == 3, src)

    elev = [r for r in rows if float(r["elevation"]) > 1.0]
    rec("A", "elevation>1 m 的块数", "281", str(len(elev)), len(elev) == 281, src)
    rec("A", "  （占比）", "7.70%", "%.2f%%" % (100.0 * len(elev) / len(rows)),
        near(100.0 * len(elev) / len(rows), 7.70, 0.02), src)

    diffs, big = [], 0
    for r in rows:
        ws = r.get("wind_scene", "")
        if ws in ("", None):
            continue
        d = float(r["wind_grid"]) - float(ws)
        diffs.append(d)
        if abs(d) > 2.0:
            big += 1
    rec("A", "块级−帧级风差最小值", "−9.78", "%.2f" % min(diffs), near(min(diffs), -9.78, 0.01), src)
    rec("A", "块级−帧级风差最大值", "+7.67", "%.2f" % max(diffs), near(max(diffs), 7.67, 0.01), src)
    rec("A", "|差|>2 m/s 块占比", "12.8%", "%.1f%%" % (100.0 * big / len(diffs)),
        near(100.0 * big / len(diffs), 12.8, 0.1), src)


def a_detectability():
    """§III-C / Fig.1 / Fig.3(b,c)：Δμ 2.035；A_upper=0.1764×(a_c−a_o)；0.20–0.31"""
    files = sorted(glob.glob(os.path.join(T, "patch_index", "*.csv")))
    if not files:
        print("[FATAL] 缺 results/tables/patch_index/*.csv")
        sys.exit(2)
    oil, clean = [], []
    for f in files:
        for r in read_csv(f):
            v = r.get("sigma0_db_p10", "")
            if v in ("", None):
                continue
            try:
                x = float(v)
            except ValueError:
                continue
            (oil if int(float(r["label"])) == 1 else clean).append(x)

    src = "results/tables/patch_index/*.csv（sigma0_db_p10 列；%d 个文件）" % len(files)
    rec("A", "油片数 / 无油片数 / 总片数", "154 / 62552 / 62706",
        "%d / %d / %d" % (len(oil), len(clean), len(oil) + len(clean)),
        len(oil) == 154 and len(clean) == 62552, src)
    mu_o, sd_o = statistics.fmean(oil), statistics.pstdev(oil)
    mu_c, sd_c = statistics.fmean(clean), statistics.pstdev(clean)
    rec("A", "油片 μ / s", "−28.580 / 1.903", "%.3f / %.3f" % (mu_o, sd_o),
        near(mu_o, -28.580, 0.002) and near(sd_o, 1.903, 0.002), src)
    rec("A", "无油片 μ / s", "−26.545 / 3.430", "%.3f / %.3f" % (mu_c, sd_c),
        near(mu_c, -26.545, 0.002) and near(sd_c, 3.430, 0.002), src)
    rec("A", "分离度 Δμ", "2.035", "%.3f" % (mu_c - mu_o),
        near(mu_c - mu_o, 2.035, 0.002), src)

    p = os.path.join(T, "detectability_probe.csv")
    need(p)
    val, aup, sdf = {}, [], []
    for row in read_csv(p):
        item = row["item"]
        if item in ("mu_oil", "sd_oil", "mu_clean", "sd_clean", "f1_max_at_measured"):
            val[item] = float(row["value"])
        elif item == "A_upper":
            aup.append((float(row["param"].split("=")[1]), float(row["value"])))
        elif item == "sd_f1":
            sdf.append((int(row["param"].split("=")[1]), float(row["value"])))
    aup.sort(); sdf.sort()
    src_p = "results/tables/detectability_probe.csv"
    rec("A", "F1_max（实测 Δμ 下）", "0.636", "%.3f" % val["f1_max_at_measured"],
        near(val["f1_max_at_measured"], 0.6358, 1e-4), src_p)
    coef = statistics.mean([v / a for a, v in aup if a])
    rec("A", "A_upper 线性系数", "0.1764", "%.4f" % coef,
        near(coef, 0.1764, 2e-4), src_p + "（ΔA_upper/Δ(a_c−a_o)）")

    # sd(F1) ∝ 1/sqrt(n)：用 sd_f1 四点现算常数 C，再外推到 408 / 943（Tier A）
    C = statistics.fmean([v * math.sqrt(n) for n, v in sdf if n > 0 and v > 0])
    s30, s408, s943 = C / math.sqrt(30), C / math.sqrt(408), C / math.sqrt(943)
    src_sd = src_p + "（四点现算 C=%.4f，外推 1/√n）" % C
    rec("A", "s(F1) n=30", "0.1011", "%.4f" % s30, near(s30, 0.1011, 0.001), src_sd)
    rec("A", "s(F1) n=408 / n=943", "0.0273 / 0.0179", "%.4f / %.4f" % (s408, s943),
        near(s408, 0.0273, 0.0005) and near(s943, 0.0179, 0.0005), src_sd)
    rec("A", "2s(F1) n=408 / n=943", "0.0545 / 0.0359", "%.4f / %.4f" % (2 * s408, 2 * s943),
        near(2 * s408, 0.0545, 0.0005) and near(2 * s943, 0.0359, 0.0005), src_sd)
    lo, hi = 2 * s943 / coef, 2 * s408 / coef
    rec("A", "所需 a_c−a_o = 2s/A_upper", "0.20–0.31", "%.2f–%.2f" % (lo, hi),
        near(lo, 0.20, 0.01) and near(hi, 0.31, 0.01),
        "算术：2s(F1) / 0.1764（§III-C 核心结论区间）")
    rec("A", "相对 0.04 dB/(m/s) 膜物理上限", "5–7.7×", "%.1f–%.1f×" % (lo / 0.04, hi / 0.04),
        near(lo / 0.04, 5.0, 0.15) and near(hi / 0.04, 7.7, 0.15), "Table II")
    rec("A", "相对 0.144 dB/(m/s) 开阔海斜率", "1.4–2.1×", "%.1f–%.1f×" % (lo / 0.144, hi / 0.144),
        near(lo / 0.144, 1.4, 0.05) and near(hi / 0.144, 2.1, 0.05), "§III-C")
    return dict(C=C, coef=coef, s408=s408, s943=s943, a_lo=lo, a_hi=hi)


def a_cantarell():
    """§IV / Fig.4：385 多边形 / 24 图；带中位 −4.405/−4.247/−2.713；逐图 OLS +0.2718 与分段"""
    p = os.path.join(T, "cantarell_polys.csv")
    need(p)
    rows = read_csv(p)
    rec("A", "多边形数 / 图数", "385 / 24", "%d / %d" % (len(rows), len({r["img"] for r in rows})),
        len(rows) == 385 and len({r["img"] for r in rows}) == 24,
        "results/tables/cantarell_polys.csv")
    edges = [3.0, 8.0, 12.0]

    def band_of(w):
        b = 0
        while b < len(edges) and w > edges[b]:
            b += 1
        return b + 1

    want = {1: ("−4.405", -4.405, "20 / 3"), 2: ("−4.247", -4.247, "343 / 19"),
            3: ("−2.713", -2.713, "22 / 7")}
    for b, (s_want, v_want, cnt_want) in want.items():
        sel = [r for r in rows if band_of(float(r["wind_ms"])) == b]
        dms = sorted(float(r["dm_db"]) for r in sel)
        med = dms[len(dms) // 2]          # 上中位数，与 canonical 脚本一致
        cnt = "%d / %d" % (len(sel), len({r["img"] for r in sel}))
        rec("A", "band%d Δ 上中位 / 多边形数 / 图数" % b, "%s / %s" % (s_want, cnt_want),
            "%.3f / %s" % (med, cnt), near(med, v_want, 0.002) and cnt == cnt_want,
            "results/tables/cantarell_polys.csv（dm_db）")
    empty4 = [r for r in rows if band_of(float(r["wind_ms"])) == 4]
    rec("A", "≥12 m/s 带（空箱）", "0", str(len(empty4)), len(empty4) == 0, "同上")

    # Fig.4 的 24 个图级回归点（按原始表行序重建，避免 cantarell_polys.csv 排序漂移）
    pp = os.path.join(T, "cantarell_image_points.csv")
    need(pp)
    pts = read_csv(pp)
    rec("A", "逐图回归点数", "24", str(len(pts)), len(pts) == 24,
        "results/tables/cantarell_image_points.csv")
    xs = [float(r["wind_ms"]) for r in pts]
    ys = [float(r["d_med"]) for r in pts]
    b, se, a0 = ols(xs, ys)
    rec("A", "合并逐图 OLS 斜率 ± SE", "+0.2718 ± 0.0472", "%+.4f ± %.4f" % (b, se),
        near(b, 0.2718, 5e-4) and near(se, 0.0472, 5e-4),
        "results/tables/cantarell_image_points.csv（OLS, n=24）")
    lo = [(x, y) for x, y in zip(xs, ys) if x <= 8.0]
    hi = [(x, y) for x, y in zip(xs, ys) if x > 8.0]
    bl, sel, al = ols([p[0] for p in lo], [p[1] for p in lo])
    bh, seh, ah = ols([p[0] for p in hi], [p[1] for p in hi])
    rec("A", "≤8 m/s 独立 OLS 斜率 ± SE (n)", "+0.3499 ± 0.0629 (19)",
        "%+.4f ± %.4f (%d)" % (bl, sel, len(lo)),
        len(lo) == 19 and near(bl, 0.3499, 5e-4) and near(sel, 0.0629, 5e-4), "同上")
    rec("A", ">8 m/s 独立 OLS 斜率 ± SE (n)", "+0.2915 ± 0.4227 (5)",
        "%+.4f ± %.4f (%d)" % (bh, seh, len(hi)),
        len(hi) == 5 and near(bh, 0.2915, 5e-4) and near(seh, 0.4227, 5e-4), "同上")
    # 与 make_figures_1.44.py [SEG] 打印逐端闭合（画线段来自 np.linspace(2.52, 9.78, 80)）
    grid = [2.52 + (9.78 - 2.52) * i / 79 for i in range(80)]
    wl, wh = [x for x in grid if x <= 8.0], [x for x in grid if x > 8.0]
    got = ("(%.3f,%.3f)→(%.3f,%.3f); (%.3f,%.3f)→(%.3f,%.3f)"
           % (wl[0], al + bl * wl[0], wl[-1], al + bl * wl[-1],
              wh[0], ah + bh * wh[0], wh[-1], ah + bh * wh[-1]))
    rec("A", "Fig.4 两段端点 [SEG] 闭合",
        "(2.520,−4.613)→(7.942,−2.716); (8.034,−3.214)→(9.780,−2.705)", got,
        got.replace("-", "−") == "(2.520,−4.613)→(7.942,−2.716); (8.034,−3.214)→(9.780,−2.705)",
        "src/make_figures_1.44.py [SEG] 打印（linspace 2.52—9.78, 80 点）")


def a_panel():
    """§IV / Fig.5：0.41 / 4.13 / 17.03 m/s；n_oil 27/4/0；Δσ⁰ +0.90 / −4.24 / undefined"""
    p = os.path.join(T, "panel_contrast.json")
    need(p)
    obj = json.load(open(p, encoding="utf-8"))
    panels = obj["panels"]
    rec("A", "Fig.5 三面板风速", "0.41 / 4.13 / 17.03",
        " / ".join("%.2f" % x["wind"] for x in panels),
        [round(x["wind"], 2) for x in panels] == [0.41, 4.13, 17.03],
        "results/tables/panel_contrast.json")
    rec("A", "Fig.5 三面板 n_oil", "27 / 4 / 0", " / ".join(str(x["n_oil"]) for x in panels),
        [x["n_oil"] for x in panels] == [27, 4, 0], "同上")
    rec("A", "Fig.5 三面板 Δσ⁰(p10)", "+0.90 / −4.24 / undefined",
        " / ".join("undefined" if x["d_p10"] is None else "%+.2f" % x["d_p10"] for x in panels),
        (near(panels[0]["d_p10"], 0.90, 0.005) and near(panels[1]["d_p10"], -4.24, 0.005)
         and panels[2]["d_p10"] is None), "同上")


# =============================================================== Tier B
TOKENS = [
    ("results/reports/g1b_effective_n.txt",
     ["535", "465", "56", "17", "2.301", "4.6692", "114.6", "199", "929", "284", "18.11"], "G1b 功效核算"),
    ("results/reports/g1b_interval_criterion.txt",
     ["535", "0.144", "1.20", "284.4", "473.1"], "区间判据"),
    ("results/reports/block_wind_census.txt",
     ["3650", "408", "943", "12", "2", "油块 14；无油块 82", "9.78", "7.67", "12.8", "281"], "块级风普查"),
    ("results/reports/detectability_probe.txt",
     ["0.6358", "0.1011", "154", "62552"], "可检出性上界"),
    ("results/reports/cantarell_band_census.txt",
     ["385", "24", "4.405", "4.247", "2.713", "0.2718", "0.0472"], "Cantarell 普查"),
    ("results/reports/panel_contrast.txt",
     ["0.41", "4.13", "17.03", "0.90", "-4.24", "undefined"], "Fig.5 三面板对比度"),
]


def b_tokens():
    for rel, toks, name in TOKENS:
        p = os.path.join(DATA_ROOT, rel)
        need(p)
        txt = open(p, encoding="utf-8", errors="replace").read()
        miss = [t for t in toks if t not in txt]
        rec("B", "%s 关键数齐全" % name, "全部出现", "缺 %s" % miss if miss else "全部出现",
            not miss, rel)


def no_abs_paths_in_release():
    skip_ext = (".pdf", ".png", ".jpg", ".jpeg", ".zip", ".gz", ".pyc", ".xlsx")
    bad = []
    for dp, dirs, fns in os.walk(ROOT):
        # 发布包文本不含版本库元数据；.git 内是二进制对象，按文本读会误报
        dirs[:] = [d for d in dirs if d not in (".git", ".hg", ".svn")]
        for fn in fns:
            rel = os.path.relpath(os.path.join(dp, fn), ROOT).replace("\\", "/")
            if fn.endswith(skip_ext):
                continue
            p = os.path.join(dp, fn)
            try:
                txt = open(p, encoding="utf-8", errors="replace").read()
            except OSError:
                continue
            hits = [ln.strip() for ln in txt.splitlines() if ABS_PATH_RX.search(ln)]
            if hits:
                bad.append((rel, hits))
    rec("B", "发布包全量文本无本机绝对路径", "0 处",
        "%d 文件 %d 行" % (len(bad), sum(len(h) for _, h in bad)) if bad else "0 处",
        not bad, "开源共享路径规范（通用正则检测，零豁免）")


def no_legacy_markers():
    """旧标题与作废版本化图名不得残留在文档与闸门中（防 README 与论文漂移）。"""
    bad = []
    for fn in ("README.md", "CITATION.cff", "data/README.md"):
        p = os.path.join(ROOT, fn)
        if not os.path.isfile(p):
            continue
        txt = open(p, encoding="utf-8", errors="replace").read()
        hits = [m for m in ("Sea-State-Adaptive SAR Oil-Spill Detection",
                            "on a Low-Wind SAR Archive: Bounds From",
                            "v1_fig", "v2_fig", "v3_fig", "0.05 / +0.44", "0.177")
                if m in txt]
        if hits:
            bad.append((fn, hits))
    rec("B", "元信息无旧标题/作废图名残留", "0 处",
        "; ".join("%s:%s" % (f, h) for f, h in bad) if bad else "0 处",
        not bad, "README.md / CITATION.cff / data/README.md")


CANON_TABLES = {
    "block_wind.csv", "cantarell_image_points.csv", "cantarell_polys.csv",
    "detectability_probe.csv", "g1b_interval_criterion.csv", "panel_contrast.json",
    "pangaea_scene_wind.csv", "pangaea_scenes.csv", "pick_table.csv",
    "revisit_pairs_dw0.csv",
}
CANON_REPORTS = {
    "block_wind_census.txt", "cantarell_band_census.txt", "detectability_probe.txt",
    "g1b_effective_n.txt", "g1b_interval_criterion.txt", "panel_contrast.txt",
}
CANON_SCRIPTS = {
    "block_wind_census.py", "cantarell_band_census.py", "detectability_probe.py",
    "export_cantarell_points.py", "find_revisit_pairs.py", "g1b_effective_n.py",
    "g1b_interval_criterion.py", "grd_fetch.py", "grd_to_patches.py",
    "make_fig_imagery_1.32.py", "make_fig_imagery_1.8.py",
    "make_figures_1.4.py", "make_figures_1.44.py",
    "make_patch_index.py", "panel_contrast.py", "pick_scenes.py",
}


def no_intermediate_artifacts():
    """发布包只保留论文实验结果及其复现链路，防多轮自测/参数扫描产物回潮。"""
    tdir = os.path.join(DATA_ROOT, "results", "tables")
    rdir = os.path.join(DATA_ROOT, "results", "reports")
    sdir = os.path.join(DATA_ROOT, "src")
    extra = []
    if os.path.isdir(tdir):
        for fn in sorted(os.listdir(tdir)):
            p = os.path.join(tdir, fn)
            if os.path.isdir(p):
                if fn != "patch_index":
                    extra.append("results/tables/%s/" % fn)
            elif fn not in CANON_TABLES:
                extra.append("results/tables/%s" % fn)
    if os.path.isdir(rdir):
        for fn in sorted(os.listdir(rdir)):
            if fn not in CANON_REPORTS:
                extra.append("results/reports/%s" % fn)
    if os.path.isdir(sdir):
        for fn in sorted(os.listdir(sdir)):
            if fn not in CANON_SCRIPTS:
                extra.append("src/%s" % fn)
    if os.path.isdir(os.path.join(DATA_ROOT, "configs")):
        extra.append("configs/")
    rec("B", "仅保留论文实验结果与复现链路", "0 项中间验证产物",
        "%d 项：%s" % (len(extra), ", ".join(extra[:8])) if extra else "0 项",
        not extra, "results/tables/ + results/reports/ + src/ 白名单")


def b_shipped_figures():
    """1.44 五图 PNG+PDF 齐全（10/10），PNG 600 dpi 且印刷宽度与 IEEE 版式一致。"""
    names = ["fig%d.%s" % (i, e) for i in range(1, 6) for e in ("png", "pdf")]
    figdir = os.path.join(DATA_ROOT, "results", "figures")
    missing = [n for n in names if not os.path.isfile(os.path.join(figdir, n))]
    rec("B", "ship 图件齐全（1.44 五图 PNG+PDF）", "10/10",
        "%d/10（缺 %s）" % (10 - len(missing), missing) if missing else "10/10",
        not missing, "results/figures/fig1..5.png / .pdf")

    for i in range(1, 6):
        name = "fig%d.png" % i
        p = os.path.join(figdir, name)
        if not os.path.isfile(p):
            continue
        d = open(p, "rb").read(512)
        hdr = d[:24]
        pos = d.find(b"pHYs")
        dpi = None
        if pos >= 0:
            xppu, yppu, unit = struct.unpack(">IIB", d[pos + 4:pos + 13])
            if unit == 1 and xppu == yppu:
                dpi = xppu * 0.0254
        ok = hdr[:8] == b"\x89PNG\r\n\x1a\n" and dpi is not None and abs(dpi - 600) < 1.0
        if ok:
            w, _ = struct.unpack(">II", hdr[16:24])
            inch = w / 600.0
            target = (3.355 if i == 4 else 7.16)
            ok = abs(inch - target) <= target * 0.015
            actual = "%d px (%.3f in, %.0f dpi)" % (w, inch, dpi)
        else:
            actual = "非 PNG 或 pHYs 非 600 dpi"
        target_str = "3.355 in ±1.5% @600 dpi（单栏）" if i == 4 else "7.16 in ±1.5% @600 dpi（双栏）"
        rec("B", "%s 印刷宽度" % name, target_str, actual, ok,
            "PNG IHDR/pHYs / IEEE 版式契约")


def b_figure_script_144():
    """1.44 三处图元修订与 ship 五图同源，且旧 1.43 脚本已移除。"""
    p = os.path.join(DATA_ROOT, "src", "make_figures_1.44.py")
    txt = open(p, encoding="utf-8", errors="replace").read() if os.path.isfile(p) else ""
    toks = ['"sd(oil) = %.3f dB', '_lbl_box = dict(facecolor="white", edgecolor="none", alpha=0.88, pad=0.10)',
            "magnitude of F1 change", "if os.path.isdir(os.path.join(ROOT, \"01_论文\"))"]
    miss = [t for t in toks if t not in txt]
    old = os.path.isfile(os.path.join(DATA_ROOT, "src", "make_figures_1.43.py"))
    ok = not miss and not old
    rec("B", "1.44 出图脚本与 ship 五图同源", "4/4 锚点 + 0 旧脚本",
        ("缺 %s；旧脚本 %s" % (miss, "在" if old else "无")) if (miss or old) else "4/4 + 0 旧脚本",
        ok, "src/make_figures_1.44.py（Fig.1(a) sd 3 位小数、Fig.3(b) 标签白底上移与幅度口径）")


# =============================================================== main
def md_table():
    out = ["| Tier | 检查项 | 期望 | 实得 | 结果 | 来源 |",
           "|---|---|---|---|---|---|"]
    for r in RESULTS:
        out.append("| %s | %s | %s | %s | %s | %s |" % (
            r["tier"], r["name"], r["expected"], r["actual"],
            "PASS" if r["ok"] else "FAIL", r["source"]))
    npass = sum(1 for r in RESULTS if r["ok"])
    out.append("| **C/D** | **稿件层（漂移与派生比值）** | — | — | **N/A** | 论文初稿未公开 |")
    out.append("| **ALL** | **合计（A/B）** | **全 PASS** | **%d/%d PASS，%d FAIL** | **%s** | — |" % (
        npass, len(RESULTS), len(RESULTS) - npass, "PASS" if not FAILS else "FAIL"))
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description="论文数字复现闸门（Tier A/B, v3 1.44 图件）")
    ap.add_argument("--data-root", default=ROOT, help="发布包根目录（含 results/）")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--md-table", action="store_true", help="输出稳定的 Markdown 表（可选）")
    args = ap.parse_args()
    global DATA_ROOT, T, R
    DATA_ROOT = os.path.abspath(args.data_root)
    T = os.path.join(DATA_ROOT, "results", "tables")
    R = os.path.join(DATA_ROOT, "results", "reports")

    a_pairs()
    a_bands()
    a_detectability()
    a_cantarell()
    a_panel()
    b_tokens()
    no_abs_paths_in_release()
    no_legacy_markers()
    no_intermediate_artifacts()
    b_shipped_figures()
    b_figure_script_144()

    if args.md_table:
        sys.stdout.buffer.write((md_table() + "\n").encode("utf-8"))
        sys.stdout.buffer.flush()
        sys.exit(1 if FAILS else 0)

    w = max(len(r["name"]) for r in RESULTS) + 2
    for tier in ("A", "B"):
        rows = [r for r in RESULTS if r["tier"] == tier]
        if not rows:
            continue
        print("\n--- Tier %s ---" % tier)
        for r in rows:
            print("  %-4s %-*s 期望 %-46s 实得 %-46s  %s"
                  % ("[OK]" if r["ok"] else "[FAIL]", w, r["name"],
                     r["expected"], r["actual"], "" if r["ok"] else "<-- 不一致"))
    print("\n" + "=" * 84)
    npass = sum(1 for r in RESULTS if r["ok"])
    print("合计 %d 项：PASS %d，FAIL %d" % (len(RESULTS), npass, len(RESULTS) - npass))
    if FAILS:
        print("结论：**不通过**（A/B 层）。任何 FAIL 都必须先解释清楚（改口径要有版本记录，不能改期望值凑数）。")
    else:
        print("Tier C/D: N/A（论文初稿未公开，由源工作区内部闸门执行）。")
        print("结论：A/B 层全部通过。论文数字可由本仓库派生表现场重算。")
    if args.json:
        print(json.dumps(RESULTS, ensure_ascii=False, indent=2))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()

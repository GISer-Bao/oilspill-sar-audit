#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""make_fig_imagery_1.32.py —— Fig.5 A1 重绘（真实 VOC 油膜框 + 实测值标题）

相对 figures_1.8/fig5.png 的变化（1.8 原件不覆盖）：
  1. 三幅独立拉伸的 ESA 幅度快视图仍不可横向比较，但每幅标题写入本景实测
     w、Δσ⁰ 与 6.4 km 含油片数（取自 results/patch_index_*.csv，与
     results/reports/panel_contrast.txt 同源）；
  2. 叠加 PANGAEA 10.1594/PANGAEA.980773 的 PASCAL-VOC 油膜标注框
     （按 Sentinel_ID 精确匹配同一景 + 油片聚集区，6 / 2 / 0 个）；
     线宽由 0.75 提到 1.3 pt；(b) 的两个框仅 0.6–1.6 km 且贴右上角，
     另加红色指示箭头定位，避免整景尺度下肉眼漏看；
  3. 与 1.8 版共用 7.16 in × 600 dpi、8 pt 与经纬轴几何，仅把画布高由
     1.96 调到 2.06 in 以容纳三行标题；输出 figures_1.32/fig5.png/.pdf
     （只改图，不改 1.32 正文与图注锚点）。

用法（用含 matplotlib/numpy 的 dataflow 环境）：
  python src/make_fig_imagery_1.32.py \
      --out "01_论文/v3_GRSL_fig5/figures_1.32/fig5.png"
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import os
import statistics
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
META = os.path.join(ROOT, "data", "refs", "pangaea_980773_meta.tsv")
EXPECTED_KEYS = (
    "20191015T035216_20191015T035241_029464_035A19_207B",
    "20190104T155638_20190104T155703_025330_02CD9D_AC3C",
    "20190324T035850_20190324T035915_015491_01D05D_576D",
)
EXPECTED_OBJ = (6, 2, 0)

# 复用 1.8 的几何与环境常量（文件名含点号，用 importlib 加载）
_spec = importlib.util.spec_from_file_location(
    "make_fig_imagery_1_8", os.path.join(HERE, "make_fig_imagery_1.8.py"))
m18 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m18)


def index_path(scene_key):
    """按 产品尾 / 轨道号 定位 patch_index_*.csv（576D 用轨道号 015491）。"""
    parts = scene_key.split("_")
    tail, orbit = parts[-1], parts[2]
    for d in (os.path.join(ROOT, "results", "tables", "patch_index"),
              os.path.join(ROOT, "results")):
        for name in ("patch_index_%s_full.csv" % tail,
                     "patch_index_%s.csv" % tail,
                     "patch_index_%s.csv" % orbit):
            p = os.path.join(d, name)
            if os.path.isfile(p):
                return p
    raise SystemExit("[FATAL] 缺索引：%s / %s" % (tail, orbit))


def panel_stats(scene_key):
    """从 patch_index_*.csv 现算 n_oil / Δσ⁰（与 panel_contrast.py 同口径）。"""
    path = index_path(scene_key)
    oil, sea = [], []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            if float(row.get("valid_ratio", "0") or 0) < 0.9:
                continue
            if int(float(row.get("artifact_flag", "0") or 0)) != 0:
                continue
            p10 = float(row["sigma0_db_p10"])
            (oil if int(float(row["label"])) == 1 else sea).append(p10)
    n_oil = len(oil)
    d = statistics.median(oil) - statistics.median(sea) if oil and sea else None
    return n_oil, d


def load_pangaea_oil_objects(scene_key, oil_patches):
    """取同一景的 PASCAL-VOC 油对象四角（经纬度），排除邻景重叠。"""
    if not oil_patches:
        return []
    lines = open(META, encoding="utf-8").read().splitlines()
    rows = [l.split("\t") for l in lines[50:] if l.strip()]
    lons = [float(r["lon_center"]) for r in oil_patches]
    lats = [float(r["lat_center"]) for r in oil_patches]
    box = (min(lons) - 0.05, max(lons) + 0.05,
           min(lats) - 0.05, max(lats) + 0.05)
    out = []
    for r in rows:
        if len(r) < 26 or scene_key not in r[7] or not r[18].strip():
            continue
        ul = (float(r[18]), float(r[19]))
        if not (box[0] <= ul[0] <= box[1] and box[2] <= ul[1] <= box[3]):
            continue
        ur = (float(r[20]), float(r[21]))
        br = (float(r[22]), float(r[23]))
        bl = (float(r[24]), float(r[25]))
        out.append([ul, ur, br, bl])
    return out


def main():
    ap = argparse.ArgumentParser(description="Fig.5 A1 重绘（真实 VOC 框 + 实测值）")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    winds = m18.load_wind()
    items = m18.list_safes()
    trio = m18.pick_three(items, winds)
    keys = [k for _, k, _, _ in trio]
    assert tuple(keys) == EXPECTED_KEYS, "三帧与 panel_contrast 不一致：%s" % keys

    # 读 PANGAEA 数据矩阵中的油片中心（用于界定同景油膜聚集区）
    lines = open(META, encoding="utf-8").read().splitlines()
    mrows = [l.split("\t") for l in lines[50:] if l.strip()]

    g = m18.GEOM["b"]
    H, ax_bottom = 2.06, 0.48
    fig = plt.figure(figsize=(m18.PRINT_W2, H), dpi=m18.DPI)

    for i, (w, key, ql, kml) in enumerate(trio):
        rect, (lon0, lon1, lat0, lat1) = m18.rectify(ql, kml)
        tail = key.split("_")[-1]
        ipath = index_path(key)
        oil_patches = [r for r in csv.DictReader(open(ipath, newline="", encoding="utf-8-sig"))
                       if int(float(r["label"])) == 1
                       and float(r["valid_ratio"]) >= 0.9
                       and int(float(r["artifact_flag"])) == 0]
        n_oil, d = panel_stats(key)
        polys = load_pangaea_oil_objects(key, oil_patches)
        assert len(polys) == EXPECTED_OBJ[i], \
            "%s VOC 框数 %d != 预期 %d" % (tail, len(polys), EXPECTED_OBJ[i])

        ax = fig.add_axes([g["x0"][i] / m18.PRINT_W2, ax_bottom / H,
                           g["ax_w"] / m18.PRINT_W2, g["ax_h"] / H])
        ax.imshow(rect, extent=[lon0, lon1, lat0, lat1], aspect="auto", origin="upper")
        for poly in polys:
            ax.add_patch(Polygon(poly, closed=True, fill=False,
                                 edgecolor="#ff2b2b", linewidth=1.3, zorder=5))
        if i == 1 and polys:
            # (b) 的 VOC 框仅 0.6–1.6 km 且贴右上角，整景尺度下不足 5 px，加箭头定位
            tx = min(p[0] for poly in polys for p in poly)
            ty = min(p[1] for poly in polys for p in poly)
            ax.annotate("", xy=(tx, ty), xytext=(tx - 0.28, ty - 0.20),
                        arrowprops=dict(arrowstyle="-|>", color="#ff2b2b",
                                        lw=0.9, mutation_scale=8),
                        zorder=6)
        for s in ax.spines.values():
            s.set_linewidth(0.6)
        xt, xf = m18.tick_vals(lon0, lon1)
        yt, yf = m18.tick_vals(lat0, lat1)
        ax.set_xticks(xt); ax.set_xticklabels([xf % t for t in xt], fontsize=7.5)
        ax.set_yticks(yt); ax.set_yticklabels([yf % t for t in yt], fontsize=7.5)
        ax.tick_params(axis="both", length=2.5, width=0.6, pad=2)
        ax.set_xlabel(r"Longitude (°E)", fontsize=8, labelpad=3)
        ax.set_ylabel(r"Latitude (°N)", fontsize=8, labelpad=3)

        cx = (g["x0"][i] + g["ax_w"] / 2) / m18.PRINT_W2
        t0 = key.split("_")[0]
        d_txt = ("undefined" if d is None else "%+.2f" % d)
        fig.text(cx, (ax_bottom + g["ax_h"] + 0.33) / H,
                 "%s UTC" % t0[:13].replace("T", " "),
                 ha="center", va="bottom", fontsize=8.0)
        fig.text(cx, (ax_bottom + g["ax_h"] + 0.20) / H,
                 r"$w$ = %.2f m s$^{-1}$" % w,
                 ha="center", va="bottom", fontsize=8.0)
        fig.text(cx, (ax_bottom + g["ax_h"] + 0.05) / H,
                 r"$\Delta\sigma^{0}$ = %s dB ($n_{\rm oil}$ = %d)" % (d_txt, n_oil),
                 ha="center", va="bottom", fontsize=7.6)
        fig.text(cx, 0.12 / H, ("(a)", "(b)", "(c)")[i],
                 ha="center", va="top", fontsize=8, fontname="Times New Roman")
        print("  %s w=%.2f d=%s n_oil=%d VOC_boxes=%d" % (tail, w, d_txt, n_oil, len(polys)))

    out = args.out
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    base, _ = os.path.splitext(out)
    fig.savefig(base + ".png")
    fig.savefig(base + ".pdf")
    plt.close(fig)
    print("[OK] %s.png / .pdf (%.2f in x %.2f in @ %d dpi)" %
          (base, m18.PRINT_W2, H, m18.DPI))


if __name__ == "__main__":
    main()

#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""make_fig_imagery_1.8.py —— 影像对比图 1.8 版（v2 Fig.1(a) / v3 Fig.5）

1.8 变更（相对 make_fig_imagery.py，1.0 基线保留不覆盖）
--------------------------------------------------------
1. 字号与印刷宽度一致：1.0 版 `bbox_inches="tight"` 裁出 5.85 in 宽，
   docx 统一 `width=Inches(7.16)` 插入后把 8 pt 放大到 9.8 pt（比
   Fig.1—4 的 8 pt 大约 22%）。本版改用绝对 `add_axes` + 固定
   7.16 in × 600 dpi 画布、**不**做 tight 裁切，使 docx 1:1 插入后
   图内文字真正为 8 pt，与 8 pt 图注同级；dpi 亦与 Fig.1—4 统一为 600。
2. 消除图间过大空白：1.0 版 GridSpec 单元格约 3.1:1 而 quick-look 为
   1.50:1，`imshow(aspect="equal")` 居中缩小，每侧留 ~0.58 in 空白。
   本版按像素宽高比定 axes 尺寸，间距压到 0.46 in（含 y 轴刻度）。
3. 横轴/纵轴经纬度坐标刻度：按每帧 SAFE 自带的
   `preview/map-overlay.kml` 中 ESA `<gx:LatLonQuad>` 四角坐标
   （`<href>quick-look.png</href>`，与本图所用影像直接绑定）求透视变换，
   把斜视幅度快视图重采样到 WGS84 等经纬度网格，再以
   `Longitude (°E)` / `Latitude (°N)` 规则刻度轴作图。四角 footprint 外
   填白；不叠标注框、不承担统计判定，图注须同步说明配准来源。

数据来源（零下载，全部在本地）
------------------------------
data/raw/grd_safe/<SAFE>/preview/quick-look.png    幅度快视图（非定标 σ⁰）
data/raw/grd_safe/<SAFE>/preview/map-overlay.kml   ESA 四角经纬度（gx:LatLonQuad）
results/pangaea_scene_wind.csv                     景级风速（仅供标注）

用法
----
  python src\\make_fig_imagery_1.8.py --mode a --out "01_论文\\v2_GRSL_imagery\\figures_1.8\\fig1.png"
  python src\\make_fig_imagery_1.8.py --mode b --out "01_论文\\v3_GRSL_fig5\\figures_1.8\\fig5.png"
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import re
import subprocess
import sys

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg
    import numpy as np
    from matplotlib.patches import FancyArrowPatch, Rectangle
except Exception as exc:  # pragma: no cover
    # 与 make_figures_1.4.py 一致：当前解释器缺兼容的 matplotlib/numpy 时，
    # 自动转交含 matplotlib 的 dataflow 环境，命令形式无需改写。
    _DATAFLOW = os.environ.get("OILSPILL_DATAFLOW_PYTHON", "")
    if not _DATAFLOW:
        _roots = [os.environ.get(k, "") for k in ("CONDA_ROOT", "CONDA_PREFIX")]
        _roots += [sys.prefix, os.path.dirname(sys.prefix)]
        _roots += [os.path.join(os.path.expanduser("~"), n) for n in ("anaconda3", "miniconda3")]
        for _r in _roots:
            if not _r:
                continue
            _conda_root = (os.path.dirname(os.path.dirname(_r))
                           if os.path.basename(os.path.dirname(_r)) == "envs" else _r)
            for _cand in (os.path.join(_conda_root, "envs", "dataflow", "python.exe"),
                          os.path.join(_conda_root, "python.exe")):
                if os.path.isfile(_cand) and subprocess.call(
                        [_cand, "-c", "import matplotlib.pyplot, numpy"],
                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL) == 0:
                    _DATAFLOW = _cand
                    break
            if _DATAFLOW:
                break
    _GUARD = "_MAKE_FIGURES_RELAUNCHED"
    if (os.environ.get(_GUARD) != "1"
            and os.path.isfile(_DATAFLOW)
            and os.path.normcase(os.path.abspath(_DATAFLOW)) != os.path.normcase(os.path.abspath(sys.executable))):
        print("[INFO] 当前解释器缺 matplotlib/numpy（%s），转交 %s" % (exc, _DATAFLOW), flush=True)
        env = os.environ.copy()
        env[_GUARD] = "1"
        sys.exit(subprocess.call([_DATAFLOW, os.path.abspath(__file__)] + sys.argv[1:], env=env))
    print("[FATAL] 需要 matplotlib 与 numpy：%s" % exc)
    print("        请激活含 matplotlib/numpy 的 Python 环境，或设置 OILSPILL_DATAFLOW_PYTHON")
    sys.exit(1)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                     # 物理条件化感知/
RAW = os.path.join(ROOT, "data", "raw", "grd_safe")
RES = os.path.join(ROOT, "results")
# 发布包把结果表放在 results/tables/；仅在 results/ 下没有风表时切换，保证两处均可直接运行
if not os.path.isfile(os.path.join(RES, "pangaea_scene_wind.csv")) and os.path.isdir(
        os.path.join(RES, "tables")):
    RES = os.path.join(RES, "tables")

SCENE_RE = re.compile(
    r"(20\d{6}T\d{6})_(20\d{6}T\d{6})_(\d{6})_([0-9A-F]{6})_([0-9A-F]{4})", re.I)

# IEEE 印刷几何：与 make_figures_1.4.py 一致
PRINT_W2 = 7.16        # 跨两栏印刷宽度（in）
DPI = 600              # 与 Fig.1—4 统一；docx 1:1 插入后字号所见即所得
plt.rcParams.update({
    "font.family": "Times New Roman",
    "font.size": 8,                   # IEEE：figure text = 8 pt
    "axes.titlesize": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,           # 与 Fig.1—4 刻度同级
    "ytick.labelsize": 7.5,
    "axes.linewidth": 0.7,
    "mathtext.fontset": "stix",
    "pdf.fonttype": 42,
    "figure.dpi": 120,
    "savefig.dpi": DPI,
})

# 三幅带经纬轴的影像：保持 ~1.40 地理宽高比不变形，且让 v2/v3 均落在 GRSL 5 页内
# mode b（Fig.5）：1.54 x 1.10 in，左右对称留白 0.83 in，图间 0.44 in（含 y 轴刻度与轴名）
# mode a（v2 Fig.1 含下排设计）：1.34 x 0.96 in，左右对称留白 1.07 in，图间 0.50 in
GEOM = {
    "a": dict(ax_w=1.34, ax_h=0.96, x0=[1.07, 2.91, 4.75]),
    "b": dict(ax_w=1.54, ax_h=1.10, x0=[0.83, 2.81, 4.79]),
}


def load_wind():
    """返回 {scene_key: wind}；scene_key 形如 '20190104T155638_..._AC3C'。"""
    out = {}
    for name in ("pangaea_scene_wind.csv", "pick_table.csv"):
        path = os.path.join(RES, name)
        if not os.path.exists(path):
            continue
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rdr = csv.DictReader(fh)
            cols = rdr.fieldnames or []
            wind_col = next((c for c in cols if c and "wind" in c.lower()), None)
            id_col = next((c for c in cols if c and ("scene" in c.lower() or "id" in c.lower())), None)
            if not (wind_col and id_col):
                continue
            for row in rdr:
                m = SCENE_RE.search(row.get(id_col, "") or "")
                try:
                    w = float(row[wind_col])
                except (TypeError, ValueError):
                    continue
                if m:
                    out.setdefault(m.group(0).upper(), w)
    return out


def list_safes():
    if not os.path.isdir(RAW):
        raise SystemExit("[FATAL] 缺目录 %s；Fig.5 的未定标 quick-look.png 与 map-overlay.kml "
                         "来自 1,063 个 Sentinel-1 SAFE 产品（约 1.9 TB），不随开源包分发；"
                         "获取方式见 data/README.md。Fig.5 的 PNG/PDF 已随(results/figures/)发布。"
                         % RAW)
    items = []
    for name in sorted(os.listdir(RAW)):
        if not name.upper().endswith(".SAFE"):
            continue
        safe = os.path.join(RAW, name)
        ql = os.path.join(safe, "preview", "quick-look.png")
        kml = os.path.join(safe, "preview", "map-overlay.kml")
        m = SCENE_RE.search(name)
        if os.path.exists(ql) and m:
            if not kml or not os.path.isfile(kml):
                raise SystemExit("[FATAL] 缺 ESA 地理配准文件：%s" % kml)
            items.append((m.group(0).upper(), ql, kml))
    return items


def pick_three(items, winds):
    """按风速挑低/中/高三帧；缺风速的帧不参与挑选。"""
    cand = [(winds[k], k, ql, kml) for k, ql, kml in items if k in winds]
    if len(cand) < 3:
        raise SystemExit("[FATAL] 有风速的帧不足 3 个（实得 %d）" % len(cand))
    cand.sort()
    return [cand[0], cand[len(cand) // 2], cand[-1]]


def load_footprint(kml):
    """读 ESA map-overlay.kml 的 gx:LatLonQuad 四角，返回 [(lon,lat), ...]。"""
    txt = open(kml, encoding="utf-8").read()
    m = re.search(r"<gx:LatLonQuad>\s*<coordinates>(.*?)</coordinates>", txt, re.S)
    if not m:
        raise SystemExit("[FATAL] map-overlay.kml 缺 gx:LatLonQuad：%s" % kml)
    pts = []
    for pair in m.group(1).split():
        lon, lat = pair.split(",")[:2]
        pts.append((float(lon), float(lat)))
    if len(pts) != 4:
        raise SystemExit("[FATAL] gx:LatLonQuad 非四角：%s" % kml)
    return pts


def _homography(dst, src):
    """求把 dst 四角映射到 src 四角的 8 自由度透视系数 [a,b,c,d,e,f,g,h]。"""
    rows, rhs = [], []
    for (x, y), (u, v) in zip(dst, src):
        rows.append([x, y, 1, 0, 0, 0, -u * x, -u * y]); rhs.append(u)
        rows.append([0, 0, 0, x, y, 1, -v * x, -v * y]); rhs.append(v)
    return np.linalg.solve(np.array(rows, float), np.array(rhs, float))


def rectify(ql, kml, nlon=720):
    """按 ESA 四角把 quick-look 重采样到 WGS84 等经纬度矩形，返回 (rgb, extent)。"""
    img = mpimg.imread(ql)
    h_px, w_px = img.shape[:2]
    pts = load_footprint(kml)                      # [(lon,lat) x4]，对应像素四角
    src = np.array([[0, 0], [w_px - 1, 0], [w_px - 1, h_px - 1], [0, h_px - 1]], float)
    dst = np.array(pts, float)
    coef = _homography(dst, src)                   # (lon,lat) -> (u,v)

    lons, lats = dst[:, 0], dst[:, 1]
    lon0, lon1 = float(lons.min()), float(lons.max())
    lat0, lat1 = float(lats.min()), float(lats.max())
    lat_mid = math.radians((lat0 + lat1) / 2)
    geo_ratio = ((lon1 - lon0) * math.cos(lat_mid)) / (lat1 - lat0)
    nlat = max(64, int(round(nlon / geo_ratio)))

    LON, LAT = np.meshgrid(np.linspace(lon0, lon1, nlon),
                           np.linspace(lat1, lat0, nlat))   # 上北下南
    den = coef[6] * LON + coef[7] * LAT + 1.0
    U = (coef[0] * LON + coef[1] * LAT + coef[2]) / den
    V = (coef[3] * LON + coef[4] * LAT + coef[5]) / den

    # 双线性采样；footprint 外填白
    u0 = np.floor(U).astype(int); v0 = np.floor(V).astype(int)
    du, dv = U - u0, V - v0
    inside = (u0 >= 0) & (u0 < w_px - 1) & (v0 >= 0) & (v0 < h_px - 1)
    u0c = np.clip(u0, 0, w_px - 2); v0c = np.clip(v0, 0, h_px - 2)
    out = np.ones((nlat, nlon, 3), float)
    for c in range(3):
        val = ((1 - du) * (1 - dv) * img[v0c, u0c, c]
               + du * (1 - dv) * img[v0c, u0c + 1, c]
               + (1 - du) * dv * img[v0c + 1, u0c, c]
               + du * dv * img[v0c + 1, u0c + 1, c])
        out[:, :, c] = np.where(inside, val, 1.0)
    return out, (lon0, lon1, lat0, lat1)


def tick_vals(lo, hi, step=1.0):
    """统一 1° 规则刻度（跨度 1.9–2.9° → 2–4 个整数刻度，三幅风格一致）。"""
    vals = [v * step for v in range(int(math.ceil(lo / step)), int(math.floor(hi / step)) + 1)]
    return vals, "%.0f"


def draw_designs(ax):
    """1.8 紧凑横排示意：两套设计左右并排，保持 8.3/7 pt 字号不缩小、框内不叠字。"""
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    ax.text(24, 94, "Design 1: counterfactual pairs", ha="center", fontsize=8.3, weight="bold")
    ax.add_patch(Rectangle((2, 30), 27, 46, fill=False, lw=0.9))
    ax.text(15.5, 53, r"$|\Delta\sigma^{0}|\leq1$ dB,  $|\Delta w|\geq3$ m s$^{-1}$"
            "\nsame label, different sea state", ha="center", va="center", fontsize=7)
    ax.add_patch(FancyArrowPatch((29, 53), (33, 53), arrowstyle="-|>", mutation_scale=8, lw=0.9))
    ax.text(34, 53, "bound: $n_{\\rm eff}$ = 114.6\n< 929 pairs", fontsize=7, va="center")

    ax.text(75, 94, "Design 2: wind-binned error surface", ha="center", fontsize=8.3, weight="bold")
    ax.add_patch(Rectangle((53, 30), 27, 46, fill=False, lw=0.9))
    ax.text(66.5, 53, "F1 per wind band, all patches\n(best threshold per band)",
            ha="center", va="center", fontsize=7)
    ax.add_patch(FancyArrowPatch((80, 53), (84, 53), arrowstyle="-|>", mutation_scale=8, lw=0.9))
    ax.text(85, 53, "bound: 14 of 1,365\noil blocks $\\geq$ 8 m s$^{-1}$", fontsize=7, va="center")


def main():
    ap = argparse.ArgumentParser(description="生成影像对比图 1.8 版（v2 方案A / v3 方案B，带经纬刻度轴）")
    ap.add_argument("--mode", choices=["a", "b"], default="a",
                    help="a = 影像三联 + 设计示意（v2 Fig.1）；b = 仅影像三联（v3 Fig.5）")
    ap.add_argument("--out", required=True, help="输出 PNG 路径（同名 PDF 一并生成）")
    args = ap.parse_args()

    winds = load_wind()
    items = list_safes()
    trio = pick_three(items, winds)
    print("[INFO] 有快视图的 SAFE：%d 帧；有风速：%d 帧" % (len(items), len(winds)))

    g = GEOM[args.mode]
    ax_w, ax_h, ax_x0 = g["ax_w"], g["ax_h"], g["x0"]
    if args.mode == "a":
        # v2 Fig.1：图注以 (a) 影像三联 / (b) 两套设计组织，故上排整体标 (a)、下排标 (b)，
        # 不再逐幅标 (a)(b)(c)，既消除与图注的语义冲突，也避免底部标签与 x 轴刻度碰撞
        H, ax_bottom = 2.94, 1.46
    else:
        H, ax_bottom = 1.96, 0.48

    fig = plt.figure(figsize=(PRINT_W2, H), dpi=DPI)
    tags = ["(a)", "(b)", "(c)"]
    for i, (w, key, ql, kml) in enumerate(trio):
        rect, (lon0, lon1, lat0, lat1) = rectify(ql, kml)
        print("       选中 %s  wind=%.2f m/s  lon=%.2f–%.2f°E  lat=%.2f–%.2f°N"
              % (key, w, lon0, lon1, lat0, lat1))
        x0 = ax_x0[i] / PRINT_W2
        ax = fig.add_axes([x0, ax_bottom / H, ax_w / PRINT_W2, ax_h / H])
        ax.imshow(rect, extent=[lon0, lon1, lat0, lat1], aspect="auto", origin="upper")
        for s in ax.spines.values():
            s.set_linewidth(0.6)
        xt, xf = tick_vals(lon0, lon1)
        yt, yf = tick_vals(lat0, lat1)
        ax.set_xticks(xt); ax.set_xticklabels([xf % t for t in xt], fontsize=7.5)
        ax.set_yticks(yt); ax.set_yticklabels([yf % t for t in yt], fontsize=7.5)
        ax.tick_params(axis="both", length=2.5, width=0.6, pad=2)
        ax.set_xlabel(r"Longitude (°E)", fontsize=8, labelpad=3)
        ax.set_ylabel(r"Latitude (°N)", fontsize=8, labelpad=3)

        cx = ax_x0[i] + ax_w / 2
        t0 = key.split("_")[0]
        fig.text(cx / PRINT_W2, (ax_bottom + ax_h + 0.04) / H,
                 "%s UTC\n$w$ = %.2f m s$^{-1}$" % (t0[:13].replace("T", " "), w),
                 ha="center", va="bottom", fontsize=8.0, linespacing=1.10)
        if args.mode == "b":
            fig.text(cx / PRINT_W2, 0.12 / H, tags[i], ha="center", va="top",
                     fontsize=8, fontname="Times New Roman")

    if args.mode == "a":
        fig.text(0.5, (ax_bottom + ax_h + 0.36) / H, "(a)", ha="center", va="bottom",
                 fontsize=8, fontname="Times New Roman")
        ax_d = fig.add_axes([ax_x0[0] / PRINT_W2, 0.30 / H,
                             (PRINT_W2 - ax_x0[0] - 0.08) / PRINT_W2, 0.78 / H])
        draw_designs(ax_d)
        fig.text(0.5, 0.12 / H, "(b)", ha="center", va="top",
                 fontsize=8, fontname="Times New Roman")

    out = args.out
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    base, _ = os.path.splitext(out)
    # 不设 bbox_inches="tight"：保证 PNG 有效宽度恰为 7.16 in，
    # 与 docx 的 width=Inches(7.16) 严格 1:1，8 pt 不漂移。
    fig.savefig(base + ".png")
    fig.savefig(base + ".pdf")
    plt.close(fig)
    print("[OK] %s.png / .pdf (%.2f in x %.2f in @ %d dpi)" % (base, PRINT_W2, H, DPI))


if __name__ == "__main__":
    main()

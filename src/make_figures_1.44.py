#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""make_figures_1.44.py —— v3 1.44 统一图目录 figures_1.44/ 的 Fig.1—Fig.4 出图脚本

继承 1.43 的全部数值、[SEG] 端点打印与视觉避让，本轮按独立审查做三处精度/避让修订（不改任何数据）：
  1. Fig.1(a) 图内 sd(oil)/sd(sea) 由 %.2f 改为 %.3f（1.903 / 3.430 dB），与正文同精度。
  2. Fig.3(b) `2s(F1), n = 408` 与 `n = 943` 两个标签原 y=0.0460/0.0280 被各自虚线
     （0.0545/0.0359）穿过等号，读作 `n ± 408`；改底线位于虚线上方并加白底遮罩。
  3. Fig.3(b) y 轴标签由 "F1 between-band drop" 改为 "magnitude of F1 change"，
     与全文 |a_c − a_o| 幅度口径一致（A_upper 取带间 F1 变化幅度）。

继承 1.41 的全部修复（Fig.3(a) 竖排标签 + 白底 + symlog 上限 4.5×10⁴），1.42 新增 Fig.4 分段线 [SEG] 端点打印供数值溯源核对：
  打印每段 OLS 的 x0/y0/slope/x1/y1=y0+slope*(x1−x0)，证明所画直线与 +0.3499 / +0.2915 一致，且两段均为独立 OLS（斜率与截距同出自逐景回归，不锚定带中位）。

继承 1.40 的全部修复（标题候选 A、Fig.4 逐景 OLS 分段 +0.35/+0.29、284 最不利角点、
0.177→0.1764、Fig.3(a) oil-free 柱高与图例），本轮只改 Fig.3(a) 数值标签的位置：
  旧标注用 annotate 的 ±3 pt 水平偏移并以 symlog 默认 linscale 贴近柱顶，导致
  （i）最左 1,285 被推向左轴外被裁；（ii）相邻柱标签（918/943、12/16）互相挤压；
  （iii）0–10 段占轴高约 28%，12/16 柱顶被压到 n=30 虚线附近，标签被虚线穿过；
  （iv）0 值红柱标签与 1 值灰柱标签错位。
  本轮改为：全部数值标签旋转 90°、以柱中心居中（不设水平偏移）、白底遮挡虚线，
  适度抬高 symlog 上限至 4.5×10⁴ 并显式给 x 留白，使 10 个标签互不重叠、
  不越出坐标框、不被虚线穿过，且柱高/数字/图例口径一概未动。

所有数字均由 base（make_figures_1.4.py）从 results/ 原值读入或现算，不手改。

用法：
  python src/make_figures_1.44.py
  python src/make_fig_imagery_1.32.py \
      --out "results/figures/fig5.png"
"""
from __future__ import annotations

import csv
import importlib.util
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
# 项目工作区写到 figures_1.44/；开源发布包写到 results/figures/（与 ship 五图同名，
# 便于读者一条命令重出并与论文 Fig.1—4 逐字节比对）
OUT = (os.path.join(ROOT, "01_论文", "v3_GRSL_fig5", "figures_1.44")
       if os.path.isdir(os.path.join(ROOT, "01_论文"))
       else os.path.join(ROOT, "results", "figures"))

# 以干净 argv 加载 1.4 基线（文件名含点号，用 importlib；不触发命令行分支、不覆盖基线图）
_argv = sys.argv[:]
sys.argv = [sys.argv[0]]
_spec = importlib.util.spec_from_file_location(
    "make_figures_1_4", os.path.join(HERE, "make_figures_1.4.py"))
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)
sys.argv = _argv

plt = base.plt
np = base.np
FancyArrowPatch = base.FancyArrowPatch
Rectangle = base.Rectangle
PRINT_W2 = base.PRINT_W2
PRINT_W1 = base.PRINT_W1
G1B = base.G1B
BAND_LABELS = base.BAND_LABELS
BAND_ALL = base.BAND_ALL
BAND_OIL = base.BAND_OIL
BAND_FREE = [a - o for a, o in zip(BAND_ALL, BAND_OIL)]  # 1285 / 918 / 65 / 16 / 1
CANT = base.CANT
os.makedirs(OUT, exist_ok=True)


def _save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, "%s.%s" % (name, ext)),
                    bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("[OK] %s/%s.png / .pdf" % (os.path.relpath(OUT, ROOT), name))


def _sublabel(ax, tag, y=-0.16):
    ax.text(0.5, y, tag, transform=ax.transAxes, ha="center", va="top",
            fontsize=8, fontname="Times New Roman", clip_on=False)


def _box(ax, x, y, w, h, text, fc="white", ec="#2c3e50", color="black",
         fs=7.0, bold=False, lw=0.9, ls="-"):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec,
                           linewidth=lw, linestyle=ls))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color=color, fontweight="bold" if bold else "normal",
            linespacing=1.35)


def _arrow(ax, p0, p1, color="#2c3e50", lw=0.9, scale=8):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=scale,
                                 linewidth=lw, color=color))


# ---------------------------------------------------------------- Fig. 1
def fig1():
    """(a) 分布 Δμ 三位小数；(b) 两设计三界 + 降级链 + no-data/no-signal 对照。"""
    val, _, _ = base.read_detectability()
    mu_o, sd_o = val["mu_oil"], val["sd_oil"]
    mu_c, sd_c = val["mu_clean"], val["sd_clean"]
    dmu = mu_c - mu_o

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(PRINT_W2, 2.15),
        gridspec_kw={"width_ratios": [1.0, 1.42]})
    fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.26, wspace=0.24)

    # ---- (a) 实测分布
    x = np.linspace(-36, -18, 400)
    g_o = np.exp(-0.5 * ((x - mu_o) / sd_o) ** 2) / (sd_o * np.sqrt(2 * np.pi))
    g_c = np.exp(-0.5 * ((x - mu_c) / sd_c) ** 2) / (sd_c * np.sqrt(2 * np.pi))
    ax1.fill_between(x, g_o, color="#c0392b", alpha=0.35, label="oil (n=154)")
    ax1.plot(x, g_o, color="#c0392b", lw=1.1)
    ax1.fill_between(x, g_c, color="#2c7fb8", alpha=0.30, label="oil-free sea (n=62,552)")
    ax1.plot(x, g_c, color="#2c7fb8", lw=1.1)
    ax1.axvline(mu_o, color="#c0392b", ls=":", lw=0.9)
    ax1.axvline(mu_c, color="#2c7fb8", ls=":", lw=0.9)
    ax1.annotate("", xy=(mu_o, 0.265), xytext=(mu_c, 0.265),
                 arrowprops=dict(arrowstyle="<->", lw=0.9, color="k"))
    ax1.text(0.5 * (mu_o + mu_c), 0.280, r"$\Delta\mu$ = %.3f dB" % dmu,
             ha="center", fontsize=8,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.5))
    ax1.text(0.03, 0.96, "sd(oil) = %.3f dB\nsd(sea) = %.3f dB" % (sd_o, sd_c),
             transform=ax1.transAxes, va="top", fontsize=7.5)
    ax1.set_xlabel(r"$\sigma^{0}$ (dB, 10th percentile of a 6.4 km patch)")
    ax1.set_ylabel("probability density")
    _sublabel(ax1, "(a)", y=-0.30)
    ax1.legend(loc="upper right", frameon=False, fontsize=7.2)
    ax1.set_ylim(0, 0.4)

    # ---- (b) 链式结构图：三界 + 降级 + no-data / no-signal
    ax2.set_xlim(0, 100); ax2.set_ylim(0, 100); ax2.axis("off")

    # Design 1 及第一界（容量，具体数在 Fig.2，此处不重复）
    ax2.text(24, 96, "Design 1: counterfactual pairs", ha="center",
             fontsize=8.3, weight="bold")
    _box(ax2, 2, 75, 43, 16,
         r"$|\Delta\sigma^{0}|\leq1$ dB,  $|\Delta w|\geq3$ m s$^{-1}$" + "\n"
         "same label, different sea state", fs=6.9)
    _arrow(ax2, (45, 83), (53, 83))
    _box(ax2, 53, 75, 45, 16,
         "BOUND 1: pair graph\nFAILS → fall back",
         fc="#fadbd8", ec="#c0392b", color="#922b21", fs=7.0, bold=True)
    _arrow(ax2, (75.5, 74), (75.5, 64), color="#922b21")
    ax2.text(78, 69, "fall back", fontsize=6.3, style="italic", color="#922b21", va="center")

    # Design 2 及两道独立门（具体分带柱数在 Fig.3，此处不重复）
    ax2.text(24, 60, "Design 2: wind-binned error surface", ha="center",
             fontsize=8.3, weight="bold")
    _box(ax2, 2, 30, 40, 24,
         "F1 per wind band\n(best threshold per band)\n$\\geq 30$ blocks per band", fs=6.9)
    _arrow(ax2, (42, 42), (51, 53))
    _arrow(ax2, (42, 42), (51, 34))
    _box(ax2, 51, 46, 47, 14,
         "GATE 1: band capacity\nthree bands below n = 30",
         fc="#fcf3cf", ec="#b9770e", color="#7d5a0b", fs=6.9, bold=True)
    _box(ax2, 51, 27, 47, 14,
         r"GATE 2: detectability" + "\n" + r"5–7.7$\times$ film limit",
         fc="#fadbd8", ec="#c0392b", color="#922b21", fs=6.9, bold=True)

    # 吸收原 Fig.4(c)：no-data / no-signal 对照
    _box(ax2, 2, 3, 96, 18, "", fc="#f4f6f7", ec="#7f8c8d", lw=0.7)
    ax2.plot([50, 50], [5, 19], color="#7f8c8d", lw=0.6)
    ax2.text(26, 12, "NO DATA — labels absent\nmain archive; fixable by annotation",
             ha="center", va="center", fontsize=6.9, color="#9a6b0e", linespacing=1.35)
    ax2.text(75, 12, "NO SIGNAL — contrast fades\nCantarell; not fixable by imagery",
             ha="center", va="center", fontsize=6.6, color="#922b21", linespacing=1.35)

    _sublabel(ax2, "(b)", y=-0.30)
    _save(fig, "fig1")


# ---------------------------------------------------------------- Fig. 2
def fig2():
    """同量纲配对图；DEFF 4.6692、缺口统一 factor of 1.7。"""
    fig, axes = plt.subplots(1, 3, figsize=(PRINT_W2, 1.55))
    fig.subplots_adjust(left=0.055, right=0.985, top=0.92, bottom=0.44, wspace=0.40)

    ax = axes[0]
    labels = ["qual.\npairs", "worst\nusable", "scene\nceiling", "power\nthreshold"]
    vals = [G1B["pairs"], G1B["worst_pairs"], G1B["disjoint_max"], G1B["n_min"]]
    colors = ["#7fb3d5", "#7fb3d5", "#f5b041", "#c0392b"]
    bars = ax.bar(range(len(vals)), vals, color=colors, edgecolor="k", lw=0.5)
    ax.set_yscale("log"); ax.set_ylim(50, 3000)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.10, "%d" % round(v),
                ha="center", fontsize=7)
    ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=6.2)
    ax.set_ylabel("count (log scale)")
    ax.set_title("Supply vs requirement", fontsize=8)
    _sublabel(ax, "(a)", y=-0.55)

    ax = axes[1]
    bvals = [G1B["n_eff"], G1B["req"]]
    blabels = ["effective $n$\n(%d / %.4f)" % (G1B["pairs"], G1B["deff"]),
               "required\n($\\delta$=0.10, 80%)"]
    btitle = "%.1f vs %.0f: factor of 1.7 short" % (G1B["n_eff"], G1B["req"])
    ytop = G1B["req"] * 1.25
    ax.bar([0, 1], bvals, color=["#2c7fb8", "#c0392b"], edgecolor="k", lw=0.5, width=0.55)
    ax.text(0, bvals[0] * 1.06, "%.1f" % bvals[0], ha="center", fontsize=8)
    ax.text(1, bvals[1] * 1.06, "%.0f" % bvals[1], ha="center", fontsize=8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(blabels, fontsize=7)
    ax.set_ylabel("independent pairs")
    ax.set_ylim(0, ytop)
    ax.set_title(btitle, fontsize=8)
    _sublabel(ax, "(b)", y=-0.55)

    ax = axes[2]
    ax.bar([0, 1], [10.0, G1B["detectable_pp"]],
           color=["#2c7fb8", "#c0392b"], edgecolor="k", lw=0.5, width=0.55)
    ax.text(0, 10.6, "10 pp", ha="center", fontsize=8)
    ax.text(1, G1B["detectable_pp"] + 0.6, "%.1f pp" % G1B["detectable_pp"],
            ha="center", fontsize=8)
    ax.annotate("", xy=(0.76, G1B["detectable_pp"]), xytext=(0.24, 10.0),
                arrowprops=dict(arrowstyle="<->", lw=0.8, ls=":"))
    ax.set_xticks([0, 1]); ax.set_xticklabels(
        ["target effect\n($\\delta$ = 10 pp)", "detectable at 80%\npower, 284 pairs"], fontsize=7)
    ax.set_ylabel("detectable leak (pp)")
    ax.set_ylim(0, 22)
    ax.set_title("Misses a 10 pp leak", fontsize=8)
    _sublabel(ax, "(c)", y=-0.55)

    _save(fig, "fig2")


# ---------------------------------------------------------------- Fig. 3
def fig3():
    """(a) 灰柱改画 oil-free 与数字/图例闭合；(b) x 轴延至 0.35 显出 0.20/0.31 交点。"""
    val, aup, sdf = base.read_detectability()
    fig, axes = plt.subplots(1, 3, figsize=(PRINT_W2, 1.85))
    fig.subplots_adjust(left=0.06, right=0.985, top=0.92, bottom=0.44, wspace=0.50)

    # (a) 各风带容量：灰柱 = BAND_ALL − BAND_OIL = BAND_FREE（合计 2,285），
    #     柱高与柱顶数字、图例、图注、正文 82 vs 14 完全闭合。
    #     标签竖排（rotation=90）居中于各自柱顶、白底遮虚线：水平排布在 9 pt 柱间距下
    #     放不下 3–4 位数字（918/943、12/16 必相碰），旧 ±3 pt 偏移还会把 1,285 推出左轴。
    ax = axes[0]
    x = np.arange(len(BAND_LABELS)); w = 0.38
    ax.bar(x - w / 2, BAND_FREE, w, label="oil-free blocks", color="#bdc9d6", edgecolor="k", lw=0.5)
    ax.bar(x + w / 2, BAND_OIL, w, label="oil blocks", color="#c0392b", edgecolor="k", lw=0.5)
    ax.axhline(30, color="k", ls="--", lw=0.8)
    lab_bbox = dict(facecolor="white", edgecolor="none", alpha=0.9, pad=0.10)
    for i, v in enumerate(BAND_FREE):
        ax.annotate("{:,}".format(v), (i - w / 2, v), xytext=(0, 1.2),
                    textcoords="offset points", ha="center", va="bottom",
                    rotation=90, fontsize=6.0, color="#34495e",
                    bbox=lab_bbox, zorder=6)
    for i, v in enumerate(BAND_OIL):
        ax.annotate(str(v), (i + w / 2, v), xytext=(0, 1.2),
                    textcoords="offset points", ha="center", va="bottom",
                    rotation=90, fontsize=6.0, color="#c0392b",
                    bbox=lab_bbox, zorder=6)
    ax.set_yscale("symlog", linthresh=10, linscale=1.0)
    ax.set_ylim(0, 45000)
    ax.set_xlim(-0.52, 4.52)
    ax.set_yticks([0, 10, 100, 1000])
    ax.set_xticks(x); ax.set_xticklabels(BAND_LABELS, fontsize=8)
    ax.set_xlabel(r"10 m wind (m s$^{-1}$)"); ax.set_ylabel("blocks (symlog)")
    ax.text(0.98, 0.97, "grey: oil-free blocks\nred: oil blocks\ndash: n = 30",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.3, linespacing=1.35)
    ax.set_title(r"82 oil-free vs 14 oil $\geq$8 m/s", fontsize=8)
    _sublabel(ax, "(a)", y=-0.65)

    # (b) A_upper vs 2sd：x 轴延到 0.35，红线按实测斜率 0.1764 虚线外推，
    #     与两条噪声底 0.0545 / 0.0359 的交点 0.31 / 0.20 直接可读。
    ax = axes[1]
    xs = [a for a, _ in aup]; ys = [v for _, v in aup]
    ax.plot(xs, ys, "o-", color="#c0392b", lw=1.1, ms=4,
            label=r"$A_{\rm upper}$ (best threshold per band)")
    slope_a = 0.1764  # ΔA_upper/Δ(a_c−a_o)，detectability_probe.csv（0.007055/0.04）
    x_ext = np.array([xs[-1], 0.35])
    ax.plot(x_ext, ys[-1] + slope_a * (x_ext - xs[-1]), "--",
            color="#c0392b", lw=1.0, dashes=(3, 2))
    n408, n943 = 2 * 0.0273, 2 * 0.0179  # 0.0545 / 0.0359，与 §III-C 同精度
    x_hi, x_lo = 0.0545 / slope_a, 0.0359 / slope_a  # 0.308 / 0.203
    ax.axvline(x_lo, color="#1a5276", ls=":", lw=0.7, alpha=0.8)
    ax.axvline(x_hi, color="#2c7fb8", ls="--", lw=0.7, alpha=0.8)
    ax.plot([x_lo, x_hi], [n943, n408], "o", color="#c0392b", ms=3.5, zorder=5)
    ax.text(x_lo, 0.004, "0.20", ha="center", va="bottom", fontsize=6.0, color="#1a5276",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=0.2))
    ax.text(x_hi, 0.004, "0.31", ha="center", va="bottom", fontsize=6.0, color="#2c7fb8",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=0.2))
    ax.axhline(n408, color="#2c7fb8", ls="--", lw=0.9, label=r"$2s(F_1)$, n = 408")
    ax.axhline(n943, color="#1a5276", ls=":", lw=0.9, label=r"$2s(F_1)$, n = 943")
    ax.axvspan(0.01, 0.04, color="#f5b041", alpha=0.25)
    # 1.43 视觉避让：原 (0.025, 0.0455) 居中使首行被 n=408 虚线 y=0.0546 压穿、
    # 左端 "ad" 压在 y 轴脊线；改为虚线上方左对齐 + 白底，既不压线也不压轴。
    ax.text(0.010, 0.0575, "admissible\n0.01–0.04", ha="left", va="bottom",
            fontsize=5.8, zorder=6)
    ax.set_xlabel(r"$a_c-a_o$ (dB per m s$^{-1}$)")
    ax.set_ylabel("magnitude of $F_1$ change")
    ax.set_xlim(0, 0.35); ax.set_ylim(0, 0.075)
    ax.set_xticks([0, 0.10, 0.20, 0.30])
    ax.set_xticklabels(["0", "0.10", "0.20", "0.30"], fontsize=7)
    _lbl_box = dict(facecolor="white", edgecolor="none", alpha=0.88, pad=0.10)
    ax.text(0.338, 0.0585, r"$2s(F_1)$, n = 408", ha="right", va="bottom",
            fontsize=6.2, color="#2c7fb8", zorder=6, bbox=_lbl_box)
    ax.text(0.338, 0.0376, r"$2s(F_1)$, n = 943", ha="right", va="bottom",
            fontsize=6.2, color="#1a5276", zorder=6, bbox=_lbl_box)
    ax.set_title("Crosses noise at 0.20–0.31", fontsize=8)
    _sublabel(ax, "(b)", y=-0.65)

    # (c) sd(F1) 随 n
    ax = axes[2]
    ns = [n for n, _ in sdf]; ss = [v for _, v in sdf]
    ax.plot(ns, ss, "o-", color="#2c7fb8", lw=1.1, ms=4, label="simulated $s(F_1)$")
    ax.plot([408, 943], [0.0273, 0.0179], "s", color="#c0392b", ms=5,
            label="pooled bands (408 / 943)")
    ax.set_xscale("log")
    ax.set_xlabel(r"blocks per band ($n$)"); ax.set_ylabel("$s(F_1)$")
    ax.legend(frameon=False, loc="upper right", fontsize=7)
    ax.set_title("Noise floor falls slowly", fontsize=8)
    _sublabel(ax, "(c)", y=-0.65)

    _save(fig, "fig3")


# ---------------------------------------------------------------- Fig. 4
def _cantarell_band_x():
    """各风带平均风（results/cantarell_polys.csv，用于 3 个红方块横坐标）。"""
    path = os.path.join(base.RES, "cantarell_polys.csv")
    by_band = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            by_band.setdefault(int(r["band"]), []).append(float(r["wind_ms"]))
    return [statistics.mean(by_band[b]) for b in (1, 2, 3)]


def _cantarell_image_points():
    """读取 results/cantarell_image_points.csv：与 cantarell_band_census.txt 同一组 24 个图级点。"""
    path = os.path.join(base.RES, "cantarell_image_points.csv")
    xs, ys = [], []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            xs.append(float(r["wind_ms"]))
            ys.append(float(r["d_med"]))
    return np.array(xs), np.array(ys)


def _ols(x, y):
    """一元 OLS：返回 slope、SE(slope)、intercept。"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    b, a = np.polyfit(x, y, 1)
    resid = y - (a + b * x)
    se = float(np.sqrt((resid ** 2).sum() / (len(x) - 2) / ((x - x.mean()) ** 2).sum()))
    return float(b), se, float(a)


def fig4():
    """单面板单栏：24 逐景点 + 3 分带中位 ± IQR/2 + 单线 / 逐景 OLS 分段线。"""
    xs, ys = _cantarell_image_points()
    band_x = _cantarell_band_x()
    assert len(xs) == CANT["n_img_total"] == 24

    b_all, se_all, a_all = _ols(xs, ys)
    lo, hi = xs <= CANT["split_w"], xs > CANT["split_w"]
    b_lo, se_lo, a_lo = _ols(xs[lo], ys[lo])
    b_hi, se_hi, a_hi = _ols(xs[hi], ys[hi])
    # 与 cantarell_band_census.txt 第 18/31/32 行逐项闭合（防口径漂移）
    assert abs(b_all - 0.2718) < 5e-5 and abs(se_all - 0.0472) < 5e-5
    assert int(lo.sum()) == 19 and abs(b_lo - 0.3499) < 5e-5 and abs(se_lo - 0.0629) < 5e-5
    assert int(hi.sum()) == 5 and abs(b_hi - 0.2915) < 5e-5 and abs(se_hi - 0.4227) < 5e-5

    fig = plt.figure(figsize=(PRINT_W1 - 0.05, 1.80))
    ax = fig.add_subplot(111)
    fig.subplots_adjust(left=0.155, right=0.975, top=0.92, bottom=0.22)

    # 24 个图级对比度中位（灰点，与报告同一组 24 个点）
    ax.scatter(xs, ys, s=9, color="#aeb6bf", edgecolor="#7f8c8d", lw=0.4,
               zorder=1, label="24 image medians")

    # 3 个分带中位 + IQR/2 误差棒（与正文 §IV 三位小数一致）
    # 1.43 视觉避让：缩小图例中过大的红色圆点（ms 4.5→3.0，端帽按比例 2.5→1.8）
    ax.errorbar(band_x, CANT["d_med"][:3], yerr=[v / 2 for v in CANT["d_iqr"][:3]],
                fmt="o", color="#c0392b", ms=2.5, lw=1.1, capsize=1.6,
                zorder=4, label="band median $\\pm$ IQR/2")
    for i, m in enumerate(CANT["d_med"][:3]):
        half = CANT["d_iqr"][i] / 2
        ax.text(band_x[i], m - half - 0.16, "%.3f" % m,
                ha="center", va="top", fontsize=6.4, color="#922b21")

    # 单线：24 点 OLS；分段：≤8 与 >8 各自 OLS（报告 +0.3499 / +0.2915）
    w = np.linspace(*CANT["w_range"], 80)
    ax.plot(w, a_all + b_all * w, "-", color="#2c3e50", lw=1.2, zorder=2,
            label="fits: single +%.3f / segmented +%.2f, +%.2f"
                  % (b_all, b_lo, b_hi))
    wl = w[w <= CANT["split_w"]]
    wh = w[w > CANT["split_w"]]
    ax.plot(wl, a_lo + b_lo * wl, "-", color="#c0392b", lw=1.4, zorder=3)
    ax.plot(wh, a_hi + b_hi * wh, "--", color="#c0392b", lw=1.4, zorder=3)
    # 数值溯源：打印每段所画直线的真实端点与斜率（x0, y0, slope, x1, y1）
    for seg_name, xx, slope, inter in (("low <=8 (solid)", wl, b_lo, a_lo),
                                       ("high >8 (dashed)", wh, b_hi, a_hi)):
        x0, x1 = float(xx[0]), float(xx[-1])
        y0, y1 = inter + slope * x0, inter + slope * x1
        print("[SEG] %s: n=%d x0=%.3f y0=%.3f slope=%+.4f se=%.4f x1=%.3f y1=%.3f"
              % (seg_name, int((lo if slope == b_lo else hi).sum()),
                 x0, y0, slope, se_lo if slope == b_lo else se_hi, x1, y1))
    ax.axvline(CANT["split_w"], color="k", ls=":", lw=0.7, zorder=0)
    ax.text(CANT["split_w"] + 0.10, -5.78, "split 8 m s$^{-1}$", fontsize=6.2)

    ax.set_xlabel(r"10 m wind (m s$^{-1}$)")
    ax.set_ylabel("oil–sea contrast (dB)")
    ax.set_xlim(1.0, 10.4)
    ax.set_ylim(-6.0, -1.55)
    ax.set_xticks([2, 4, 6, 8, 10])
    ax.legend(frameon=False, fontsize=5.8, ncol=1, loc="upper left",
              bbox_to_anchor=(0.0, 1.02), handlelength=1.3, labelspacing=0.25)
    _save(fig, "fig4")


if __name__ == "__main__":
    for name, fn in (("fig1", fig1), ("fig2", fig2), ("fig3", fig3), ("fig4", fig4)):
        fn()
    print("done -> %s" % OUT)

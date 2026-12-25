#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""make_figures_1.4.py —— 生成 GRSL 初稿 Fig.1—Fig.4 的 1.4 版（1.0/1.1/1.2/1.3 基线保留不覆盖）

1.4 变更（图件内容与 1.3 完全一致；仅随稿件同步至 1.4 编号，供逐轮 diff）

1.3 变更（在 1.2 基础上修 s(F1) 口径错配；1.0/1.1/1.2 基线保留不覆盖）
------------------------------------------------------------
Fig.3(b)/(c) 中原 2s(F1)=0.0604/0.0369、s(F1)=0.0302/0.0184 系旧 n=336/902 口径；
按 detectability_probe.csv 的 sd_f1 四点现算外推到 canonical n=408/943：
s(F1)=0.0273/0.0179，2s(F1)=0.0545/0.0359，所需 a_c-a_o=0.20-0.31 与论文主结论自洽。

1.2 变更（在 1.1 基础上修两处图件细节；1.0/1.1 基线保留不覆盖）
------------------------------------------------------------
Fig.3(a) 右端越界的 "n = 30" 改入右上图例第三行 "dash: n = 30"，消除裁切且与所有柱标零碰撞；
Fig.4(c) 子图标签由 y=-0.06 改 y=-0.55，与 (a)/(b) 在同一水平基线对齐。

1.1 变更（对齐 GRSL 已出版论文 + 官方 Information for Authors）
------------------------------------------------------------
坐标轴单位不再单独换行，统一为「量名 (单位)」单行形式：
  Fig.3(a)/Fig.4(a)/Fig.4(b): "10 m wind\n(m s⁻¹)" → "10 m wind (m s⁻¹)"
  Fig.3(c): "blocks per band\n$n$"         → "blocks per band ($n$)"
  Fig.3(b) 原即单行 "$a_c-a_o$ (dB per m s⁻¹)"，保持不变。
依据：三篇已出版 GRSL 论文坐标轴均为 "Water Depth (m)" / "RMSE (m)" /
"RMS standardized mean offset" 这类量名与括号单位同行，无单位单独换行；
GRSL 官方要求 "self-explanatory labels, not just symbols"。

用法
----
    python src\make_figures_1.1.py          # 在项目根或 src/ 运行均可
输出
----
    01_论文/v1_GRSL/figures_1.4/fig1.png … fig4.png（600 dpi，线画合规）
    01_论文/v1_GRSL/figures_1.4/fig1.pdf … fig4.pdf（矢量，字体嵌入，投稿用）

数据来源（每个数字都可追，见各函数注释）
----------------------------------------
results/detectability_probe.csv      μ_oil/sd_oil/μ_clean/sd_clean、A_upper、sd(F1)  ← 直接读 CSV
results/g1b_effective_n.txt          535 对/465 景/56 分量/最大度 17/DEFF 4.6692/n_eff 114.6/门槛 929/284 对
results/block_wind_census.txt        各风带块数与油块数：1693/1861/77/18/1、油 408/943/12/2/0
results/cantarell_band_census.txt    Δ 中位与 IQR、图级斜率 +0.2718±0.0472（分段见 results/tables/cantarell_image_points.csv）

设计约束
--------
· 只用英文标签（避免中文字体缺失导致方框），投稿直接可用。
· 所有数字要么从 CSV 读，要么来自上述 .txt 的原值（注释里标了出处与行号语义），**不手改**。
· 若 `binned_f1` 判 DEGENERATE 的模型臂尚未跑完，本脚本不画 Fig.5（按骨架约定归入补充材料）。
· v2 布局修订：图幅放大、子标题缩短、手动 text 与图例错开；所有数值未改。
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Rectangle
    import numpy as np
except Exception as exc:  # pragma: no cover
    # 系统 python 无 matplotlib；透明转交 README「环境」一节指定的 dataflow 解释器，
    # 使 `python src\make_figures.py` 这条既有命令无需改写即可跑通。
    _DATAFLOW = os.environ.get("OILSPILL_DATAFLOW_PYTHON", "")
    if not _DATAFLOW:
        # 不含本机绝对路径：先查 conda 环境变量，再查用户目录下的 conda 安装
        _roots = [os.environ.get(k, "") for k in ("CONDA_ROOT", "CONDA_PREFIX")]
        _roots += [sys.prefix, os.path.dirname(sys.prefix)]  # conda base / 当前 env
        _roots += [os.path.join(os.path.expanduser("~"), n) for n in ("anaconda3", "miniconda3")]
        for _r in _roots:
            if not _r:
                continue
            _conda_root = (os.path.dirname(os.path.dirname(_r))
                           if os.path.basename(os.path.dirname(_r)) == "envs" else _r)
            for _cand in (os.path.join(_conda_root, "envs", "dataflow", "python.exe"),
                          os.path.join(_conda_root, "python.exe")):
                if os.path.isfile(_cand) and subprocess.call(
                        [_cand, "-c", "import matplotlib, numpy"],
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
ROOT = os.path.dirname(HERE)                      # 项目根 或 发布包根
RES = os.path.join(ROOT, "results")
# 发布包把表放在 results/tables/、图放在 results/figures/；项目内为 results/ 与 01_论文/.../figures_1.4/。
# 按实际目录自适应，保证同一脚本在两处都能直接重跑出图（禁止无声失败）。
if (not os.path.isfile(os.path.join(RES, "detectability_probe.csv"))
        and os.path.isfile(os.path.join(RES, "tables", "detectability_probe.csv"))):
    RES = os.path.join(RES, "tables")
if os.path.isdir(os.path.join(ROOT, "01_论文")):
    OUT = os.path.join(ROOT, "01_论文", "v1_GRSL", "figures_1.4")
else:
    OUT = os.path.join(ROOT, "results", "figures")

# 可选：仅重出指定图到指定目录（v3 1.11 同量纲措辞微调，不覆盖历史基线图）
# 用法：python src/make_figures_1.4.py --out-dir 01_论文/v3_GRSL_fig5/figures_1.11 --only fig2 --same-units
# 默认（无 --same-units）保持 1.4 基线图字节一致，保证发布包复现闸门零漂移。
if "--out-dir" in sys.argv:
    _i = sys.argv.index("--out-dir")
    if _i + 1 >= len(sys.argv):
        raise SystemExit("[FATAL] --out-dir 缺参数")
    OUT = os.path.abspath(sys.argv[_i + 1])
if "--only" in sys.argv:
    _i = sys.argv.index("--only")
    if _i + 1 >= len(sys.argv):
        raise SystemExit("[FATAL] --only 缺参数")
    _ONLY = set(sys.argv[_i + 1].split(","))
else:
    _ONLY = None
_SAME_UNITS = "--same-units" in sys.argv
os.makedirs(OUT, exist_ok=True)

# IEEE 官方推荐字体：Times New Roman（数学符号 STIX 衬线族匹配），PDF 嵌入 TrueType
# v3（2026-12-23）：按 IEEE 最终印刷尺寸 7.16 in 作图，图内文字与子图标签均为 8 pt、图注同为 8 pt；
# docx 中按 1:1（7.16 in，独立单栏带）插入，字号不再随缩放漂移。
plt.rcParams.update({
    "figure.dpi": 120,
    "savefig.dpi": 600,               # 线画 ≥600 dpi（IEEE 图形规范）
    "font.size": 8,                   # IEEE：figure text = 8 pt
    "axes.titlesize": 8,              # 图内标题与正文同级，不再单独放大
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,           # 双栏 3 面板下 8 pt 偏挤，7.5 仍清晰
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.7,
    "font.family": "Times New Roman",
    "mathtext.fontset": "stix",
    "pdf.fonttype": 42,
})
# 作图宽度 = 印刷宽度（跨栏 7.16 in / 单栏 3.5 in），插入 Word 时按 1:1，字号所见即所得
PRINT_W2 = 7.16      # 跨两栏
PRINT_W1 = 3.5       # 单栏


# --------------------------------------------------------------- 读入实测值
def read_detectability():
    """读 results/detectability_probe.csv（由 detectability_probe.py 生成）。"""
    path = os.path.join(RES, "detectability_probe.csv")
    if not os.path.exists(path):
        raise SystemExit("[FATAL] 缺 %s" % path)
    val, aup, sdf = {}, [], []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            item, param, v = row["item"], row["param"], float(row["value"])
            if item in ("mu_oil", "sd_oil", "mu_clean", "sd_clean", "f1_max_at_measured"):
                val[item] = v
            elif item == "A_upper":
                aup.append((float(param.split("=")[1]), v))
            elif item == "sd_f1":
                sdf.append((int(param.split("=")[1]), v))
    aup.sort()
    sdf.sort()
    return val, aup, sdf


# g1b_effective_n.txt（results/）原值——由 src/g1b_effective_n.py 生成，勿手改
G1B = dict(pairs=535, scenes=465, comps=56, maxdeg=17,
           deff=4.6692, n_eff=114.6, req=199, n_min=929.2,
           worst_pairs=284, best_pairs=473, deff_pass=1.427,
           detectable_pp=18.1, disjoint_max=232, disjoint_need=375)

# block_wind_census.txt（results/）原值（每箱块数 / 油块数）
BAND_LABELS = ["0–3", "3–8", "8–12", "12–16", "≥16"]
BAND_ALL = [1693, 1861, 77, 18, 1]
BAND_OIL = [408, 943, 12, 2, 0]

# cantarell_band_census.txt（results/）原值
CANT = dict(bands=["1.32–3", "3–8", "8–12", "≥12"],
            n_poly=[20, 343, 22, 0], n_img=[3, 19, 7, 0],
            d_med=[-4.405, -4.247, -2.713, np.nan],
            d_iqr=[1.781, 1.485, 0.478, np.nan],
            slope=0.2718, slope_se=0.0472, n_img_total=24,
            seg_lo=0.05, seg_hi=0.44, split_w=8.0,
            w_range=(2.52, 9.78))


def _save(fig, name):
    """统一存图：显式 subplots_adjust 已留够边距，tight 只裁真实空白。"""
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, "%s.%s" % (name, ext)),
                    bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("[OK] %s/%s.png / .pdf" % (os.path.relpath(OUT, ROOT), name))


def _sublabel(ax, tag, y=-0.16):
    """IEEE 模板：子图标签 (a)(b)(c) 居中置于子图**下方**、8 pt Times New Roman。

    图题由稿件 Figure Caption 承载，不嵌入图内；此处只放子图标签。
    """
    ax.text(0.5, y, tag, transform=ax.transAxes, ha="center", va="top",
            fontsize=8, fontname="Times New Roman", clip_on=False)


# ---------------------------------------------------------------- Fig. 1
def fig1():
    """立论：同一 σ⁰ 的两种含义 + 两套审计设计及其失效点。"""
    val, _, _ = read_detectability()
    mu_o, sd_o = val["mu_oil"], val["sd_oil"]
    mu_c, sd_c = val["mu_clean"], val["sd_clean"]
    dmu = mu_c - mu_o

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(PRINT_W2, 2.05),
        gridspec_kw={"width_ratios": [1.0, 1.15]})
    fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.28, wspace=0.30)

    # ---- (a) 分布：statistics 放左上，图例放右上，Δμ 居中偏上，互不重叠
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
    ax1.text(0.5 * (mu_o + mu_c), 0.280, r"$\Delta\mu$ = %.2f dB" % dmu,
             ha="center", fontsize=8,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.5))
    ax1.text(0.03, 0.96, "sd(oil) = %.2f dB\nsd(sea) = %.2f dB" % (sd_o, sd_c),
             transform=ax1.transAxes, va="top", fontsize=7.5)
    ax1.set_xlabel(r"$\sigma^{0}$ (dB, 10th percentile of a 6.4 km patch)")
    ax1.set_ylabel("probability density (Gaussian, measured $\\mu$ and $s$)")
    _sublabel(ax1, "(a)", y=-0.32)
    ax1.legend(loc="upper right", frameon=False, fontsize=7.2)
    ax1.set_ylim(0, 0.4)

    # ---- (b) 两套设计：标题在框外，说明在框内，bound 文字在框右侧，互不重叠
    ax2.set_xlim(0, 100); ax2.set_ylim(0, 100); ax2.axis("off")

    # Design 1
    ax2.text(24, 93, "Design 1: counterfactual pairs", ha="center",
             fontsize=8.3, weight="bold")
    ax2.add_patch(Rectangle((2, 62), 44, 26, fill=False, lw=0.9))
    ax2.text(24, 75, r"$|\Delta\sigma^{0}|\leq1$ dB,  $|\Delta w|\geq3$ m s$^{-1}$" + "\nsame label, different sea state",
             ha="center", va="center", fontsize=7)
    ax2.add_patch(FancyArrowPatch((46, 75), (58, 75), arrowstyle="-|>",
                                  mutation_scale=8, lw=0.9))
    ax2.text(60, 75, "bound: $n_{\\rm eff}$ = %.1f\n< %d pairs" % (G1B["n_eff"], int(round(G1B["n_min"]))),
             fontsize=7, va="center")

    # Design 2
    ax2.text(24, 48, "Design 2: wind-binned error surface", ha="center",
             fontsize=8.3, weight="bold")
    ax2.add_patch(Rectangle((2, 17), 44, 26, fill=False, lw=0.9))
    ax2.text(24, 30, "F1 per wind band, all patches\n(best threshold per band)",
             ha="center", va="center", fontsize=7)
    ax2.add_patch(FancyArrowPatch((46, 30), (58, 30), arrowstyle="-|>",
                                  mutation_scale=8, lw=0.9))
    ax2.text(60, 30, "bound: %d of %d oil blocks\n$\\geq 8$ m s$^{-1}$" % (
             BAND_OIL[2] + BAND_OIL[3] + BAND_OIL[4], sum(BAND_OIL)),
             fontsize=7, va="center")

    _sublabel(ax2, "(b)", y=-0.32)

    _save(fig, "fig1")


# ---------------------------------------------------------------- Fig. 2
def fig2():
    """协议边界：配对图的有效样本量远低于功效门槛。"""
    fig, axes = plt.subplots(1, 3, figsize=(PRINT_W2, 1.85))
    fig.subplots_adjust(left=0.055, right=0.985, top=0.92, bottom=0.44, wspace=0.40)

    # (a) 可核对的数：合格对、最坏可用、景不重复上限、功效门槛
    # 默认（1.4 基线）含旧 "scene needed" = 375 柱，确保发布包重跑字节一致；
    # --same-units（v3 投稿版）删去 375 柱：正文 1.9 起已改用 929/232 = 4.0，
    # 375 仅见旧中间推导（199 × 535/284），正文无完整推导，标为作废（数字溯源表_v1.md）。
    ax = axes[0]
    if _SAME_UNITS:
        labels = ["qual.\npairs", "worst\nusable", "scene\nceiling", "power\nthreshold"]
        vals = [G1B["pairs"], G1B["worst_pairs"], G1B["disjoint_max"], G1B["n_min"]]
        colors = ["#7fb3d5", "#7fb3d5", "#f5b041", "#c0392b"]
    else:
        labels = ["qual.\npairs", "worst\nusable", "scene\nceiling", "scene\nneeded", "power\nthreshold"]
        vals = [G1B["pairs"], G1B["worst_pairs"], G1B["disjoint_max"], G1B["disjoint_need"], G1B["n_min"]]
        colors = ["#7fb3d5", "#7fb3d5", "#f5b041", "#f5b041", "#c0392b"]
    bars = ax.bar(range(len(vals)), vals, color=colors, edgecolor="k", lw=0.5)
    ax.set_yscale("log"); ax.set_ylim(50, 3000)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.10, "%d" % round(v),
                ha="center", fontsize=7)
    ax.set_xticks(range(len(vals))); ax.set_xticklabels(labels, fontsize=6.2)
    ax.set_ylabel("count (log scale)")
    ax.set_title("Supply vs requirement", fontsize=8)
    _sublabel(ax, "(a)", y=-0.55)

    # (b) 默认保持 1.4 基线图（114.6 vs 929），确保发布包重跑字节一致；
    # v3 1.11 用 --same-units 输出同量纲版 114.6 vs 199（535/929 原始对见正文/表 III），
    # 避免把有效独立对与聚类下原始对画在同一 "independent pairs" 轴上。
    # 1.12 Fig.2 勘误：该标签是普通字符串、未经 % 格式化，故 80%% 会字面渲染为「80%%」，
    # 改为单个 80%。
    ax = axes[1]
    if _SAME_UNITS:
        bvals = [G1B["n_eff"], G1B["req"]]
        blabels = ["effective $n$\n(%d / %.2f)" % (G1B["pairs"], G1B["deff"]),
                   "required\n($\\delta$=0.10, 80%)"]
        btitle = "%.1f vs %.0f: %d%% of required" % (
            G1B["n_eff"], G1B["req"], round(100 * G1B["n_eff"] / G1B["req"]))
        ytop = G1B["req"] * 1.25
    else:
        bvals = [G1B["n_eff"], G1B["n_min"]]
        blabels = ["effective $n$\n($\\Sigma d^2/\\Sigma d$ = %.2f)" % G1B["deff"],
                   "required\n(199 x DEFF)"]
        btitle = "114.6 vs 929: 8.1x short"
        ytop = G1B["n_min"] * 1.25
    ax.bar([0, 1], bvals, color=["#2c7fb8", "#c0392b"], edgecolor="k", lw=0.5, width=0.55)
    ax.text(0, bvals[0] * 1.06, "%.1f" % bvals[0], ha="center", fontsize=8)
    ax.text(1, bvals[1] * 1.06, "%.0f" % bvals[1], ha="center", fontsize=8)
    ax.set_xticks([0, 1]); ax.set_xticklabels(blabels, fontsize=7)
    ax.set_ylabel("independent pairs")
    ax.set_ylim(0, ytop)
    ax.set_title(btitle, fontsize=8)
    _sublabel(ax, "(b)", y=-0.55)

    # (c) 目标灵敏度 vs 可检出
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
    """数据边界与可检出边界。"""
    val, aup, sdf = read_detectability()
    fig, axes = plt.subplots(1, 3, figsize=(PRINT_W2, 1.85))
    fig.subplots_adjust(left=0.06, right=0.985, top=0.92, bottom=0.44, wspace=0.50)

    # (a) 各风带容量
    ax = axes[0]
    x = np.arange(len(BAND_LABELS)); w = 0.38
    ax.bar(x - w / 2, BAND_ALL, w, label="all blocks", color="#bdc9d6", edgecolor="k", lw=0.5)
    ax.bar(x + w / 2, BAND_OIL, w, label="oil blocks", color="#c0392b", edgecolor="k", lw=0.5)
    ax.axhline(30, color="k", ls="--", lw=0.8)
    for i, v in enumerate(BAND_OIL):
        ax.text(i + w / 2, v + 40, str(v), ha="center", fontsize=7)
    ax.set_yscale("symlog", linthresh=10)
    ax.set_xticks(x); ax.set_xticklabels(BAND_LABELS, fontsize=8)
    ax.set_xlabel(r"10 m wind (m s$^{-1}$)"); ax.set_ylabel("blocks (symlog)")
    # 图例改为图内文字标注：左上被 0—3 与 3—8 两根高柱占满，legend 必压柱
    # 1.2：虚线 n = 30 由越界右端并入图例第三行，避免右侧裁切与柱标压字
    ax.text(0.98, 0.97, "grey: all blocks\nred: oil blocks\ndash: n = 30",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.8, linespacing=1.35)
    ax.set_title(r"Only 14 oil blocks $\geq$8 m/s", fontsize=8)
    _sublabel(ax, "(a)", y=-0.65)

    # (b) A_upper vs 2sd：图例移到右上，admissible 文字移到虚线之间
    ax = axes[1]
    xs = [a for a, _ in aup]; ys = [v for _, v in aup]
    ax.plot(xs, ys, "o-", color="#c0392b", lw=1.1, ms=4,
            label=r"$A_{\rm upper}$ (best threshold per band)")
    ax.axhline(2 * 0.0273, color="#2c7fb8", ls="--", lw=0.9, label=r"$2s(F_1)$, n = 408")
    ax.axhline(2 * 0.0179, color="#1a5276", ls=":", lw=0.9, label=r"$2s(F_1)$, n = 943")
    ax.axvspan(0.01, 0.04, color="#f5b041", alpha=0.25)
    ax.text(0.025, 0.049, "admissible\n0.01–0.04", ha="center", fontsize=6.8)
    ax.set_xlabel(r"$a_c-a_o$ (dB per m s$^{-1}$)")
    ax.set_ylabel("$F_1$ between-band drop")
    ax.set_xlim(0, 0.13); ax.set_ylim(0, 0.075)
    ax.set_xticks([0, 0.04, 0.08, 0.12])   # 避免自动刻度 0.15 越界侵入 (c) 子图
    ax.set_xticklabels(["0", "0.04", "0.08", "0.12"], fontsize=7)
    # 两条 2sd 线横跨全幅，legend 放哪都会压线 → 线端标注略抬离各自参考线
    ax.text(0.128, 0.0610, r"$2s(F_1)$, n = 408", ha="right", fontsize=6.2, color="#2c7fb8")
    ax.text(0.128, 0.0410, r"$2s(F_1)$, n = 943", ha="right", fontsize=6.2, color="#1a5276")
    ax.text(0.128, 0.0255, r"$A_{\rm upper}$", ha="right", fontsize=6.6, color="#c0392b")
    ax.set_title("Upper bound below noise", fontsize=8)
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
def fig4():
    """跨区域：没数据 vs 没信号。"""
    fig = plt.figure(figsize=(PRINT_W2, 1.95))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.1, 1.0], wspace=0.40)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.92, bottom=0.44)

    # (a) 分带 Δ：标注缩短为两行短文本，避免相邻点文字相撞
    ax = fig.add_subplot(gs[0, 0])
    xs = np.arange(3)
    ax.errorbar(xs, CANT["d_med"][:3], yerr=[v / 2 for v in CANT["d_iqr"][:3]],
                fmt="o", color="#c0392b", ms=4.5, lw=1.1, capsize=2.5)
    for i, (m, np_, ni) in enumerate(zip(CANT["d_med"][:3], CANT["n_poly"][:3], CANT["n_img"][:3])):
        # 标签放到该点误差棒上端之外（原来是 m+0.42，正好压在棒线上）
        off = CANT["d_iqr"][i] / 2 + 0.22 + (0.95 if i == 0 else 0)
        ax.text(i + (0.15 if i == 0 else (-0.06 if i == 2 else 0)), m + off + (0.12 if i == 2 else 0),
                "%.2f\n(%d poly / %d img)" % (m, np_, ni),
                ha="left" if i == 0 else ("right" if i == 2 else "center"),
                va="bottom", fontsize=6.2)
    ax.set_xticks(xs); ax.set_xticklabels(["1.3–3", "3–8", "8–12"], fontsize=8)
    ax.set_xlabel(r"10 m wind (m s$^{-1}$)")
    ax.set_ylabel(r"$\Delta = \sigma^0_{\rm fg}-\sigma^0_{\rm bg}$ (dB)")
    ax.set_ylim(-6.2, -1.2)
    ax.axvline(2, color="k", ls=":", lw=0.7)
    ax.set_title("Contrast collapses", fontsize=8)
    _sublabel(ax, "(a)", y=-0.55)

    # (b) 单斜率 vs 分段：图例移右上并缩短文字
    ax = fig.add_subplot(gs[0, 1])
    w = np.linspace(*CANT["w_range"], 50)
    single = CANT["d_med"][1] + CANT["slope"] * (w - 5.5)
    seg = np.where(w <= CANT["split_w"], CANT["d_med"][1] + CANT["seg_lo"] * (w - 5.5),
                   CANT["d_med"][1] + CANT["seg_lo"] * (CANT["split_w"] - 5.5) + CANT["seg_hi"] * (w - CANT["split_w"]))
    ax.plot(w, single, "-", color="#7f8c8d", lw=1.2,
            label="single fit: +%.2f$\\pm$%.2f" % (CANT["slope"], CANT["slope_se"]))
    ax.plot(w, seg, "-", color="#c0392b", lw=1.4,
            label="segmented: %+.2f / %+.2f" % (CANT["seg_lo"], CANT["seg_hi"]))
    ax.axvline(CANT["split_w"], color="k", ls=":", lw=0.7)
    ax.text(CANT["split_w"] + 0.12, -4.98, "split 8 m s$^{-1}$", fontsize=6.5)
    ax.set_xlabel(r"10 m wind (m s$^{-1}$)"); ax.set_ylabel(r"$\Delta$ (dB)")
    ax.legend(frameon=False, fontsize=6.8, loc="upper left")
    ax.set_title("One line crosses two regimes", fontsize=8)
    _sublabel(ax, "(b)", y=-0.55)

    # (c) 没数据 vs 没信号：箭头缩短，避开文字行
    ax = fig.add_subplot(gs[0, 2])
    ax.axis("off")
    ax.text(0.5, 0.90, "Med. 2019: %d oil blocks < 8 m s$^{-1}$; %d $\\geq$ 8" % (
            sum(BAND_OIL[:2]), BAND_OIL[2] + BAND_OIL[3]), ha="center", fontsize=6.8)
    ax.text(0.5, 0.70, "-> NO DATA above 8 m s$^{-1}$", ha="center", fontsize=7, color="#b9770e")
    ax.text(0.5, 0.50, "Gulf 2020 (Cantarell): $\\Delta$ %.2f -> %.2f dB" % (
            CANT["d_med"][1], CANT["d_med"][2]), ha="center", fontsize=6.8)
    ax.text(0.5, 0.30, "-> NO SIGNAL above 8 m s$^{-1}$", ha="center", fontsize=7, color="#922b21")
    ax.text(0.5, 0.08, "absent data can be fixed; absent signal cannot",
            ha="center", fontsize=6.8, style="italic")
    ax.set_title("No data vs no signal", fontsize=8)
    _sublabel(ax, "(c)", y=-0.55)

    _save(fig, "fig4")


if __name__ == "__main__":
    _ALL = dict(fig1=fig1, fig2=fig2, fig3=fig3, fig4=fig4)
    for _name, _fn in _ALL.items():
        if _ONLY is None or _name in _ONLY:
            _fn()
    print("done -> %s" % OUT)

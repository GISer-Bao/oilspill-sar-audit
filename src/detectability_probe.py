#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""detectability_probe.py —— 两箱对比到底能不能检出？（零下载、零影像）

为什么需要它
------------
物理箱界核算后只剩 2 箱（0–3 与 3–8 m/s，全池油块 336 / 902）。样本量够，但
**信号可能不够**：`G2′` 要测的 `A(base)` 来自「清洁海面与油膜对风的敏感度之差」

    Δμ(两箱之差) ≈ (a_c − a_o) · Δw

若 `(a_c − a_o)` 只有 0.02—0.10 dB/(m/s)，两箱 Δw≈4，则 Δμ 只差 0.1—0.4 dB，
而块间 σ⁰ 散度有 1.5—2.7 dB。这时 `A(base)` 可能小到与 F1 的抽样噪声同量级 →
`G2′` 必然判 DEGENERATE，白花 78—194 GB 下载。

本脚本回答三个问题，全部是纯算术
--------------------------------
1. **分离度**：油片与清洁片的 σ⁰ 分布差多少（用现有 patch 实测拟合）；
2. **上界**：若允许**每个箱各自取最优阈值**（这对 base 臂已是慷慨的放松），
   F1 在 0–3 与 3–8 之间最多能差多少 —— 记为 `A_upper`，它 ≥ 任何可实现 base 臂的落差；
3. **噪声地板**：在给定每箱块数与块级正例率下，F1 的抽样标准差是多少。

判定：若 `A_upper < 2 × sd(F1)`，则**即使下满全池，两箱对比也测不出来**——
这不是样本量问题，是两箱的物理差异本身小于噪声。

**明确不做什么**：不重跑「σ⁰ ~ 风」的横截面回归。那条路已三版全负（报告 §4.17：
非风基线差 5—7 dB 压过风速信号），再跑一遍只是把同一个失败重演。本脚本直接把
`(a_c − a_o)` 当**扫描参数**，看它要多大才够被检出——反解出「要求」而非「估计」。

输入（二选一）
--------------
  --index patch_index_*.csv    patch 级（默认；正例数由数据实测并打印，油侧 sd 估计不稳，已告警）
  --blocks block_index.csv     块级（正例 13 个，更不稳；仅作对照）

用法
----
  python detectability_probe.py --index "..\\results\\patch_index_*.csv"
  python detectability_probe.py --index "..\\results\\patch_index_*.csv" --prevalence 0.37
  python detectability_probe.py --blocks ..\\results\\block_index.csv

输出
----
  results/detectability_probe.txt
  results/detectability_probe.csv
"""
from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import random
import statistics
import sys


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

F1_HALF_MEASURED = 0.0176      # 上次实测的 A(base) 噪声尺度（binned_f1 的 f1_half）


def load_rows(patterns, score_col, label_ok_only=True):
    files = []
    for p in patterns:
        hit = sorted(glob.glob(p))
        files.extend(hit if hit else [p])
    files = [f for f in files if os.path.exists(f)]
    if not files:
        sys.exit("[FATAL] --index 没有匹配到任何文件")
    pos, neg = [], []
    for path in files:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh):
                try:
                    v = float(r[score_col])
                    y = float(r["label"])
                except (KeyError, TypeError, ValueError):
                    continue
                (pos if y >= 1 else neg).append(v)
    return pos, neg, files


def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def p_above(t, mu, sd):
    if sd <= 0:
        return 1.0 if mu > t else 0.0
    return 0.5 * math.erfc((t - mu) / (sd * math.sqrt(2.0)))


def f1_at(t, pi, mp, sp, mn, sn):
    """σ⁰ 越低越像油：判为油 = value < t（等价于 score=−σ⁰ > −t）。"""
    tpr = 1.0 - p_above(t, mp, sp)      # P(x < t | 油)
    fpr = 1.0 - p_above(t, mn, sn)      # P(x < t | 清洁)
    tp = pi * tpr
    fp = (1 - pi) * fpr
    fn = pi * (1 - tpr)
    if tp + fp <= 0 or tp + fn <= 0:
        return 0.0
    prec = tp / (tp + fp)
    rec = tp / (tp + fn)
    if prec + rec <= 0:
        return 0.0
    return 2 * prec * rec / (prec + rec)


def f1_max(mp, sp, mn, sn, pi, lo=None, hi=None, n=1200):
    """在阈值上取 F1 最大值（对 base 臂已是慷慨放松：允许每箱各自最优化）。"""
    lo = (mn - 4 * sn) if lo is None else lo
    hi = (mp + 4 * sp) if hi is None else hi
    if hi <= lo:
        lo, hi = min(mp, mn) - 1, max(mp, mn) + 1
    best_t, best = None, -1.0
    for i in range(n + 1):
        t = lo + (hi - lo) * i / n
        f = f1_at(t, pi, mp, sp, mn, sn)
        if f > best:
            best, best_t = f, t
    return best, best_t


def sd_f1(n_blocks, pi, mp, sp, mn, sn, t, reps=400, seed=11):
    """固定阈值 t 下，n 块的 F1 抽样标准差（蒙特卡洛）。"""
    rnd = random.Random(seed)
    vals = []
    for _ in range(reps):
        tp = fp = fn = 0
        for _ in range(n_blocks):
            is_oil = rnd.random() < pi
            x = rnd.gauss(mp, sp) if is_oil else rnd.gauss(mn, sn)
            pred = x < t
            if is_oil and pred:
                tp += 1
            elif is_oil and not pred:
                fn += 1
            elif pred:
                fp += 1
        if tp + fp == 0 or tp + fn == 0:
            continue
        p = tp / (tp + fp); r = tp / (tp + fn)
        if p + r > 0:
            vals.append(2 * p * r / (p + r))
    return statistics.pstdev(vals) if len(vals) > 2 else float("nan")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="两箱对比可检出性探针（零下载）")
    ap.add_argument("--index", nargs="*", default=[], help="patch_index_*.csv")
    ap.add_argument("--blocks", default="", help="block_index.csv（可选，块级口径）")
    ap.add_argument("--score-col", default="sigma0_db_p10")
    ap.add_argument("--prevalence", type=float, default=0.37,
                    help="块级正例率（全池实测 0.3667）；patch 级勿用 0.0025，那会造成地板效应")
    ap.add_argument("--n-blocks-per-bin", default="30,60,120,300",
                    help="情景：每箱块数（逗号分隔）")
    ap.add_argument("--w1", type=float, default=1.5, help="低风箱代表风速")
    ap.add_argument("--w2", type=float, default=5.5, help="中风箱代表风速")
    ap.add_argument("--outdir", default=os.path.join(here, "..", "results"))
    args = ap.parse_args()

    if args.blocks:
        pos, neg, files = load_rows([args.blocks], args.score_col)
        mode = f"块级（{args.blocks}）"
    else:
        if not args.index:
            sys.exit("[FATAL] 需要 --index 或 --blocks")
        pos, neg, files = load_rows(args.index, args.score_col)
        mode = f"patch 级（{len(files)} 个索引文件）"
    if len(pos) < 2 or len(neg) < 2:
        sys.exit(f"[FATAL] 正/负样本太少（正 {len(pos)}、负 {len(neg)}），无法拟合")

    mp, sp = statistics.fmean(pos), statistics.pstdev(pos)
    mn, sn = statistics.fmean(neg), statistics.pstdev(neg)
    pi = args.prevalence
    dw = args.w2 - args.w1

    os.makedirs(args.outdir, exist_ok=True)
    L = []
    L.append("=== 两箱对比可检出性探针（零下载）===")
    L.append(f"数据口径：{mode}")
    L.append(f"σ⁰ 列：{args.score_col}｜正例 {len(pos)}、负例 {len(neg)}")
    L.append(f"油片 μ={mp:.3f} sd={sp:.3f} dB；清洁 μ={mn:.3f} sd={sn:.3f} dB；"
             f"分离 Δμ={mn - mp:.3f} dB")
    if len(pos) < 100:
        L.append(f"⚠ 正例只有 {len(pos)} 个：油侧 sd 估计不稳，下面的分离度仅供参考；"
                 f"换块级口径只会更少，故本表**不用于估参数，只用于判量级**")
    L.append(f"块级正例率 π={pi}（若按 patch 级 0.0025 算会得到虚假的低 F1，禁用）")
    L.append(f"两箱代表风速 {args.w1} 与 {args.w2} m/s，Δw={dw:.1f}")
    L.append("")
    L.append("--- 问题 1：F1 对分离度的敏感度 ---")
    L.append("Δμ 取值 → 各自最优阈值下的 F1_max")
    base_f1, _t = f1_max(mp, sp, mn, sn, pi)
    L.append(f"  实测 Δμ={mn - mp:.2f} dB → F1_max={base_f1:.4f}")
    grid = [-1.0, -0.5, 0.0, 0.5, 1.0]
    for d in grid:
        f, _ = f1_max(mp + d, sp, mn, sn, pi)
        L.append(f"  Δμ{(mn - mp) + d:6.2f} dB（油侧位移 {d:+.1f} dB）→ F1_max={f:.4f}")
    L.append("")
    L.append("--- 问题 2：A(base) 的上界（允许每箱各自取最优阈值）---")
    L.append("(a_c−a_o) 是要扫描的参数，不是估计值；Δμ 位移 = (a_c−a_o)×Δw")
    L.append("(a_c−a_o) 是要扫描的参数，不是估计值；Δμ 位移 = (a_c−a_o)×(w−w̄)")
    L.append("符号：油膜阻尼使油侧随风上升得**更慢**，故低风箱分离更大、高风箱更小。")
    rows_csv = []
    A_upper = {}
    wbar = (args.w1 + args.w2) / 2.0
    for da in (0.02, 0.04, 0.06, 0.08, 0.12):
        d1 = -da * (wbar - args.w1)     # 低风箱：油侧更低 → 分离更大（F1 更高）
        d2 = -da * (wbar - args.w2)     # 高风箱：油侧更高 → 分离更小（F1 更低）
        f_lo, _ = f1_max(mp + d1, sp, mn, sn, pi)
        f_hi, _ = f1_max(mp + d2, sp, mn, sn, pi)
        A = abs(f_lo - f_hi)
        A_upper[da] = A
        L.append(f"  a_c−a_o={da:.2f} dB/(m/s) → Δμ 位移 低箱 {d1:+.2f} / 高箱 {d2:+.2f} dB → "
                 f"F1_lo={f_lo:.4f}、F1_hi={f_hi:.4f}、A_upper={A:.4f}")
        rows_csv.append(dict(item="A_upper", param=f"da={da}", value=f"{A:.6f}"))
    L.append("")
    L.append("--- 问题 3：F1 的抽样噪声地板 ---")
    L.append("每箱块数 → 固定阈值下的 sd(F1)（π=%.2f）" % pi)
    n_list = [int(x) for x in args.n_blocks_per_bin.split(",") if x.strip()]
    sd_by_n = {}
    for n in n_list:
        sd = sd_f1(n, pi, mp, sp, mn, sn, _t)
        sd_by_n[n] = sd
        L.append(f"  n={n:4d}/箱 → sd(F1)={sd:.4f}"
                 + (f"（参考：上次实测 f1_half={F1_HALF_MEASURED}）" if n == 30 else ""))
        rows_csv.append(dict(item="sd_f1", param=f"n={n}", value=f"{sd:.6f}"))
    L.append("")
    L.append("--- 判定（先写死的规则）---")
    L.append("若 A_upper < 2×sd(F1)，则**即使下满全池，两箱对比也测不出来**：")
    L.append("两箱的物理差异小于噪声，不是样本量问题。")
    L.append("")
    L.append("  (a_c−a_o)   A_upper   n=30 的 2sd   是否可检出")
    verdict_any = False
    for da in (0.02, 0.04, 0.06, 0.08, 0.12):
        two = 2 * sd_by_n.get(30, float("nan"))
        ok = A_upper[da] > two
        verdict_any = verdict_any or ok
        L.append(f"  {da:8.2f}   {A_upper[da]:.4f}   {two:.4f}          "
                 f"{'✔ 可检出' if ok else '✘ 不可检出'}")
    L.append("")
    need = None
    thr2 = 2 * sd_by_n.get(30, float("inf"))
    for k in range(1, 21):
        da = k * 0.01
        d1 = -da * (wbar - args.w1)
        d2 = -da * (wbar - args.w2)
        a1, _ = f1_max(mp + d1, sp, mn, sn, pi)
        a2, _ = f1_max(mp + d2, sp, mn, sn, pi)
        if abs(a1 - a2) > thr2:
            need = da
            break
    if need is None:
        L.append(f"反解：在 a_c−a_o ≤ 0.20 dB/(m/s) 全范围内，n=30/箱 都**不可检出**。")
    else:
        L.append(f"反解：n=30/箱 要可检出，需 a_c−a_o ≥ **{need:.2f} dB/(m/s)**。"
                 f"（对比：GMF 先验给清洁海面 a_c≈0.112—0.144；"
                 f"若油膜阻尼让 a_o 只低 10—30%，则 a_c−a_o 仅 0.01—0.04）")
    L.append("")
    L.append("--- 三条限制（须随结论一起报）---")
    L.append(f"1. 油侧 sd 由少量正例估得（本次 {len(pos)} 个），块级更少；"
             f"本表用于判量级，不用于定参数。")
    L.append("2. `A_upper` 允许每箱各自取最优阈值，**比任何可实现的 base 臂都宽松**——"
             "真实 base 的落差只会更小，故这是上界。")
    L.append("3. sd(F1) 用高斯假设模拟；实测块级 σ⁰ 分布未验证正态，量级参考。")

    txt = "\n".join(L)
    out_txt = os.path.join(args.outdir, "detectability_probe.txt")
    with open(out_txt, "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    out_csv = os.path.join(args.outdir, "detectability_probe.csv")
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["item", "param", "value"])
        w.writeheader()
        w.writerow(dict(item="mu_oil", param="", value=f"{mp:.6f}"))
        w.writerow(dict(item="sd_oil", param="", value=f"{sp:.6f}"))
        w.writerow(dict(item="mu_clean", param="", value=f"{mn:.6f}"))
        w.writerow(dict(item="sd_clean", param="", value=f"{sn:.6f}"))
        w.writerow(dict(item="f1_max_at_measured", param="", value=f"{base_f1:.6f}"))
        for r in rows_csv:
            w.writerow(r)

    print(txt)
    print(f"\n[输出] {_rel_path(out_txt)}")
    print(f"[输出] {_rel_path(out_csv)}")


if __name__ == "__main__":
    main()

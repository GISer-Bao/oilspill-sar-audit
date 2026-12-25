#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""g1b_interval_criterion.py —— G1b「1 dB 相容性」判据的区间版

背景
----
旧判据拿**点估计** a 去算期望合格对：合格对 = N_pairs × q(a)，
其中 q = P(|Δσ⁰| < 1 dB | |Δw| > 3 m/s)，模型 Δσ⁰ ≈ a·Δw + Δr。

问题：a 现在不是点估计，而是区间（GMF/CMOD 先验 + 油膜阻尼因子，四对实测
+0.112—+0.144 作一致性检验）。用区间中点算一个数，会把"不知道 a"这件事
藏起来——报出来的是一个假精确的期望对数。

本脚本把判据改成**最坏/最好情形双界**：
  最坏 = (a 取上界, σ_r 取上界)   ← 风效应最大、残差最大 → 合格对最少
  最好 = (a 取下界, σ_r 取下界)
**判定只看最坏情形**：最坏都够 N_min 才判 G1b 过；最好情形只用来报乐观界，
不得用来"抢救"结论。

公式
----
  q(a, σ_r, Δw) = Φ((S − a·Δw)/σ_r) − Φ((−S − a·Δw)/σ_r)，  S = 1 dB
  N_qual(a, σ_r) = Σ_pairs q(a, σ_r, Δw_pair)      （对实测 Δw 分布求和）
  N_required_pairs = N_min / q_worst                （反解：要凑够 N_min 需多少对）

两个必须承认的偏差（脚本会打印出来，别忽略）
--------------------------------------------
1) **Δw 用整帧标量风会高估**。实测四对的格点风 Δw / 标量 Δw 比为
   6.39/15.91=0.40、12.48/15.84=0.79、7.43/13.94=0.53、12.09/12.99=0.93
   （中位 0.66）。故 --dw-shrink 默认 0.66，另给 0.40 作悲观情形。
2) **Δr 按高斯**。配对残差实测 sd 0.41—1.18 dB（四对），但分布未验证近似
   正态。--inflate-sr 可放大 σ_r 做敏感性（默认 ×1.0）。

用法
----
  python g1b_interval_criterion.py --pairs ..\\results\\revisit_pairs_dw0.csv
  python g1b_interval_criterion.py --pairs ..\\results\\revisit_pairs_dw0.csv ^
      --a-lo 0.11 --a-hi 0.15 --sr-lo 0.4 --sr-hi 1.2 --n-min 500

输出
----
  results/g1b_interval_criterion.txt   判定与分箱表
  results/g1b_interval_criterion.csv   各角点与各 Δw 分箱的明细
"""
from __future__ import annotations

import argparse
import csv
import math
import os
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


def phi(z: float) -> float:
    """标准正态 CDF。"""
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def q_pass(a: float, sr: float, dw: float, s_db: float) -> float:
    """P(|a·Δw + Δr| < S)，Δr ~ N(0, sr²)。"""
    if sr <= 0:
        return 1.0 if abs(a * dw) < s_db else 0.0
    return phi((s_db - a * dw) / sr) - phi((-s_db - a * dw) / sr)


def load_dw(path: str, dw_min: float, shrink: float, max_km: float):
    d = []
    skipped = 0
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                wa = float(r["wind_a"])
                wb = float(r["wind_b"])
                km = float(r.get("center_km", "nan"))
            except (KeyError, TypeError, ValueError):
                skipped += 1
                continue
            dw = abs(wa - wb) * shrink
            if dw < dw_min:
                continue
            if math.isfinite(km) and max_km and km > max_km:
                continue
            d.append(dw)
    return d, skipped


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="G1b 1 dB 相容性判据的区间版")
    ap.add_argument("--pairs", required=True, help="含 wind_a/wind_b/center_km 的对表")
    ap.add_argument("--a-lo", type=float, default=0.112)
    ap.add_argument("--a-hi", type=float, default=0.144)
    ap.add_argument("--sr-lo", type=float, default=0.40)
    ap.add_argument("--sr-hi", type=float, default=1.20)
    ap.add_argument("--inflate-sr", type=float, default=1.0,
                    help="σ_r 放大因子（敏感性，默认 1.0）")
    ap.add_argument("--sigma-db", type=float, default=1.0, help="相容性阈值 S（dB）")
    ap.add_argument("--dw-min", type=float, default=3.0, help="|Δw| 门槛（m/s）")
    ap.add_argument("--dw-shrink", type=float, default=0.66,
                    help="标量风 Δw → 格点风 Δw 的收缩因子（四对实测中位 0.66）")
    ap.add_argument("--max-km", type=float, default=60.0)
    ap.add_argument("--n-min", type=int, default=500, help="G1b 合格对门槛")
    ap.add_argument("--outdir", default=os.path.join(here, "..", "results"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if not os.path.exists(args.pairs):
        sys.exit(f"[FATAL] 读不到对表：{args.pairs}")

    dws, skipped = load_dw(args.pairs, args.dw_min, args.dw_shrink, args.max_km)
    sr_lo = args.sr_lo * args.inflate_sr
    sr_hi = args.sr_hi * args.inflate_sr
    S = args.sigma_db

    lines = ["=== G1b「1 dB 相容性」区间判据 ===",
             f"对表 {_rel_path(args.pairs)}",
             f"a ∈ [{args.a_lo}, {args.a_hi}] dB/(m/s)（GMF/CMOD 先验 + 阻尼因子区间）",
             f"σ_r ∈ [{sr_lo:.2f}, {sr_hi:.2f}] dB（四对配对残差 sd 0.41—1.18，"
             f"乘敏感性因子 {args.inflate_sr:g}）",
             f"相容阈值 S = {S} dB｜Δw 门槛 ≥ {args.dw_min} m/s｜"
             f"Δw 收缩因子 {args.dw_shrink:g}｜中心距 ≤ {args.max_km:g} km",
             f"参与统计的对数 {len(dws)}（跳过 {skipped} 行）", ""]

    if not dws:
        lines.append("[FATAL] 过滤后没有满足 |Δw| 门槛的对，判据无法计算。")
        txt = "\n".join(lines)
        with open(os.path.join(args.outdir, "g1b_interval_criterion.txt"), "w",
                  encoding="utf-8") as fh:
            fh.write(txt + "\n")
        print(txt)
        sys.exit(1)

    dws_sorted = sorted(dws)
    corners = [("最坏 a_hi,σ_hi", args.a_hi, sr_hi),
               ("a_hi,σ_lo", args.a_hi, sr_lo),
               ("a_lo,σ_hi", args.a_lo, sr_hi),
               ("最好 a_lo,σ_lo", args.a_lo, sr_lo)]
    rows = []
    lines.append("--- 四个角点 ---")
    lines.append(f"{'角点':<16}{'a':>7}{'σ_r':>7}{'平均 q':>9}{'N_qual':>10}")
    for name, a, sr in corners:
        qbar = sum(q_pass(a, sr, d, S) for d in dws) / len(dws)
        nq = qbar * len(dws)
        rows.append({"corner": name, "a": a, "sigma_r": round(sr, 3),
                     "q_mean": round(qbar, 4), "n_qual": round(nq, 1),
                     "n_pairs": len(dws)})
        lines.append(f"{name:<16}{a:>7.3f}{sr:>7.2f}{qbar:>9.4f}{nq:>10.1f}")

    q_worst = rows[0]["q_mean"]
    q_best = rows[-1]["q_mean"]
    n_worst = q_worst * len(dws)
    n_best = q_best * len(dws)
    need_pairs = (args.n_min / q_worst) if q_worst > 0 else float("inf")

    # Δw 分箱
    lines.append("")
    lines.append("--- q 随 Δw 的变化（最坏角点）---")
    lines.append(f"{'Δw 区间':<14}{'对数':>7}{'q(a_hi,σ_hi)':>15}{'贡献合格对':>12}")
    edges = [3, 5, 7, 9, 12, 16, 25]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sub = [d for d in dws if lo <= d < hi]
        if not sub:
            continue
        qb = sum(q_pass(args.a_hi, sr_hi, d, S) for d in sub) / len(sub)
        lines.append(f"{f'{lo}–{hi} m/s':<14}{len(sub):>7}{qb:>15.4f}{qb * len(sub):>12.1f}")
        rows.append({"corner": f"bin {lo}-{hi}", "n_pairs": len(sub),
                     "q_mean": round(qb, 4), "n_qual": round(qb * len(sub), 1)})

    # 判定（四档：PASS / 临界通过 / 临界不通过 / FAIL）
    # 「临界」档是判据文档 §三.4 的规定：N_qual 与门槛之差落在 √N_qual 内时，
    # 判「临界」而不判「通过」。此处为 v1.1 补实现（v1.0 只写了 PASS/FAIL，
    # 与文档不一致——属「文档与实现漂移」，见 方法学教训与检查表 案例 H）。
    lines.append("")
    lines.append("--- 预登记判定 ---")
    lines.append(f"最坏情形合格对 N_qual = {n_worst:.0f}（门槛 {args.n_min}）")
    lines.append(f"最好情形合格对 N_qual = {n_best:.0f}")
    sd_worst = math.sqrt(max(n_worst, 1.0))
    gap = n_worst - args.n_min
    lines.append(f"泊松波动 √N = {sd_worst:.1f}｜与门槛之差 {gap:+.0f}｜"
                 f"临界带 ±{sd_worst:.1f}")
    if gap >= sd_worst:
        verdict = (f"[PASS] 最坏情形 {n_worst:.0f} ≥ {args.n_min} 且超出波动带宽 "
                   f"({sd_worst:.1f}) → G1b 判过。该结论不依赖 a 的具体取值，只依赖区间上界。")
    elif gap >= 0:
        verdict = (f"[临界通过] 最坏情形 {n_worst:.0f} 虽 ≥ {args.n_min}，但差距在泊松波动带 "
                   f"±{sd_worst:.1f} 内 → 按判据文档 §三.4 记「临界」，**不得写作通过**。")
    elif -gap <= sd_worst:
        verdict = (f"[临界不通过] 最坏情形 {n_worst:.0f} < {args.n_min}，但缺口 {-gap:.0f} "
                   f"在泊松波动带 ±{sd_worst:.1f} 内 → 记「临界不通过」，"
                   f"不得据此声称达标，也不得据此断言失败。")
    else:
        verdict = (f"[FAIL] 最坏情形 {n_worst:.0f} < {args.n_min}，缺口 {-gap:.0f} 远超 "
                   f"泊松波动带 ±{sd_worst:.1f} → 在 a 区间上界下 G1b 判不过。"
                   f"注意：这未必是「数据不够」，可能是 1 dB 判据与 |Δw|>3 "
                   f"在给定 a 下**结构对立**（a·Δw 本身已超 S）。")
    lines.append(verdict)
    lines.append(f"若仍要凑够 {args.n_min} 对：最坏情形需 {need_pairs:.0f} 对"
                 f"（当前 {len(dws)} 对，倍率 {need_pairs / len(dws):.1f}×）")
    lines.append(f"[重要] 当前对池 {len(dws)} 对是从**全部**已枚举帧元数据筛出，"
                 f"不是抽样；下 20—30 景只能得到其中子集，**不可能靠下载现有清单凑到更多对**。"
                 f"要提高对数只能扩大帧池（更多含油过境）或放宽空间/风差约束。")
    lines.append("")
    lines.append("--- 不得事后调整（预登记）---")
    lines.append("· 不得因为最坏情形不达标而回头放宽 S（1 dB）、降低 N_min 或缩窄 a 区间；")
    lines.append("· 不得只报最好情形；两个界必须同表出现；")
    lines.append("· 若最坏不达标，允许的处置只有三种：① 扩大场景数以增加对数（须先算倍率）、"
                 "② 改判据口径（如用 |Δσ⁰| 的分位数替代 1 dB 硬阈）并重新预登记、③ 承认 G1b 不过。")
    lines.append("")
    lines.append("--- 已知偏差（须随结论一起报）---")
    lines.append(f"· Δw：整帧标量风 → 格点风收缩因子取 {args.dw_shrink:g}（实测 0.40—0.93，中位 0.66）；"
                 f"取 0.40 重跑可作悲观界。")
    lines.append("· σ_r：按高斯；实测 0.41—1.18 dB，分布未验证。--inflate-sr 1.5 可做敏感性。")
    lines.append("· N_qual 是**期望值**，不是保证值；用于判据时须同时报泊松近似下的波动范围。")

    txt = "\n".join(lines)
    txt_path = os.path.join(args.outdir, "g1b_interval_criterion.txt")
    with open(txt_path, "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")

    csv_path = os.path.join(args.outdir, "g1b_interval_criterion.csv")
    keys = ["corner", "a", "sigma_r", "n_pairs", "q_mean", "n_qual"]
    with open(csv_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print(txt)
    print(f"\n[输出] {_rel_path(txt_path)}\n[输出] {_rel_path(csv_path)}")


if __name__ == "__main__":
    main()

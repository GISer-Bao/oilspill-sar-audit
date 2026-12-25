#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""g1b_effective_n.py —— G1b 门槛的功效核算与景级聚类有效样本量

回答两个问题（都零下载，只读已有对表）
--------------------------------------
1) 现有对池里，**景级聚簇有多严重**？——对数不等于独立样本数。
2) 门槛该是多少？——由下游检验（配对可分性，精确二项）反解，而不是拍一个 500。

判定规则（与 G1b_下游检验与门槛清算_v1.md §四一致，写死）
----------------------------------------------------------
  N_min_worst = n_req(δ) × DEFF_worst        DEFF_worst = Σ_s d_s² / Σ_s d_s
  N_min_best  = n_req(δ) × 1
  判 PASS ⇔ N_qual_worst ≥ N_min_worst ；同时并列报最好界

其中 d_s 是景 s 在合格对里出现的次数，n_req 由**精确二项**给出（不用正态近似）：
  c = min{ k : P(X≥k | p=0.5) ≤ α/2 }            （双侧 α）
  Power(n) = P(X ≥ c | p = 0.5+δ)
  n_req = min{ n : Power(n) ≥ 目标功效 }

偏差与限制（脚本会一起打印）
----------------------------
1) 过滤条件与 g1b_interval_criterion.py 完全相同，否则两处对数对不上：
   Δw = |wind_a − wind_b| × --dw-shrink ≥ --dw-min 且 center_km ≤ --max-km。
2) N_qual_worst / N_qual_best 由 g1b_interval_criterion.py 给出，本脚本不重算
   （那是另一件事：q 的角点积分）。默认取其实测值 284 / 473。
3) DEFF 取 ρ=1（景内完全相关）的**数学上界**，比真实值保守；真实 DEFF 要等模型
   输出到位后由景级 bootstrap 给。判定用最坏界，与区间判据的纪律一致。
4) 扩池会抬高 DEFF（同一景被更多对子共享），故脚本给出的扩池倍率是**乐观下界**。

用法
----
  python g1b_effective_n.py --pairs ..\\results\\revisit_pairs_dw0.csv
  python g1b_effective_n.py --pairs ..\\results\\revisit_pairs_dw0.csv ^
      --delta 0.10 --power 0.80 --n-qual-worst 284 --n-qual-best 473

输出
----
  results/g1b_effective_n.txt
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from collections import Counter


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


# ---------------------------------------------------------------- 二项精确计算
def _logpmf(i: int, n: int, p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        raise ValueError("p 必须在 (0,1)")
    return (math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
            + i * math.log(p) + (n - i) * math.log1p(-p))


def binom_sf(k: int, n: int, p: float) -> float:
    """P(X ≥ k)，X ~ Binomial(n, p)。"""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    logs = [_logpmf(i, n, p) for i in range(k, n + 1)]
    m = max(logs)
    return math.exp(m) * sum(math.exp(x - m) for x in logs)


def binom_crit(n: int, alpha: float) -> int:
    """双侧检验的临界值：最小的 k 使 P(X≥k | p=0.5) ≤ alpha/2。找不到返回 n+1。"""
    half = alpha / 2.0
    for k in range(0, n + 2):
        if binom_sf(k, n, 0.5) <= half:
            return k
    return n + 1


def power(n: int, delta: float, alpha: float) -> float:
    if n <= 0:
        return 0.0
    c = binom_crit(n, alpha)
    if c > n:
        return 0.0
    return binom_sf(c, n, 0.5 + delta)


def n_required(delta: float, alpha: float, target: float, hi: int = 20000) -> int:
    """最小 n 使 Power(n, δ) ≥ target（精确二项）。"""
    lo = 2
    if power(hi, delta, alpha) < target:
        return -1
    if power(lo, delta, alpha) >= target:
        return lo
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power(mid, delta, alpha) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def delta_detectable(n: int, alpha: float, target: float) -> float:
    """给定 n，反解 80% 功效能检出的最小 δ。"""
    if power(n, 0.001, alpha) >= target:
        return 0.0
    lo, hi = 0.001, 0.5
    while hi - lo > 1e-4:
        mid = (lo + hi) / 2.0
        if power(n, mid, alpha) >= target:
            hi = mid
        else:
            lo = mid
    return hi


# ---------------------------------------------------------------- 对表与景图
def load_pairs(path: str, dw_min: float, shrink: float, max_km: float):
    """与 g1b_interval_criterion.load_dw 完全相同的过滤条件。"""
    pairs = []
    skipped = 0
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                wa = float(r["wind_a"])
                wb = float(r["wind_b"])
                km = float(r.get("center_km", "nan"))
                sa = str(r["scene_a"]).strip()
                sb = str(r["scene_b"]).strip()
            except (KeyError, TypeError, ValueError):
                skipped += 1
                continue
            dw = abs(wa - wb) * shrink
            if dw < dw_min:
                continue
            if math.isfinite(km) and max_km and km > max_km:
                continue
            pairs.append((sa, sb, dw))
    return pairs, skipped


class DSU:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="G1b 门槛的功效核算与景级聚类有效样本量")
    ap.add_argument("--pairs", required=True, help="含 scene_a/scene_b/wind_a/wind_b/center_km 的对表")
    ap.add_argument("--dw-min", type=float, default=3.0)
    ap.add_argument("--dw-shrink", type=float, default=0.66)
    ap.add_argument("--max-km", type=float, default=60.0)
    ap.add_argument("--delta", type=float, default=0.10, help="效应锚：可检出泄露量（0.10 = p 从 0.5 升到 0.60）")
    ap.add_argument("--power", type=float, default=0.80)
    ap.add_argument("--alpha", type=float, default=0.05, help="双侧")
    ap.add_argument("--n-qual-worst", type=float, default=284.0,
                    help="g1b_interval_criterion.py 的最坏合格对数（默认 284）")
    ap.add_argument("--n-qual-best", type=float, default=473.0,
                    help="最好合格对数（默认 473）")
    ap.add_argument("--outdir", default=os.path.join(here, "..", "results"))
    args = ap.parse_args()

    if not os.path.exists(args.pairs):
        sys.exit(f"[FATAL] 读不到对表：{args.pairs}")
    os.makedirs(args.outdir, exist_ok=True)

    pairs, skipped = load_pairs(args.pairs, args.dw_min, args.dw_shrink, args.max_km)
    if not pairs:
        sys.exit("[FATAL] 过滤后没有对，无法核算。检查 --dw-min / --dw-shrink / --max-km。")

    n_pairs = len(pairs)
    deg = Counter()
    dsu = DSU()
    for sa, sb, _dw in pairs:
        deg[sa] += 1
        deg[sb] += 1
        dsu.union(sa, sb)

    n_scenes = len(deg)
    sum_d = sum(deg.values())
    sum_d2 = sum(d * d for d in deg.values())
    deff_worst = sum_d2 / sum_d                      # = Σd²/Σd，ρ=1 上界
    mean_deg = sum_d / n_scenes
    max_deg = max(deg.values())
    n_comp = len({dsu.find(s) for s in deg})

    n_req = n_required(args.delta, args.alpha, args.power)
    n_min_worst = n_req * deff_worst
    n_min_best = float(n_req)
    boundary_deff = args.n_qual_worst / n_req if n_req > 0 else float("nan")

    # 各 DEFF 下 284 对能检出的 δ（有效 n = n_qual / DEFF）
    deff_grid = [1.0, 1.2, 1.4, deff_worst, 1.5, 2.0, 2.5, 3.0]
    seen = []
    for d in deff_grid:
        if d <= 0:
            continue
        key = round(d, 4)
        if key in seen:
            continue
        seen.append(key)

    L = []
    L.append("=== G1b 门槛功效核算与景级聚类有效样本量 ===")
    L.append(f"对表 {_rel_path(args.pairs)}")
    L.append(f"过滤：Δw×{args.dw_shrink:g} ≥ {args.dw_min:g} m/s，中心距 ≤ {args.max_km:g} km"
             f"（与 g1b_interval_criterion.py 同条件）")
    L.append(f"合格对 n = {n_pairs}（跳过 {skipped} 行）")
    L.append("")
    L.append("--- 景级聚类结构 ---")
    L.append(f"涉及景数           {n_scenes}")
    L.append(f"平均度数 Σd/S      {mean_deg:.3f}  （每景平均出现在 {mean_deg:.2f} 对里）")
    L.append(f"最大度数           {max_deg}")
    L.append(f"连通分量数         {n_comp}")
    L.append(f"DEFF_worst = Σd²/Σd = {deff_worst:.4f}   （ρ=1 的最坏上界）")
    L.append(f"DEFF_best  = 1.0000   （独立假设）")
    L.append(f"有效样本量 n_eff = n/DEFF_worst = {n_pairs / deff_worst:.1f}")
    L.append("")
    L.append("度数前 10（景: 对数）:")
    for s, d in deg.most_common(10):
        L.append(f"  {d:3d}  {s}")
    L.append("")
    L.append("--- 精确二项反解（不用正态近似）---")
    L.append(f"设定：δ = {args.delta:g}（p 由 0.5 升到 {0.5 + args.delta:g}）｜"
             f"功效目标 {args.power:g}｜α = {args.alpha:g} 双侧")
    if n_req < 0:
        L.append("[FATAL] 在搜索上界内达不到该功效，检查输入。")
    else:
        L.append(f"名义所需对 n_req = {n_req}")
        # 正态近似对照，说明两者差多少
        z = 1.959963985
        zb = {0.80: 0.841621234, 0.90: 1.281551566}.get(args.power)
        if zb is not None:
            approx = (z + zb) ** 2 * 0.25 / (args.delta ** 2)
            L.append(f"（正态近似 {approx:.1f}；精确二项 {n_req}，"
                     f"比值 {n_req / approx:.3f}）")
        L.append("")
        L.append("--- 门槛双界与判定 ---")
        L.append(f"N_min_worst = {n_req} × DEFF_worst = {n_req} × {deff_worst:.4f} = {n_min_worst:.1f}")
        L.append(f"N_min_best  = {n_req} × 1.0000     = {n_min_best:.1f}")
        L.append(f"当前合格对 最坏 {args.n_qual_worst:.0f} / 最好 {args.n_qual_best:.0f}")
        L.append("")
        verdict = ("[PASS] 最坏 N_qual_worst ≥ N_min_worst → 按功效门槛 G1b 通过（须并列报最好界）"
                   if args.n_qual_worst >= n_min_worst else
                   "[FAIL] 最坏 N_qual_worst < N_min_worst → 按功效门槛 G1b 不通过")
        L.append(verdict)
        L.append(f"（对照：只有 DEFF_worst ≤ {boundary_deff:.3f} 时，"
                 f"现有 {args.n_qual_worst:.0f} 对才够 {n_req}×DEFF 的门槛）")
        L.append("")
        L.append("--- 现有合格对在各 DEFF 下 80% 功效能检出的最小 δ ---")
        L.append("  DEFF     有效n     可检出δ")
        for d in sorted(seen):
            neff = args.n_qual_worst / d
            if neff < 2:
                continue
            dd = delta_detectable(int(round(neff)), args.alpha, args.power)
            tag = "  ← 实测最坏" if abs(d - deff_worst) < 1e-9 else ""
            L.append(f"  {d:5.3f}   {neff:7.1f}   {dd * 100:6.2f} 点{tag}")
        L.append("")
        L.append("--- 若不过：扩池倍率（乐观下界）---")
        if args.n_qual_worst > 0:
            ratio_pairs = n_min_worst / args.n_qual_worst
            ratio_frames = math.sqrt(ratio_pairs)
            L.append(f"需合格对 {n_min_worst:.0f}，现有 {args.n_qual_worst:.0f} → 对池倍率 {ratio_pairs:.2f}×"
                     f"（池 535 → ≈{535 * ratio_pairs:.0f} 对）")
            L.append(f"帧数按 √ 关系 ≈{1063 * ratio_frames:.0f} 帧（现 1,063）")
            L.append("注意：扩池会抬高 DEFF_worst（同一景被更多对子共享），故上列倍率是**乐观下界**。")
        L.append("")
        L.append("--- 偏差与限制（须随结论一起报）---")
        L.append("· DEFF 取 ρ=1 的数学上界，比真实值保守；真实值待模型输出到位后由景级 bootstrap 给。")
        L.append("· N_qual 来自 g1b_interval_criterion.py 的角点积分，本脚本不重算；若那边换了 a/σ_r 区间须重跑两处。")
        L.append("· 配对可分性检验尚未实现（需模型输出），本脚本只解决「门槛该多少」与「有多少独立信息」。")

    txt = "\n".join(L)
    out = os.path.join(args.outdir, "g1b_effective_n.txt")
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    print(txt)
    print(f"\n[输出] {_rel_path(out)}")


if __name__ == "__main__":
    main()

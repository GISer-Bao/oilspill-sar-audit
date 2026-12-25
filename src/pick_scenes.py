#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""pick_scenes.py —— 按"风速跨度 + 过境去重 + 轨向均衡"挑景，而不是按 CSV 顺序

为什么需要它
------------
实测：按 pangaea_scenes.csv 的顺序取前 3 个产品，拿到的是 **AC3C / BBAA / B67E**，
三者的绝对轨道号都是 **025330**、时刻 15:56:38 / 15:57:03 / 15:57:28 首尾相接
—— 是**同一次过境被切成三帧**。后果：

  · 不能当 3 个独立样本（违反"禁止同景自配对"，测出来的是空间位置差）
  · 风速跨度仅 1.34 m/s，做不了 dσ⁰/dw 回归（需 ≥4 m/s、≥5 次过境）

所以挑景必须按设计来：一个过境只取一帧，覆盖尽量宽的风速，升降轨各半。

同时回答一个口径问题
--------------------
V6 报的"1,063 景"其实是 **1,063 个产品**；独立**过境次数**要按绝对轨道号去重才是。
本脚本顺带给出这个数，供修正 V6 的表述与景对空间的估计。

用法
----
  # 先看统计（不选）
  python pick_scenes.py --wind-csv ..\\results\\pangaea_scene_wind.csv --report-only

  # 挑 12 景，输出 ids.txt
  python pick_scenes.py --wind-csv ..\\results\\pangaea_scene_wind.csv ^
      --target 12 --out ..\\results\\pick_ids.txt

  # 下载（ids.txt 每行一个产品名，grd_fetch 直接吃）
  python grd_fetch.py --ids ..\\results\\pick_ids.txt --outdir ..\\data\\raw\\grd

输出
----
  results/pick_report.txt   统计与选择理由
  results/pick_ids.txt      选中产品名（每行一个，含 .SAFE）
  results/pick_table.csv    选中景的清单（风速/轨向/过境/帧数）
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

EST_GB_PER_SCENE = 1.4          # S1 IW GRD 单帧约 0.8—1.8 GB，取中位作估算


def abs_orbit(scene_id: str) -> str:
    """从产品名取绝对轨道号：S1A_IW_GRDH_1SDV_<start>_<stop>_025330_02CD9D_AC3C.SAFE"""
    for p in scene_id.replace(".SAFE", "").split("_"):
        if len(p) == 6 and p.isdigit():
            return p
    return scene_id


def load(path):
    if not os.path.exists(path):
        sys.exit(f"[FATAL] 找不到风场表：{path}")
    rows = []
    with open(path, "r", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            sid = (r.get("scene_id") or "").strip()
            if not sid:
                continue
            try:
                w = float(r["wind_ms"])
            except (KeyError, TypeError, ValueError):
                continue
            rows.append({"scene_id": sid,
                         "wind": w,
                         "pass": (r.get("orbit") or "").strip() or "?",
                         "utc": (r.get("utc_start") or "").strip(),
                         "orbit": abs_orbit(sid)})
    return rows


def group_by_overpass(rows):
    g = {}
    for r in rows:
        g.setdefault(r["orbit"], []).append(r)
    out = []
    for orb, rs in g.items():
        ws = sorted(x["wind"] for x in rs)
        n = len(ws)
        med = ws[n // 2] if n % 2 else 0.5 * (ws[n // 2 - 1] + ws[n // 2])
        out.append({"orbit": orb, "n_frames": n,
                    "wind_med": med, "wind_min": ws[0], "wind_max": ws[-1],
                    "pass": rs[0]["pass"],
                    "frames": sorted(rs, key=lambda x: x["wind"])})
    return sorted(out, key=lambda x: x["wind_med"])


def select(overs, target, bin_w=1.5, min_span=4.0, pick_rule="closest"):
    """按**帧级**风速分箱 + 过境唯一 + 轨向交替挑景。

    v3.14 修正：原实现按"过境中位数"分箱，却输出"风速最低的那一帧"当代表
    → 挑景口径与实际下载帧口径不一致。实测 026132 过境三帧为 14.64/13.52/2.05，
    标称 13.52 实际下到 2.05，误差 11.47 m/s，直接毁掉回归。

    现在改为：**候选就是帧**（每帧带自己的风速），分箱按帧风速，约束仍是"每过境只取一帧"。
    这样"标称风速 = 实际下载帧风速"，口径天然一致。
    """
    cands = []
    for o in overs:
        for f in o["frames"]:
            cands.append({"orbit": o["orbit"], "n_frames": o["n_frames"],
                          "wind": f["wind"], "pass": f["pass"],
                          "rep": f["scene_id"], "utc": f["utc"],
                          "siblings": [x["wind"] for x in o["frames"]]})
    if not cands:
        return []
    ws = [c["wind"] for c in cands]
    lo, hi = min(ws), max(ws)
    if hi - lo < min_span:
        print(f"[WARN] 可选帧的风速跨度只有 {hi - lo:.2f} m/s（< {min_span}），"
              f"回归仍不可辨识：需要扩充景池。")
    nb = max(2, int(round((hi - lo) / bin_w)) + 1)
    edges = [lo + i * (hi - lo) / max(1, nb - 1) for i in range(nb)]

    used, picked = set(), []
    want = ["asc", "desc"]

    # 第一轮：每个风速分箱取"帧风速"最接近的、且该过境尚未用过的帧
    for e in edges:
        cand = [c for c in cands if c["orbit"] not in used]
        if not cand:
            break
        pick = min(cand, key=lambda c: abs(c["wind"] - e))
        # 轨向交替：若与上一帧同向且存在另一向的近似候选，换一个
        if picked and pick["pass"] == picked[-1]["pass"] and pick["pass"] in want:
            alt = want[1] if pick["pass"] == want[0] else want[0]
            alts = [c for c in cand if c["pass"] == alt and abs(c["wind"] - e) <= bin_w]
            if alts:
                pick = min(alts, key=lambda c: abs(c["wind"] - e))
        picked.append(pick)
        used.add(pick["orbit"])
        if len(picked) >= target:
            return picked

    # 第二轮：仍不足，按"与已选帧风速最小距离最大"补（最大铺开）
    while len(picked) < target:
        cand = [c for c in cands if c["orbit"] not in used]
        if not cand:
            break
        pk = [p["wind"] for p in picked]

        def spread(c):
            return min(abs(c["wind"] - w) for w in pk)

        pick = max(cand, key=spread)
        picked.append(pick)
        used.add(pick["orbit"])
    return picked


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="按设计挑景（风速跨度 + 过境去重 + 轨向均衡）")
    ap.add_argument("--wind-csv", default=os.path.join(here, "..", "results", "pangaea_scene_wind.csv"))
    ap.add_argument("--target", type=int, default=12)
    ap.add_argument("--bin-w", type=float, default=1.5, help="风速分箱宽度（m/s）")
    ap.add_argument("--min-span", type=float, default=4.0, help="可接受的最小风速跨度（m/s）")
    ap.add_argument("--report-only", action="store_true", help="只出统计，不选景")
    ap.add_argument("--out", default=os.path.join(here, "..", "results", "pick_ids.txt"))
    ap.add_argument("--out-report", default=os.path.join(here, "..", "results", "pick_report.txt"))
    ap.add_argument("--out-table", default=os.path.join(here, "..", "results", "pick_table.csv"))
    args = ap.parse_args()

    rows = load(args.wind_csv)
    overs = group_by_overpass(rows)
    n_products, n_overs = len(rows), len(overs)
    frames = [o["n_frames"] for o in overs]
    ws = [o["wind_med"] for o in overs]

    L = ["=" * 74,
         "景池统计与挑景",
         "=" * 74,
         f"产品数（V6 报的 1,063）        : {n_products:,}",
         f"**独立过境数（按绝对轨道去重）**: {n_overs:,}   ← V6 应以这个口径表述",
         f"每过境的帧数 中位/最大         : {sorted(frames)[len(frames)//2]} / {max(frames)}",
         f"过境风速（中位数）范围         : {min(ws):.2f} — {max(ws):.2f} m/s（跨度 {max(ws)-min(ws):.2f}）",
         ""]

    # 说明"按顺序取前 N 个"为什么会踩坑
    first = rows[:3]
    if first:
        orbs = {abs_orbit(r["scene_id"]) for r in first}
        L.append("按 CSV 顺序取前 3 个产品：")
        for r in first:
            L.append(f"  {r['scene_id'][:44]}…  orbit={r['orbit']}  w={r['wind']:.2f}  {r['pass']}")
        if len(orbs) == 1:
            L.append(f"  → 只覆盖 {len(orbs)} 次过境：**不能当独立样本**，风速跨度仅 "
                     f"{max(x['wind'] for x in first) - min(x['wind'] for x in first):.2f} m/s")
        else:
            L.append(f"  → 覆盖 {len(orbs)} 次过境")
        L.append("")

    if len(overs) < 5 or (max(ws) - min(ws)) < args.min_span:
        L.append(f"[FAIL] 过境数 {len(overs)} / 跨度 {max(ws)-min(ws):.2f} m/s 不足，回归仍不可辨识。")

    if args.report_only:
        text = "\n".join(L)
        print(text)
        os.makedirs(os.path.dirname(os.path.abspath(args.out_report)), exist_ok=True)
        open(args.out_report, "w", encoding="utf-8").write(text + "\n")
        return

    picked = select(overs, args.target, args.bin_w, args.min_span)
    L += ["── 选中帧（每过境仅取一帧；风速=该帧自己的值，与下载口径一致）──",
          f"目标 {args.target} 景，实选 {len(picked)} 景，预计下载 ≈ "
          f"{len(picked) * EST_GB_PER_SCENE:.1f} GB",
          "",
          f"{'#':<3}{'绝对轨道':<10}{'轨向':<6}{'风速':>7}{'同过境其他帧':>22}  产品名（截断）",
          "-" * 90]
    for i, o in enumerate(picked, 1):
        others = [w for w in o["siblings"] if abs(w - o["wind"]) > 1e-9]
        sib = ("—" if not others else ",".join(f"{w:.2f}" for w in others))
        L.append(f"{i:<3}{o['orbit']:<10}{o['pass']:<6}{o['wind']:>7.2f}{sib:>22}  "
                 f"{o['rep'][:40]}…")
    sel_pass = [o["pass"] for o in picked]
    L += ["",
          f"选中帧风速跨度 {min(o['wind'] for o in picked):.2f} — "
          f"{max(o['wind'] for o in picked):.2f} m/s；"
          f"升轨 {sel_pass.count('asc')} / 降轨 {sel_pass.count('desc')}",
          "",
          "⚠ 自检：第二列'风速'就是该帧的值；若某个过境内的其他帧风速与它相差很大，",
          "   下载时必须下**这一帧**（产品名以最后一列为准），不要下同过境的其他帧。"]

    text = "\n".join(L)
    print(text)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    open(args.out_report, "w", encoding="utf-8").write(text + "\n")
    with open(args.out, "w", encoding="utf-8") as f:
        for o in picked:
            f.write(o["rep"] + "\n")
    with open(args.out_table, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        # 列名改为 frame_wind：这是**该帧自己的**风速，也是回归要用的值。
        # 旧列名 wind_med 混淆了"过境中位数"与"帧风速"，正是口径错位的来源。
        w.writerow(["abs_orbit", "pass", "frame_wind", "n_frames_in_orbit", "scene_id"])
        for o in picked:
            w.writerow([o["orbit"], o["pass"], f"{o['wind']:.3f}",
                        o["n_frames"], o["rep"]])
    print(f"\n[OK] ids 写入 {args.out}（{len(picked)} 行）")
    print(f"[OK] 清单写入 {args.out_table}")
    print(f"\n下一步：python grd_fetch.py --ids {args.out} --outdir ..\\data\\raw\\grd")


if __name__ == "__main__":
    main()

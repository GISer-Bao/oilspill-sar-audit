#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""find_revisit_pairs.py —— 找"同一地点、不同时间、不同风速"的重访对

为什么改用这个设计
------------------
横截面回归（8 个过境、各处一方）失败：实测**同一过境相邻两帧**（相隔 25 s、θ 差 1°、
ERA5 风速差 1.34 m/s）的 σ⁰ 中位数差 **5.12 dB**。这说明"地点/海况/辐射基线"的
差异在 5—7 dB 量级，而 16.5 m/s 风速跨度按物理只该带来 2.5—4 dB——横截面上
信号被基线盖住，a 估不出来。

重访对把"地点"固定住：同一条相对轨道（地面轨迹相同）在不同日期重复观测同一片海，
风速不同而地理位置相同 → 差异只能来自风与海况，不再混入地理基线。

相对轨道怎么算
--------------
S1 的 12 天重复周期 = 175 圈，故 **相对轨道号 = 绝对轨道号 % 175**。
同一相对轨道 = 同一条地面轨迹；相邻两次观测相隔约 12 天（或 6 天的邻轨）。

用法
----
  # 只看统计：有多少条轨迹重复出现过、能凑出多少对
  python find_revisit_pairs.py --report-only

  # 列出 |Δw| 最大的 20 对
  python find_revisit_pairs.py --min-dw 5 --top 20

  # 落盘成下载清单（每对取两帧，可直接喂 grd_fetch --ids）
  python find_revisit_pairs.py --min-dw 5 --top 20 --write-ids ..\\results\\revisit_ids.txt

判据
----
· 同相对轨道（同轨迹）
· 两帧中心距 < --max-km（默认 60 km；单帧足迹约 250×170 km，此距离内重叠充分）
· |Δw| ≥ --min-dw（默认 5 m/s，比横截面的 3 m/s 更严——因为对照组已无地理混淆）
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from collections import defaultdict


def abs_orbit(scene_id: str) -> str:
    for p in scene_id.replace(".SAFE", "").split("_"):
        if len(p) == 6 and p.isdigit():
            return p
    return ""


def rel_orbit(scene_id: str) -> int | None:
    a = abs_orbit(scene_id)
    if not a:
        return None
    return int(a) % 175


def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


def load(path):
    rows = []
    with open(path, "r", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            sid = (r.get("scene_id") or "").strip()
            try:
                w = float(r["wind_ms"])
                lat = float(r["lat_center"])
                lon = float(r["lon_center"])
            except (KeyError, TypeError, ValueError):
                continue
            rel = rel_orbit(sid)
            if rel is None:
                continue
            rows.append({"scene": sid.replace(".SAFE", ""), "rel": rel,
                         "abs": abs_orbit(sid), "w": w,
                         "lat": lat, "lon": lon,
                         "utc": (r.get("utc_start") or "").strip(),
                         "pass": (r.get("orbit") or "").strip()})
    return rows


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="找同一地点不同风的重复轨道对")
    ap.add_argument("--wind-csv", default=os.path.join(here, "..", "results", "pangaea_scene_wind.csv"))
    ap.add_argument("--min-dw", type=float, default=5.0, help="|Δw| 下限（m/s）")
    ap.add_argument("--max-km", type=float, default=60.0, help="两帧中心距上限（km）")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--write-ids", default=None)
    ap.add_argument("--out-csv", default=os.path.join(here, "..", "results", "revisit_pairs.csv"))
    args = ap.parse_args()

    rows = load(args.wind_csv)
    if not rows:
        sys.exit(f"[FATAL] 读不到有效行：{args.wind_csv}")

    by_rel = defaultdict(list)
    for r in rows:
        by_rel[r["rel"]].append(r)
    multi = {k: v for k, v in by_rel.items() if len(v) >= 2}

    print("=" * 74)
    print("重访对（同相对轨道 = 同地面轨迹，不同日期、不同风速）")
    print("=" * 74)
    print(f"帧总数 {len(rows)}｜不同相对轨道 {len(by_rel)}｜出现 ≥2 次的轨迹 {len(multi)}")
    if not multi:
        print("\n[FAIL] 没有任何一条轨迹被重复观测，无法构造重访对。")
        return 1

    pairs = []
    for rel, rs in multi.items():
        rs = sorted(rs, key=lambda x: x["utc"])
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                a, b = rs[i], rs[j]
                dw = abs(a["w"] - b["w"])
                if dw < args.min_dw:
                    continue
                km = haversine_km(a["lat"], a["lon"], b["lat"], b["lon"])
                if km > args.max_km:
                    continue
                pairs.append({"rel": rel, "a": a, "b": b,
                              "dw": dw, "km": km,
                              "d_utc": f"{a['utc'][:10]}→{b['utc'][:10]}"})
    pairs.sort(key=lambda p: -p["dw"])

    print(f"满足 |Δw| ≥ {args.min_dw} 且 中心距 ≤ {args.max_km} km 的对数：{len(pairs)}")
    if not pairs:
        print(f"\n[FAIL] 凑不出重访对。放宽 --min-dw 或 --max-km 后再看，"
              f"或考虑在更多相对轨道上扩样。")
        return 1

    print()
    print(f"{'#':<3}{'相对轨道':>8}{'帧A风速':>9}{'帧B风速':>9}{'Δw':>7}{'中心距':>8}  日期")
    print("-" * 74)
    for i, p in enumerate(pairs[:args.top], 1):
        print(f"{i:<3}{p['rel']:>8}{p['a']['w']:>9.2f}{p['b']['w']:>9.2f}"
              f"{p['dw']:>7.2f}{p['km']:>8.1f}  {p['d_utc']}")

    os.makedirs(os.path.dirname(os.path.abspath(args.out_csv)), exist_ok=True)
    with open(args.out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["rel_orbit", "scene_a", "wind_a", "utc_a", "pass_a",
                    "scene_b", "wind_b", "utc_b", "pass_b", "abs_dw", "center_km"])
        for p in pairs:
            w.writerow([p["rel"], p["a"]["scene"], f"{p['a']['w']:.3f}", p["a"]["utc"], p["a"]["pass"],
                        p["b"]["scene"], f"{p['b']['w']:.3f}", p["b"]["utc"], p["b"]["pass"],
                        f"{p['dw']:.3f}", f"{p['km']:.1f}"])
    print(f"\n[OK] 全部对写入 {args.out_csv}（{len(pairs)} 行）")

    if args.write_ids:
        seen, ids = set(), []
        for p in pairs[:args.top]:
            for k in ("a", "b"):
                s = p[k]["scene"]
                if s not in seen:
                    seen.add(s)
                    ids.append(s)
        with open(args.write_ids, "w", encoding="utf-8") as f:
            f.write("\n".join(ids) + "\n")
        print(f"[OK] 下载清单写入 {args.write_ids}（{len(ids)} 帧，"
              f"约 {len(ids) * 1.4:.1f} GB）")
        print(f"\n下一步：python grd_fetch.py --ids {args.write_ids} --outdir ..\\data\\raw\\grd")
    print("\n注意：重访对内**地点相同**，故 Δσ⁰ 不含地理基线；但两次观测的海况"
          "（涌浪、生物膜、降雨）仍可能不同，须在多对上看一致性，不能只看一对。")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""export_cantarell_points.py —— 导出 cantarell_band_census 的 24 个图级回归点

cantarell_band_census.py 的图级回归以「原表每幅图的第一条多边形所配格点风」
为图级风速 x、以该图全部多边形的 Δ 中位为 y。results/cantarell_polys.csv 是按
(wind, img) 排序写出的，直接读它会拿到每图最小风而非原表首条风，无法复现报告。
本脚本按原始表行序重建同一组 24 点，落盘 results/cantarell_image_points.csv，
并用 OLS 断言其复现报告值：

    合并   +0.2718 ± 0.0472  (n = 24)
    ≤8    +0.3499 ± 0.0629  (n = 19)
    >8    +0.2915 ± 0.4227  (n = 5)

用法：
  python src/export_cantarell_points.py
"""
from __future__ import annotations

import csv
import math
import os
import statistics

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = (os.path.join(ROOT, "data", "refs", "Oil_Stats_manual_windows_16bits_800x600.csv")
       if os.path.isfile(os.path.join(ROOT, "data", "refs", "Oil_Stats_manual_windows_16bits_800x600.csv"))
       else os.path.join(ROOT, "data", "Oil_Stats_manual_windows_16bits_800x600.csv"))
POLY = (os.path.join(ROOT, "results", "tables", "cantarell_polys.csv")
        if os.path.isfile(os.path.join(ROOT, "results", "tables", "cantarell_polys.csv"))
        else os.path.join(ROOT, "results", "cantarell_polys.csv"))
OUT = (os.path.join(ROOT, "results", "tables", "cantarell_image_points.csv")
       if os.path.isdir(os.path.join(ROOT, "results", "tables"))
       else os.path.join(ROOT, "results", "cantarell_image_points.csv"))


def ols(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    resid = [y - (my + b * (x - mx)) for x, y in zip(xs, ys)]
    se = math.sqrt(sum(r * r for r in resid) / (n - 2) / sxx)
    return b, se, my - b * mx


def main():
    wind = {}
    with open(POLY, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            wind[(r["img"].strip(), round(float(r["lat"]), 5),
                  round(float(r["lon"]), 5))] = float(r["wind_ms"])

    per = {}
    with open(SRC, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh, delimiter=";"):
            img = r["IMG_FNAME"].strip()
            key = (img, round(float(r["CENTR_KM_LAT"]), 5),
                   round(float(r["CENTR_KM_LON"]), 5))
            w = wind.get(key)
            if w is None:
                raise SystemExit("[FATAL] 无法匹配风值：%s" % (key,))
            per.setdefault(img, []).append((w, float(r["FG_MEAN"]) - float(r["BG_MEAN"])))

    rows = []
    for img, ps in per.items():
        rows.append((img, ps[0][0], statistics.median([p[1] for p in ps])))
    rows.sort(key=lambda t: (t[1], t[0]))
    assert len(rows) == 24, len(rows)

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["img", "wind_ms", "d_med"])
        for img, x, y in rows:
            w.writerow([img, "%.3f" % x, "%.4f" % y])

    xs = [r[1] for r in rows]
    ys = [r[2] for r in rows]
    b, se, a0 = ols(xs, ys)
    lo = [(x, y) for x, y in zip(xs, ys) if x <= 8.0]
    hi = [(x, y) for x, y in zip(xs, ys) if x > 8.0]
    bl, sel, al = ols([p[0] for p in lo], [p[1] for p in lo])
    bh, seh, ah = ols([p[0] for p in hi], [p[1] for p in hi])
    print("n=%d pooled %+.4f ± %.4f (intercept %+.4f)" % (len(rows), b, se, a0))
    print("<=8 n=%d %+.4f ± %.4f (intercept %+.4f)" % (len(lo), bl, sel, al))
    print(">8  n=%d %+.4f ± %.4f (intercept %+.4f)" % (len(hi), bh, seh, ah))
    assert abs(b - 0.2718) < 5e-5 and abs(se - 0.0472) < 5e-5
    assert len(lo) == 19 and abs(bl - 0.3499) < 5e-5 and abs(sel - 0.0629) < 5e-5
    assert len(hi) == 5 and abs(bh - 0.2915) < 5e-5 and abs(seh - 0.4227) < 5e-5
    print("[OK] -> %s" % os.path.relpath(OUT, ROOT))


if __name__ == "__main__":
    main()

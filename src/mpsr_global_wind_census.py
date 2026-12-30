#!/usr/bin/env python
# -*- coding: utf-8 -*-
r"""mpsr_global_wind_census.py —— NOAA MPSR 业务化溢油报告的风速普查（不碰影像）

第三份经验证据：业务化（非研究级标注）报告的成像时刻风速是否同样集中在低风段。若成立，
「标注只存在于低风」就是人工判读行为的普遍特征，而非单一档案的偶然。

为什么可用：MPSR 每份报告自带 IMAGE DATE + IMAGE TIME(HHMM UTC) + LOCATION(度分秒)，
足以定位到 ERA5 10 m 格点风；口径与主档案一致（Open-Meteo ERA5、最近整点、3/8/12/16 m/s
分带、每箱门槛 30，全照抄 block_wind_census.py）。它测的是「可见并被判读到的油」的风速，
是可检测性证据，不是溢油发生率估计。

做四件事：解析 reports/<年>/*.zip 内 MPSRinfo.txt（2018-03 起 2,720 份；legacy 年度整包 2012—2017
无 LOCATION，不纳入）；抽 REMARKS 中分析员自述风作独立校验；按 (月, 0.05°) 批量取 ERA5 风并配
最近整点；出分带普查与判读。

三条限制（随结果报）：空间范围是美国 EEZ 及邻近海域（N75/S−20/E−60/W140），不能写「全球普查」；
业务化判读非真值（REMARKS 多写 unconfirmed as oil）；仍是 ERA5 10 m 风（0.25° 平滑、非 SAR 面风）。
用法  python src/mpsr_global_wind_census.py [--dry-run | --force-parse] [--mpsr-dir 目录]
输出  results/tables/mpsr_reports_full.csv、mpsr_report_wind.csv、mpsr_band_census.csv、
      results/mpsr_wind_census.txt、results/_om_cache_mpsr/（可删）
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import urllib.parse
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

CELL = 0.05
CELLS_PER_REQ = 20
CACHE_TAG = "v1"
EDGES_DEFAULT = "3,8,12,16"
TARGET_DEFAULT = 30

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                      # 包根（脚本上两级）
# 原始 NOAA MPSR 报告不随包分发：默认取包外同级目录，可用 --mpsr-dir 指向别处
MPSR_DIR = os.path.normpath(os.path.join(ROOT, os.pardir, "data", "noaa_mpsr_oil_spill_reports"))

SAR_SENSORS = {"SENTINEL1A", "SENTINEL1B", "SENTINEL1C", "SENTINEL1D",
               "RADARSAT1", "RADARSAT2", "ICEYE", "CAPELLA", "TERRASARX",
               "COSMOSKYMED", "UAVSAR"}


def rel(p):
    try:
        return os.path.relpath(p, ROOT).replace("\\", "/")
    except ValueError:
        return str(p)


# ----------------------------------------------------------------- 解析
DMS = re.compile(r"(\d{1,3})\s*[°º]\s*(\d{1,2})\s*['′]\s*(\d{1,2}(?:\.\d+)?)\s*[\"″]?\s*([NSEW])")
WINDW = re.compile(r"\bwinds?\b", re.I)
WIND_RANGE = re.compile(r"(?:at|around|near|approximately|about|of|@|~|=)\s*(\d{1,2}(?:\.\d+)?)"
                        r"\s*(?:-|–|to)\s*(\d{1,2}(?:\.\d+)?)\s*(kts?|knots?|m/s|mph)\b", re.I)
WIND_ONE = re.compile(r"(?:at|around|near|approximately|about|@|~)\s*(\d{1,2}(?:\.\d+)?)"
                      r"\s*(kts?|knots?|m/s|mph)\b", re.I)
WIND_LOOSE = re.compile(r"\bwinds?\b[^.]{0,40}?(\d{1,2}(?:\.\d+)?)\s*(kts?|knots?|m/s|mph)\b", re.I)


def field(txt, name):
    m = re.search(r"^\s*%s\s*:\s*(.*)$" % re.escape(name), txt, re.M)
    return m.group(1).strip() if m else ""


def dms2dec(txt):
    hits = DMS.findall(txt or "")
    if len(hits) < 2:
        return None, None
    vals = []
    for d, m, s, h in hits[:2]:
        v = float(d) + float(m) / 60.0 + float(s) / 3600.0
        vals.append((-v if h in "SW" else v, h))
    lat = vals[0][0] if vals[0][1] in "NS" else vals[1][0]
    lon = vals[0][0] if vals[0][1] in "EW" else vals[1][0]
    return round(lat, 5), round(lon, 5)


def to_ms(v, u):
    u = u.lower()
    if u.startswith(("kt", "knot")):
        return v * 0.514444
    if u == "mph":
        return v * 0.44704
    return v


def parse_analyst_wind(rem):
    """从 REMARKS 抽分析员自述风。返回 (m/s, 方式)。区间取中值。"""
    if not WINDW.search(rem or ""):
        return np.nan, ""
    m = WIND_RANGE.search(rem)
    if m:
        lo, hi, u = float(m.group(1)), float(m.group(2)), m.group(3)
        return round((to_ms(lo, u) + to_ms(hi, u)) / 2, 2), "range_mid"
    m = WIND_ONE.search(rem)
    if m:
        return round(to_ms(float(m.group(1)), m.group(2)), 2), "single"
    m = WIND_LOOSE.search(rem)
    if m:
        return round(to_ms(float(m.group(1)), m.group(2)), 2), "loose"
    return np.nan, "no_num"


def remark_of(txt):
    m = re.search(r"^\s*REMARKS\s*:\s*([\s\S]*?)(?:^\s*UNCERTAINTIES\s*:|\Z)", txt, re.M)
    return " ".join(m.group(1).split()) if m else ""


def parse_reports(force=False):
    out = os.path.join(ROOT, "results", "tables", "mpsr_reports_full.csv")
    if os.path.exists(out) and not force:
        print("[parse] 复用 %s" % rel(out), flush=True)
        return pd.read_csv(out, dtype={"image_hhmm": str})
    zips = []
    repdir = os.path.join(MPSR_DIR, "reports")
    for y in sorted(os.listdir(repdir)):
        d = os.path.join(repdir, y)
        if not os.path.isdir(d):
            continue
        for f in sorted(os.listdir(d)):
            if f.lower().endswith(".zip"):
                zips.append((y, os.path.join(d, f)))
    print("[parse] 逐报告包 %d 个" % len(zips), flush=True)
    rows, bad = [], []
    for year_dir, zp in zips:
        try:
            with zipfile.ZipFile(zp) as zf:
                cand = [m for m in zf.namelist() if m.lower().endswith("mpsrinfo.txt")]
                if not cand:
                    bad.append((os.path.basename(zp), "no_mpsrinfo"))
                    continue
                txt = zf.read(cand[0]).decode("utf-8", "replace")
                db = [m for m in zf.namelist()
                      if m.lower().endswith(".dbf") and "point source" not in m.lower()]
                nfeat = int.from_bytes(zf.read(db[0])[:32][4:8], "little") if db else 0
        except Exception as exc:                                    # noqa: BLE001
            bad.append((os.path.basename(zp), repr(exc)))
            continue
        st = field(txt, "IMAGE TIME")
        hhmm = re.search(r"(\d{3,4})\s*UTC", st)
        lat, lon = dms2dec(field(txt, "LOCATION"))
        am = re.search(r"([\d.,]+)", field(txt, "AREA"))
        rem = remark_of(txt)
        aw, awk = parse_analyst_wind(rem)
        rows.append(dict(
            zip=os.path.basename(zp), year_dir=year_dir, n_feat=nfeat,
            report_date=field(txt, "REPORT DATE"),
            image_date=parse_date(field(txt, "IMAGE DATE")),
            image_hhmm=("%04d" % int(hhmm.group(1))) if hhmm else "",
            sensor=field(txt, "DATA SOURCE"), mode=field(txt, "MODE"),
            region=field(txt, "REGION"), sub_region=field(txt, "SUB REGION"),
            lat=lat, lon=lon,
            area_km2=(float(am.group(1).replace(",", "")) if am else np.nan),
            confidence=field(txt, "CONFIDENCE"),
            remark=rem[:600], analyst_wind_ms=aw, analyst_wind_kind=awk))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    df.to_csv(out, index=False, encoding="utf-8-sig")
    print("[parse] 写出 %s（%d 行，失败 %d）" % (rel(out), len(df), len(bad)), flush=True)
    for b in bad[:10]:
        print("   FAIL", b, flush=True)
    return df


def parse_date(s):
    s = (s or "").strip()
    for f in ("%m-%d-%Y", "%m/%d/%Y"):
        try:
            return pd.to_datetime(s, format=f).strftime("%Y-%m-%d")
        except Exception:                                          # noqa: BLE001
            continue
    if re.match(r"^\d{4}-\d{2}-\d{2}$", s):
        return s
    return ""


# ----------------------------------------------------------------- 抓风
def nearest_hour(hhmm):
    """与 era5_history.py / block_wind_census.py 同法：分钟 ≥30 进位。"""
    try:
        hh, mi = int(hhmm[:2]), int(hhmm[2:4])
    except (ValueError, IndexError):
        return None
    return min(23, hh + 1) if mi >= 30 else hh


def quantize(lat, lon):
    return (round(round(lat / CELL) * CELL, 3), round(round(lon / CELL) * CELL, 3))


def om_fetch(cells, d0, d1, cache_dir, timeout=120):
    os.makedirs(cache_dir, exist_ok=True)
    key = "|".join("%.3f,%.3f" % c for c in cells) + "|%s|%s|%s" % (d0, d1, CACHE_TAG)
    tag = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    cp = os.path.join(cache_dir, "cells_%s.json" % tag)
    if os.path.exists(cp):
        with open(cp, encoding="utf-8") as fh:
            js = json.load(fh)
    else:
        q = urllib.parse.urlencode({
            "latitude": ",".join("%.3f" % a for a, _ in cells),
            "longitude": ",".join("%.3f" % b for _, b in cells),
            "start_date": d0, "end_date": d1,
            "hourly": "wind_speed_10m", "wind_speed_unit": "ms", "timezone": "UTC"})
        url = "https://archive-api.open-meteo.com/v1/archive?" + q
        js = None
        for k in range(3):
            try:
                with urllib.request.urlopen(url, timeout=timeout) as r:
                    js = json.loads(r.read().decode("utf-8"))
                break
            except Exception as exc:                               # noqa: BLE001
                if k == 2:
                    print("   FAIL", tag, exc, flush=True)
                else:
                    import time as _t
                    _t.sleep(3 * (k + 1))
        if js is None:
            return {}
        with open(cp, "w", encoding="utf-8") as fh:
            json.dump(js, fh)
    items = js if isinstance(js, list) else [js]
    out = {}
    for (a, b), it in zip(cells, items or []):
        h = (it or {}).get("hourly", {})
        out[(a, b)] = dict(zip(h.get("time", []), h.get("wind_speed_10m", [])))
    return out


def attach_wind(df):
    df = df.copy()
    # CSV 往返会把 "0001" 读成 1.0，这里统一归一化为 4 位字符串
    hh = df["image_hhmm"].fillna("").astype(str).str.strip()
    hh = hh.str.replace(r"\.0+$", "", regex=True).str.replace(r"\D", "", regex=True)
    df["image_hhmm"] = hh.where(hh.str.len().isin((3, 4)), "").str.zfill(4)
    df["image_date"] = df["image_date"].fillna("").astype(str).str.strip()
    d = df[df["lat"].notna() & df["image_date"].str.fullmatch(r"\d{4}-\d{2}-\d{2}").fillna(False)
           & df["image_hhmm"].ne("")].copy()
    d["hour_utc"] = [nearest_hour(x) for x in d["image_hhmm"]]
    d = d[d["hour_utc"].notna()].copy()
    d["month"] = d["image_date"].str[:7]
    cells = [(quantize(a, b)) for a, b in zip(d["lat"], d["lon"])]
    d["cell_lat"] = [c[0] for c in cells]
    d["cell_lon"] = [c[1] for c in cells]
    print("[fetch] 可用报告 %d；独立 (月,格点) = %d" % (len(d), d.groupby("month")
          [["cell_lat", "cell_lon"]].apply(lambda x: len(x.drop_duplicates())).sum()), flush=True)

    cache = os.path.join(ROOT, "results", "_om_cache_mpsr")
    import datetime as _dt
    today = _dt.date.today().isoformat()          # API 的 end_date 上限=当天，超出返 400
    jobs = []
    for ym, g in d.groupby("month"):
        cl = sorted(set(zip(g["cell_lat"], g["cell_lon"])))
        y, m = int(ym[:4]), int(ym[5:7])
        last = [31, 29 if (y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)) else 28,
                31, 30, 31, 30, 31, 31, 30, 31, 30, 31][m - 1]
        d0, d1 = "%s-01" % ym, "%s-%02d" % (ym, last)
        if d0 > today:
            print("[fetch] 跳过未来月份 %s" % ym, flush=True)
            continue
        d1 = min(d1, today)
        for k in range(0, len(cl), CELLS_PER_REQ):
            jobs.append((cl[k:k + CELLS_PER_REQ], d0, d1, ym))
    print("[fetch] 请求 %d 批（每批 ≤%d 格点）" % (len(jobs), CELLS_PER_REQ), flush=True)

    series = {}
    nfail = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [(ym, ex.submit(om_fetch, c, a, b, cache)) for c, a, b, ym in jobs]
        for i, (ym, f) in enumerate(futs, 1):
            got = f.result()
            if not got:
                nfail += 1
                continue
            # 按 (格点, 月) 分键：同一格点在不同月份的风序列互不覆盖
            for cell, s in got.items():
                series[(cell, ym)] = s
            if i % 20 == 0:
                print("   %d/%d" % (i, len(jobs)), flush=True)
    print("[fetch] 格点×月序列 %d 条；失败批 %d" % (len(series), nfail), flush=True)

    winds, hit = [], 0
    for _, r in d.iterrows():
        key = "%sT%02d:00" % (r["image_date"], int(r["hour_utc"]))
        v = series.get(((r["cell_lat"], r["cell_lon"]), r["month"]), {}).get(key)
        winds.append(v)
        hit += 1 if v is not None else 0
    d["wind_ms"] = winds
    print("[fetch] 配上风 %d / %d（%.2f%%）" % (hit, len(d), 100.0 * hit / max(len(d), 1)), flush=True)
    return d


# ----------------------------------------------------------------- 普查
def sensor_group(s):
    k = re.sub(r"[\s\-_]", "", str(s or "")).upper()
    if k.startswith("SENTINEL1"):
        return "S1"
    if k in SAR_SENSORS:
        return "SAR_other"
    if k == "":
        return "unknown"
    return "optical"


def band_index(w, edges):
    b = 0
    while b < len(edges) and w > edges[b]:      # 与 block_wind_census.py 同法（上界闭）
        b += 1
    return min(b, len(edges))


def census(d, edges, target, group_col="grp"):
    rows = []
    nb = len(edges) + 1
    for grp, g in d.groupby(group_col):
        for b in range(nb):
            lo = 0.0 if b == 0 else edges[b - 1]
            hi = edges[b] if b < len(edges) else None
            sub = g[g["band"] == b]
            rows.append(dict(group=grp, band=b + 1,
                             lo=lo, hi=(hi if hi is not None else np.inf),
                             n_report=len(sub),
                             n_scene=sub["scene_key"].nunique(),
                             n_cell=sub[["cell_lat", "cell_lon"]].drop_duplicates().shape[0],
                             n_feat=int(sub["n_feat"].fillna(0).sum()),
                             share_report=(len(sub) / len(g) if len(g) else np.nan),
                             meets_target=(len(sub) >= target)))
    return pd.DataFrame(rows)


def main():
    global MPSR_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("--force-parse", action="store_true")
    ap.add_argument("--bin-edges", default=EDGES_DEFAULT)
    ap.add_argument("--target-pos", type=int, default=TARGET_DEFAULT)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--mpsr-dir", default=MPSR_DIR,
                    help="MPSR 报告根目录（含 reports/<年>/*.zip；原始数据不随包分发）")
    args = ap.parse_args()
    MPSR_DIR = args.mpsr_dir
    edges = sorted(float(x) for x in args.bin_edges.split(",") if x.strip())

    df = parse_reports(args.force_parse)
    print("[parse] 合计 %d 份；有坐标 %d；有时刻 %d" %
          (len(df), df["lat"].notna().sum(), df["image_hhmm"].ne("").sum()), flush=True)
    if args.dry_run:
        d = df[df["lat"].notna() & df["image_hhmm"].ne("")]
        d = d.assign(month=d["image_date"].str[:7])
        n = 0
        for ym, g in d.groupby("month"):
            n += math.ceil(len(set(zip(g["lat"].round(3), g["lon"].round(3)))) / CELLS_PER_REQ)
        print("[dry-run] 约需 %d 批请求" % n)
        return

    d = attach_wind(df)
    d = d[d["wind_ms"].notna()].copy()
    d["grp"] = [sensor_group(s) for s in d["sensor"]]
    d["band"] = [band_index(w, edges) for w in d["wind_ms"]]
    d["scene_key"] = (d["image_date"] + "_" + d["image_hhmm"] + "_" +
                      d["sensor"].astype(str).str.upper().str.replace(r"[\s\-_]", "", regex=True))
    d["analyst_band"] = [band_index(w, edges) if pd.notna(w) else -1
                         for w in d["analyst_wind_ms"]]

    os.makedirs(os.path.join(ROOT, "results", "tables"), exist_ok=True)
    out_rep = os.path.join(ROOT, "results", "tables", "mpsr_report_wind.csv")
    d.to_csv(out_rep, index=False, encoding="utf-8-sig")
    cen = census(d, edges, args.target_pos)
    out_cen = os.path.join(ROOT, "results", "tables", "mpsr_band_census.csv")
    cen.to_csv(out_cen, index=False, encoding="utf-8-sig")

    # ---------------- 报告正文
    L = []
    L.append("=== NOAA MPSR 业务化溢油报告 风速普查（不碰影像）===")
    L.append("源：data/noaa_mpsr_oil_spill_reports/reports/<年>/*.zip 内 MPSRinfo.txt")
    L.append("风源：Open-Meteo archive（底层 ERA5）10 m 风，最近整点；格点 %.2f°" % CELL)
    L.append("分带：%s（上界闭，w > 边界才进下一箱，与 block_wind_census.py 同法）；每箱门槛 %d"
             % ("/".join("%g" % e for e in edges), args.target_pos))
    L.append("")
    L.append("--- 语料 ---")
    L.append("报告 %d 份；配上风 %d 份；时间 %s — %s" %
             (len(df), len(d), df["image_date"].min(), df["image_date"].max()))
    L.append("唯一景（影像时刻+传感器）%d；多边形要素合计 %d" %
             (d["scene_key"].nunique(), int(d["n_feat"].fillna(0).sum())))
    L.append("区域：%s" % "、".join("%s %d" % (k, v) for k, v in
                                 df["region"].value_counts().items()))
    L.append("传感器组：%s" % "、".join("%s %d" % (k, v) for k, v in
                                  d["grp"].value_counts().items()))
    L.append("")
    for grp in ("S1", "SAR_other", "optical"):
        g = cen[cen["group"] == grp]
        if g.empty:
            continue
        n = int(g["n_report"].sum())
        L.append("--- 分带：%s（%d 份报告）---" % (grp, n))
        L.append("bin  风速段(m/s)        报告   占比     唯一景   格点    多边形   够不够")
        for _, r in g.iterrows():
            seg = ("≥%g" % r["lo"]) if not np.isfinite(r["hi"]) else ("%g—%g" % (r["lo"], r["hi"]))
            ok = "✔" if r["meets_target"] else "✘ 差 %d" % (args.target_pos - int(r["n_report"]))
            L.append("%3d  %-14s  %5d  %6.1f%%  %6d  %5d  %7d   %s" %
                     (r["band"], seg, r["n_report"], 100 * r["share_report"],
                      r["n_scene"], r["n_cell"], r["n_feat"], ok))
        # above 8
        if 8.0 in edges:
            k8 = edges.index(8.0) + 1
            hi_n = int(g[g["band"] > k8]["n_report"].sum())
            hi_f = int(g[g["band"] > k8]["n_feat"].sum())
            hi_c = g[g["band"] > k8]["n_cell"].sum()
            L.append("  above 8 m/s：报告 %d（%.2f%%）、多边形 %d，落在 %d 个格点"
                     % (hi_n, 100.0 * hi_n / n, hi_f, hi_c))
        L.append("")
    # 高风端是否由少数慢性源撑起
    if 8.0 in edges:
        s1 = d[(d["grp"] == "S1") & (d["wind_ms"] > 8.0)].copy()
        if len(s1):
            s1["loc"] = (s1["cell_lat"].round(2).astype(str) + "," +
                         s1["cell_lon"].round(2).astype(str))
            vc = s1["loc"].value_counts()
            top2 = int(vc.head(2).sum())
            L.append("--- 高风端（S1, >8 m/s）是否由少数慢性源撑起 ---")
            L.append("报告 %d 份 → 唯一景 %d、唯一位置 %.2f° 格点 %d；"
                     "最大 2 个位置占 %d 份（%.0f%%）"
                     % (len(s1), s1["scene_key"].nunique(), CELL,
                        s1[["cell_lat", "cell_lon"]].drop_duplicates().shape[0],
                        top2, 100.0 * top2 / len(s1)))
            L.append("  前 3 个位置：%s" % "、".join(
                "%s (%d 份%s)" % (k, v, "" if v > 2 else "") for k, v in vc.head(3).items()))
            L.append("  高风报告的区域：%s" % "、".join(
                "%s %d" % (k, v) for k, v in s1["region"].value_counts().items()))
            L.append("")
    # 阈值附近的一致性（ERA5 vs 分析员自述）
    cmp = d.dropna(subset=["wind_ms", "analyst_wind_ms"])
    if len(cmp):
        both = int(((cmp["wind_ms"] > 8) & (cmp["analyst_wind_ms"] > 8)).sum())
        e_only = int(((cmp["wind_ms"] > 8) & (cmp["analyst_wind_ms"] <= 8)).sum())
        a_only = int(((cmp["wind_ms"] <= 8) & (cmp["analyst_wind_ms"] > 8)).sum())
        b1 = int(((cmp["wind_ms"] > 8) & (cmp["analyst_wind_ms"] > 12)).sum())
        L.append("--- 8 m/s 阈值附近：ERA5 与分析员自述是否一致（n=%d）---" % len(cmp))
        L.append("  都 >8：%d；仅 ERA5 >8：%d；仅自述 >8：%d" % (both, e_only, a_only))
        L.append("  即 ERA5 判为 >8 的 %d 份里，只有 %d 份被分析员自述风证实"
                 % (both + e_only, both))
        L.append("")
    # 按年
    L.append("--- 按年：>8 m/s 报告占比（S1）---")
    s1all = d[d["grp"] == "S1"].copy()
    s1all["yr"] = s1all["image_date"].str[:4]
    for yr, g in s1all.groupby("yr"):
        hi = int((g["wind_ms"] > 8).sum())
        L.append("  %s  %4d 份，其中 >8 m/s %3d 份（%5.1f%%）"
                 % (yr, len(g), hi, 100.0 * hi / len(g)))
    L.append("")
    # 分析员自述风
    aw = d[d["analyst_wind_ms"].notna()]
    L.append("--- 分析员自述风（REMARKS，独立于 ERA5）---")
    L.append("可解析 %d / %d（%.1f%%）；中位 %.2f m/s、均值 %.2f、最大 %.2f"
             % (len(aw), len(d), 100.0 * len(aw) / len(d),
                aw["analyst_wind_ms"].median(), aw["analyst_wind_ms"].mean(),
                aw["analyst_wind_ms"].max()))
    for b in range(len(edges) + 1):
        sub = aw[aw["analyst_band"] == b]
        lo = 0.0 if b == 0 else edges[b - 1]
        hi = edges[b] if b < len(edges) else None
        seg = ("≥%g" % lo) if hi is None else ("%g—%g" % (lo, hi))
        L.append("  %-14s %5d  %5.1f%%" % (seg, len(sub), 100.0 * len(sub) / max(len(aw), 1)))
    cmp = aw[["wind_ms", "analyst_wind_ms"]].dropna()
    if len(cmp):
        diff = cmp["wind_ms"] - cmp["analyst_wind_ms"]
        L.append("  ERA5 − 自述风：中位 %+.2f、均值 %+.2f m/s（n=%d）；"
                 "ERA5 偏高 %.1f%% 的样本"
                 % (diff.median(), diff.mean(), len(cmp), 100.0 * (diff > 0).mean()))
    L.append("")
    L.append("--- 三条限制（须随结论一起报）---")
    L.append("1. 空间范围=美国 EEZ 及邻近海域（N75/S−20/E−60/W140），**不是全球**；")
    L.append("   区域计数以墨西哥湾/大西洋为主，结论不可外推为「全球溢油报告」分布。")
    L.append("2. 业务化人工判读产品：REMARKS 多写 'unconfirmed as oil'，非机器真值。")
    L.append("3. 风仍是 ERA5 10 m（0.25° 平滑），与主档案同源故可比，但同样不是 SAR 面风。")
    L.append("4. 它测的是「被看见并被判读到的油」的风速，不是「海上真实存在」的油——")
    L.append("   这正是可检测性证据；不可用它估计溢油发生率。")

    out_txt = os.path.join(ROOT, "results", "mpsr_wind_census.txt")
    with open(out_txt, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))
    print("\n[输出] %s" % rel(out_rep))
    print("[输出] %s" % rel(out_cen))
    print("[输出] %s" % rel(out_txt))


if __name__ == "__main__":
    sys.exit(main())

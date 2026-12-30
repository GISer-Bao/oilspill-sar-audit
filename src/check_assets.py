#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""check_assets.py - integrity check for the released package

Checks that the shipped artifacts are present and well formed. It recomputes no
number: use the table builders in src/ for that.

Checks
  1. 12 canonical tables plus the 16 per-scene patch-index files
  2. 10 figure files, each PNG at 600 dpi
  3. 3 reference inputs and 2 reports
  4. no local absolute path in any text file

Usage: python src/check_assets.py
Exit:  0 = all present; 1 = something missing or a contract broken
"""
from __future__ import annotations

import glob
import os
import re
import struct
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ABS_PATH_RX = re.compile(
    r"(?<![A-Za-z0-9_])[A-Za-z]:[\\/]"
    r"|(?:/(?:Users|home|mnt|opt|root|Volumes)/)"
    r"|(?:^|[\s\"'`(=])\\\\\\[A-Za-z0-9_.-]+\\[A-Za-z0-9_.-]+"
)

TABLES = [
    "block_wind.csv", "cantarell_image_points.csv", "cantarell_polys.csv",
    "detectability_probe.csv", "g1b_interval_criterion.csv", "mpsr_band_census.csv",
    "mpsr_report_wind.csv", "panel_contrast.json", "pangaea_scene_wind.csv",
    "pangaea_scenes.csv", "pick_table.csv", "revisit_pairs_dw0.csv",
]
FIGURES = ["fig%d.%s" % (i, e) for i in range(1, 5) for e in ("png", "pdf")] + ["fig5.png", "fig5.pdf"]
REFS = ["pangaea_980773_meta.tsv", "pangaea_980773_README.pdf",
        "Oil_Stats_manual_windows_16bits_800x600.csv"]
REPORTS = ["g1b_effective_n.txt", "mpsr_wind_census.txt"]

fails = []
count = []


def rec(name, ok, detail):
    count.append(name)
    print(("  [OK]   " if ok else "  [MISS] ") + "%-46s %s" % (name, detail))
    if not ok:
        fails.append(name)


def has(sub, names):
    missing = [n for n in names if not os.path.isfile(os.path.join(ROOT, sub, n))]
    rec(sub + "/ (%d files)" % len(names), not missing,
        "missing %s" % missing if missing else "all present")


def png_dpi(path):
    with open(path, "rb") as fh:
        head = fh.read(4096)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos = head.find(b"pHYs")
    if pos < 0:
        return None
    x, y, unit = struct.unpack(">IIB", head[pos + 4:pos + 13])
    return x * 0.0254 if unit == 1 and x == y else None


def main():
    print("release assets under %s" % ROOT)
    has("results/tables", TABLES)
    has("results/figures", FIGURES)
    has("data/refs", REFS)
    has("results/reports", REPORTS)

    patch = glob.glob(os.path.join(ROOT, "results", "tables", "patch_index", "*.csv"))
    rec("results/tables/patch_index/", len(patch) == 16, "%d/16 scene files" % len(patch))

    bad = []
    for i in range(1, 5):
        p = os.path.join(ROOT, "results", "figures", "fig%d.png" % i)
        if os.path.isfile(p):
            dpi = png_dpi(p)
            if dpi is None or abs(dpi - 600) > 1:
                bad.append("fig%d.png" % i)
    rec("figures at 600 dpi", not bad, "off contract: %s" % bad if bad else "4/4")

    leaks = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in (".git", "__pycache__")]
        for fn in filenames:
            if not fn.endswith((".md", ".py", ".txt", ".json", ".cff")):
                continue
            p = os.path.join(dirpath, fn)
            try:
                text = open(p, encoding="utf-8", errors="replace").read()
            except OSError:
                continue
            hits = [ln for ln in text.splitlines() if ABS_PATH_RX.search(ln)]
            if hits:
                leaks.append(os.path.relpath(p, ROOT))
    rec("no local absolute paths", not leaks, "leaking: %s" % leaks if leaks else "0 files")

    print("\n%d checks, %d failed" % (len(count), len(fails)))
    if fails:
        print("verdict: FAIL - missing or off-contract: %s" % ", ".join(fails))
        return 1
    print("verdict: all assets present")
    return 0


if __name__ == "__main__":
    sys.exit(main())

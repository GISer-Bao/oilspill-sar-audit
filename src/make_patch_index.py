#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""make_patch_index.py — 从 M4D 发布件构造 patch 索引（W1 数据接口）

它做三件事
----------
1. 版本核对（--verify-release）：重算五类像素总数，与 Krestenitis 2019 表 1 对齐，
   由此判定"下载到的到底是不是那 1,112 景五类集"。这是一次性、可复核的判据。
2. 切片统计：σ⁰ 均值/标准差、纹理同质性（GLCM homogeneity，v1.1 判据所需）、
   饱和像元比、有效像元比、类别构成。
3. 索引落盘：patch_index.csv，供 build_pairs.py 使用。

关于 8-bit 发布件的 σ⁰
----------------------
发布件的预处理是 crop → 重采样到 1250×650 → 辐射定标 → 7×7 中值滤波 →
dB 到"真实亮度值"的线性变换（Krestenitis et al. 2019, §2.1）。
即 DN ∝ 10^(σ⁰/10)（可能带未知增益与偏移）。因此：

    Δσ⁰(dB) = 10·log10(DN_a / DN_b)

在未知增益下**不变**（纯乘性增益会抵消）。所以反事实对的 1 dB 判据仍可算，
代价是：① 8-bit 量化误差（典型 DN≈50 时约 ±0.04 dB，可接受）；
      ② 饱和/截断像元破坏比值，必须剔除；
      ③ 7×7 中值滤波压缩小尺度对比，会使 |Δσ⁰| 系统性偏小（合格对数偏多，方向已知）。
凡是这三条未在数据卡中报告的结果，一律不可当作"物理量级"结论。

入射角 θ：发布件不含 θ，且切片经过任意裁剪与重采样，θ 不可从影像反推。
故本脚本要求外部提供 inc_deg（来自 S1 GRD 元数据的场景匹配结果），
缺失时如实写入 NaN，由 build_pairs.py 的有效性过滤自动排除——
这样"θ 缺失"会显式表现为合格对为 0，而不是悄悄放宽判据。

用法
----
python make_patch_index.py --images ../data/raw/images --masks ../data/raw/masks \
       --scene-meta ../data/meta/datacard.csv --wind-var era5_ws_nearest \
       --out ../data/meta/patch_index.csv --verify-release
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

try:
    from PIL import Image
except Exception:  # pragma: no cover
    Image = None

TABLE1 = {"sea": 797.7e6, "oil": 9.1e6, "lookalike": 50.4e6, "ship": 0.3e6, "land": 45.7e6}
TABLE1_TOL = 0.02   # 允许 2% 偏差（重采样与掩膜边界口径差异）


def read_array(path: str) -> np.ndarray:
    if Image is None:
        raise RuntimeError("需要 Pillow：pip install pillow")
    with Image.open(path) as im:
        a = np.array(im)
    if a.ndim == 3:
        # RGB 掩膜：取首通道即可（发布件用纯色区分类别，三通道相同）；影像取均值
        return a
    return a


def to_single_band(a: np.ndarray) -> np.ndarray:
    if a.ndim == 3:
        return a.astype(np.float64).mean(axis=2)
    return a.astype(np.float64)


def label_from_mask(a: np.ndarray) -> np.ndarray:
    """单通道 0..4 直接用；RGB 掩膜按发布件配色还原（黑=海 0、青=油 1、红=混淆 2 等）。"""
    if a.ndim == 2:
        return a.astype(np.int16)
    lut = {(0, 0, 0): 0, (0, 255, 255): 1, (255, 0, 0): 2, (128, 64, 0): 3, (0, 255, 0): 4}
    out = np.zeros(a.shape[:2], dtype=np.int16) - 1
    for color, lab in lut.items():
        m = np.all(a[..., :3] == np.array(color, dtype=a.dtype), axis=-1)
        out[m] = lab
    out[out < 0] = 0
    return out


def iter_patches(arr: np.ndarray, labels: np.ndarray, size: int, stride: int):
    h, w = arr.shape
    for y in range(0, h - size + 1, stride):
        for x in range(0, w - size + 1, stride):
            yield y, x, arr[y:y + size, x:x + size], labels[y:y + size, x:x + size]


def dn_to_db(dn: np.ndarray, bit_depth: int) -> np.ndarray:
    """DN ∝ 10^(σ⁰/10) → σ⁰ = 10·log10(DN)。增益未知，绝对定标缺失，仅相对可比。"""
    floor = 0.5
    return 10.0 * np.log10(np.maximum(dn, floor))


def tex_features(patch: np.ndarray, levels: int = 16) -> dict:
    """纹理特征（v1.1 判据与零分布匹配所需）。

    tex_homog : 四方向 GLCM 同质性均值  sum P(i,j)/(1+|i-j|)
    tex_var   : 局部方差（dB²，由 make_patch_index 调用方在 dB 域传参）
    实现要点：先按分位数把切片量化到 0..levels-1，避免 8-bit 直方图过稀导致 GLCM 全零。
    """
    a = np.asarray(patch, dtype=float)
    if a.size == 0:
        return dict(tex_homog=np.nan, tex_var=np.nan)
    qs = np.quantile(a, np.linspace(0, 1, levels + 1)[1:-1])
    aq = np.digitize(a, qs).astype(np.int64)
    aq = np.clip(aq, 0, levels - 1)
    homog = []
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        if dy == 0:
            p, q = aq[:, :-dx], aq[:, dx:]
        elif dx >= 0:
            p, q = aq[:-dy, :aq.shape[1] - dx] if dx else aq[:-dy, :], \
                   aq[dy:, dx:] if dx else aq[dy:, :]
        else:
            p, q = aq[:-dy, -dx:], aq[dy:, :dx]
        if p.size == 0:
            continue
        m = np.zeros((levels, levels), dtype=float)
        np.add.at(m, (p.ravel(), q.ravel()), 1.0)
        s = m.sum()
        if s <= 0:
            continue
        m /= s
        i, j = np.indices((levels, levels))
        homog.append(float((m / (1.0 + np.abs(i - j))).sum()))
    return dict(tex_homog=float(np.mean(homog)) if homog else np.nan,
                tex_var=float(a.var()))


def cluster_id_from_name(stem: str) -> str:
    """同景多缩放/重复切片的归并。

    发布件的多缩放样本命名相近；保守做法：去掉末尾的缩放/副本后缀。
    若无法判断，则退回 scene_id 本身，并在 stats 中记录"未归并"计数。
    """
    for suffix in ("_zoom2", "_zoom3", "_z2", "_z3", "-2x", "-3x", "_dup"):
        if stem.endswith(suffix):
            return stem[: -len(suffix)]
    return stem


def verify_release(images_dir: str, masks_dir: str) -> pd.DataFrame:
    files = sorted(glob.glob(os.path.join(masks_dir, "*")))
    if not files:
        print(f"[verify] 目录为空: {masks_dir}")
        return pd.DataFrame()
    tot = {k: 0 for k in TABLE1}
    for f in files:
        lab = label_from_mask(read_array(f))
        for k, idx in (("sea", 0), ("oil", 1), ("lookalike", 2), ("ship", 3), ("land", 4)):
            tot[k] += int((lab == idx).sum())
    rows = []
    for k in TABLE1:
        rows.append(dict(cls=k, downloaded=tot[k], published=TABLE1[k],
                         rel_dev=(tot[k] - TABLE1[k]) / TABLE1[k]))
    df = pd.DataFrame(rows)
    ok = df.rel_dev.abs().max() <= TABLE1_TOL
    print(df.to_string(index=False))
    print(f"[verify] {'与 Krestenitis 2019 表 1 一致' if ok else '偏差超限：可能不是同一版本，勿直接进入 W1'}")
    print(f"[verify] 影像数 {len(glob.glob(os.path.join(images_dir, '*')))}，掩膜数 {len(files)}")
    return df


def build(images_dir, masks_dir, scene_meta, wind_var, out, size, stride, verify):
    if verify:
        verify_release(images_dir, masks_dir)

    meta = pd.read_csv(scene_meta) if scene_meta and os.path.exists(scene_meta) else None
    theta_col = "incidence_center" if meta is not None and "incidence_center" in meta.columns else None
    if meta is not None and (wind_var not in meta.columns):
        print(f"[warn] 数据卡无 {wind_var} 列，wind_ms 将写 NaN（Gate 1 将无法判定）")

    files = sorted(glob.glob(os.path.join(images_dir, "*")))
    rows = []
    for f in files:
        stem = os.path.splitext(os.path.basename(f))[0]
        img = to_single_band(read_array(f))
        mpath = None
        for ext in (".png", ".tif", ".tiff", ".npy"):
            cand = os.path.join(masks_dir, stem + ext)
            if os.path.exists(cand):
                mpath = cand
                break
        if mpath is None:
            print(f"[warn] 缺掩膜，跳过 {stem}")
            continue
        lab = label_from_mask(read_array(mpath))
        if lab.shape != img.shape:
            print(f"[warn] 影像与掩膜尺寸不一致，跳过 {stem}: {img.shape} vs {lab.shape}")
            continue

        bit_depth = 8 if img.max() <= 255 else 16
        db = dn_to_db(img, bit_depth)
        top = 2 ** bit_depth - 1
        sat = img >= top * 0.996

        if meta is not None and "scene_id" in meta.columns:
            mrow = meta[meta.scene_id.astype(str) == stem]
            mrow = mrow.iloc[0] if len(mrow) else None
        else:
            mrow = None
        inc = float(mrow[theta_col]) if (mrow is not None and theta_col) else np.nan
        wind = float(mrow[wind_var]) if (mrow is not None and wind_var in meta.columns) else np.nan

        for y, x, ip, lp in iter_patches(img, lab, size, stride):
            pos = lp > 0
            frac = {k: float((lp == i).mean()) for k, i in
                    (("oil", 1), ("lookalike", 2), ("ship", 3), ("land", 4))}
            if frac["oil"] + frac["lookalike"] <= 0:
                continue
            sub_db = db[y:y + size, x:x + size]
            tex = tex_features(sub_db)
            rows.append(dict(
                patch_id=f"{stem}_y{y}_x{x}",
                scene_id=stem,
                scene_cluster_id=cluster_id_from_name(stem),
                label=1 if frac["oil"] >= frac["lookalike"] else 2,
                label_rule="majority_of_positive_pixels",
                sigma0_db=float(db[y:y + size, x:x + size].mean()),
                sigma0_db_sd=float(sub_db.std()),
                tex_homog=tex["tex_homog"],
                tex_var=tex["tex_var"],
                inc_deg=inc,
                wind_ms=wind,
                valid_ratio=float(1.0 - sat[y:y + size, x:x + size].mean()),
                sat_frac=float(sat[y:y + size, x:x + size].mean()),
                frac_oil=frac["oil"], frac_lookalike=frac["lookalike"],
                dn_mean=float(ip.mean()),
                bit_depth=bit_depth,
            ))
    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(out)) or ".", exist_ok=True)
    df.to_csv(out, index=False)
    print(f"[ok] 写出 {len(df)} 个可用切片 → {out}")
    if len(df):
        print(f"[ok] 唯一景簇 {df.scene_cluster_id.nunique()}，"
              f"inc_deg 缺失率 {df.inc_deg.isna().mean():.1%}，"
              f"wind_ms 缺失率 {df.wind_ms.isna().mean():.1%}，"
              f"饱和像元>10% 的切片占比 {(df.sat_frac > 0.1).mean():.1%}")
    return df


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--images", required=True)
    ap.add_argument("--masks", required=True)
    ap.add_argument("--scene-meta", default=None, help="datacard.csv（含 inc_deg 与风场列）")
    ap.add_argument("--wind-var", default="era5_ws_nearest")
    ap.add_argument("--out", default="../data/meta/patch_index.csv")
    ap.add_argument("--size", type=int, default=128)
    ap.add_argument("--stride", type=int, default=128)
    ap.add_argument("--verify-release", action="store_true")
    args = ap.parse_args(argv)
    build(args.images, args.masks, args.scene_meta, args.wind_var, args.out,
          args.size, args.stride, args.verify_release)
    return 0


if __name__ == "__main__":
    sys.exit(main())

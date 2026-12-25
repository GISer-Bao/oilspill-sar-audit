#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""grd_to_patches.py —— 原始 GRD → σ⁰(dB)/θ/标签 的自生成 patch 网格（研究计划 v3 §3.6.1 + §4.10）

做什么
------
把一个 Sentinel-1 IW GRD 产品变成 patch_index.csv 的行：
    patch_id, scene_id, scene_cluster_id, label, sigma0_db, sigma0_db_sd,
    tex_homog, inc_deg, wind_ms, valid_ratio, artifact_flag, lon_center, lat_center, n_obj

关键点
------
1. **自定标**，不用 SNAP：读 measurement GeoTIFF 的 DN（uint16 振幅）+ calibration-sigma.xml
   的幅度 A LUT（sigmaNought 实测约 556—663，是幅度、不是 A²），按 σ⁰ = DN²/A² 逐行插值
   计算，再做（可选）热噪扣除，最后 10log10 → dB。
2. **θ 来自产品几何**：geolocationGrid 的 incidenceAngle 双线性插值到像元，取切片均值。
3. **标签来自 PANGAEA bbox 的地理交集**：不把经纬度硬映射回像元，而是把 patch 从像元
   反算成经纬度矩形，在**地理空间**做矩形相交判定——避免反投影误差。
4. 网格用**米**定义（默认 6400 m 切片 / 3200 m 步长），内部按像素间距换算。

依赖：numpy、rasterio（pip install rasterio）；纹理可选 scikit-image（Anaconda 自带）。

用法
----
  # 冒烟测试：只处理一个产品，最多 40 个切片
  python grd_to_patches.py --zip ..\\data\\raw\\grd\\S1B_IW_GRDH_1SDV_xxx.zip ^
      --meta ..\\data\\refs\\pangaea_980773_meta.tsv ^
      --out ..\\results\\patch_index_demo.csv --limit-patches 40

  # 全量产品
  python grd_to_patches.py --zip ...zip --meta ...tsv --out ..\\results\\patch_index.csv

已知取舍（写进 Methods）
------------------------
· 不做 border noise 去除（SNAP 的 border noise 处理在 GRD v8 上有已知副作用）；
· 热噪扣除按 LUT 线性相减，未做 SNAP 的完整实现；
· sigmoid 归一化不参与任何计算（这是本脚本存在的理由）；
· artifact_flag 用中位数判据：切片 σ⁰ 中位数 < -28 dB，或低于 -28 dB 的像元占比 > 0.6，
  即标 1（对应 SNAP v8 热噪环状伪影整体压低回波的表现）。油膜仅压暗 3—5% 面积，
  中位数不受影响，故不会与油膜混淆。
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import zipfile
import xml.etree.ElementTree as ET

import numpy as np

try:
    import rasterio
    from rasterio.enums import Resampling
except Exception:
    sys.exit("[FATAL] 需要 rasterio：pip install rasterio")

PIX_M = 10.0          # S1 IW GRD 像元间距（约 10 m × 10 m）
DB_FLOOR = -40.0      # dB 下限，防 log(0)
ARTIFACT_DB = -28.0
ARTIFACT_FRAC = 0.20
EARTH_R = 6371000.0


# --------------------------------------------------------------------------- #
# 1. 解压与文件定位
# --------------------------------------------------------------------------- #
def ensure_safe(zip_path, workdir):
    # 直接传 .SAFE 目录：原样返回
    if os.path.isdir(zip_path):
        return zip_path.rstrip("/\\")
    base = os.path.basename(zip_path).replace(".zip", "").replace(".SAFE", "")
    safe = os.path.join(workdir, base + ".SAFE")
    if os.path.isdir(safe):
        return safe
    print(f"[..] 解压 {os.path.basename(zip_path)} → {safe}")
    os.makedirs(workdir, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(workdir)
    if os.path.isdir(safe):
        return safe
    # zip 内可能已经带 .SAFE 层
    for d in os.listdir(workdir):
        p = os.path.join(workdir, d)
        if d.endswith(".SAFE") and os.path.isdir(p):
            return p
    sys.exit(f"[FATAL] 解压后找不到 .SAFE 目录：{workdir}")


def _require_vh(files, where, label):
    """显式极化契约：论文只使用 VH，禁止依赖 -vh- 排在 -vv- 前的字母序巧合。

    实测 measurement / main annotation / calibration LUT / noise LUT 四类文件
    均含 -vh-，此前 sorted()[0] 恰好全落 VH，但换命名或遇 VV-only 产品会静默
    切换到 VV 而论文仍写 VH（案例库「静默错列」）。故显式筛选并断言唯一。
    """
    vh = [f for f in files if "-vh-" in f.lower()]
    if len(vh) != 1:
        sys.exit(f"[FATAL] {where} 中 {label} 的 VH 文件必须唯一，实得 {len(vh)} 个："
                 f"{sorted(files)}；本工作只用 VH 极化，拒绝静默回退到 VV")
    return vh[0]


def find_measurement(safe):
    d = os.path.join(safe, "measurement")
    if not os.path.isdir(d):
        sys.exit(f"[FATAL] 缺少 measurement/：{safe}")
    tifs = [f for f in os.listdir(d) if f.lower().endswith((".tiff", ".tif"))]
    if not tifs:
        sys.exit("[FATAL] measurement/ 里没有 tiff")
    return os.path.join(d, _require_vh(tifs, d, "measurement"))


def find_annotation(safe, kind):
    d = os.path.join(safe, "annotation")
    if kind == "main":
        cand = [f for f in os.listdir(d) if f.endswith(".xml")]
        return os.path.join(d, _require_vh(cand, d, "annotation")) if cand else None
    d2 = os.path.join(d, "calibration")
    if not os.path.isdir(d2):
        return None
    # 实际文件名形如 calibration-s1a-iw-grd-vh-....xml / noise-s1a-...xml，
    # 不含 "calibration-sigma"/"noise-sigma" 字样，故用前缀匹配。
    prefix = "calibration-" if "calibration" in kind else "noise-"
    cand = [f for f in os.listdir(d2) if f.lower().startswith(prefix) and f.endswith(".xml")]
    return os.path.join(d2, _require_vh(cand, d2, prefix)) if cand else None


# --------------------------------------------------------------------------- #
# 2. 标注解析
# --------------------------------------------------------------------------- #
def parse_grid(path):
    """geolocationGrid → 网格化的 (line, pixel, lat, lon, inc)。"""
    root = ET.parse(path).getroot()
    pts = root.findall(".//geolocationGridPoint")
    if not pts:
        sys.exit("[FATAL] annotation 中没有 geolocationGridPoint，无法定位")
    lines, px, lat, lon, inc = [], [], [], [], []
    for p in pts:
        lines.append(int(p.findtext("line")))
        px.append(int(p.findtext("pixel")))
        lat.append(float(p.findtext("latitude")))
        lon.append(float(p.findtext("longitude")))
        # 元素名陷阱：S1 annotation 里写作 incidenceAngle（不是 incidentAngle）。
        # 写错会把整列 θ 静默变成 NaN —— patch_index_demo.csv 里 inc_deg 全空即此故。
        ia = None
        for tag in ("incidenceAngle", "incidentAngle", "incAngle"):
            ia = p.findtext(tag)
            if ia:
                break
        inc.append(float(ia) if ia else np.nan)
    lines, px = np.array(lines), np.array(px)
    lat, lon, inc = np.array(lat), np.array(lon), np.array(inc)
    ul = np.unique(lines)
    up = np.unique(px)
    shape = (len(ul), len(up))
    out = {}
    for name, vec in (("lat", lat), ("lon", lon), ("inc", inc)):
        g = np.full(shape, np.nan)
        li = np.searchsorted(ul, lines)
        pi = np.searchsorted(up, px)
        g[li, pi] = vec
        out[name] = g
    out["lines"], out["pixels"] = ul, up
    if np.all(np.isnan(out["inc"])):
        print("[FAIL] geolocationGridPoint 中没有 incidenceAngle —— θ 将整列为空。")
        print("       已尝试 incidenceAngle / incidentAngle / incAngle；请人工打开")
        print(f"       {os.path.basename(path)} 查 <geolocationGridPoint> 的子元素名。")
    return out


def parse_lut(path, tag):
    """calibration-sigma / noise-sigma → (lines, pixels, values[]) 的线性 LUT 列表。"""
    if not path or not os.path.exists(path):
        return None
    root = ET.parse(path).getroot()
    vecs = []
    for v in root.findall(f".//{tag}"):
        line = int(v.findtext("line"))
        pix = np.array([float(x) for x in v.findtext("pixel").split()])
        vals = v.findtext("sigmaNought") or v.findtext("noiseLut")
        if vals is None:
            continue
        arr = np.array([float(x) for x in vals.split()])
        vecs.append((line, pix, arr))
    return vecs or None


def parse_noise(path):
    """解析 GRD v8 的热噪 LUT。

    为什么单列一个函数
    ------------------
    ESA GRD v8（IPF ≥ 2.9）的噪声 XML **不含** `noiseVector/noiseLut`，
    而是 `noiseRangeVector/noiseRangeLut` + `noiseAzimuthVector/noiseAzimuthLut`。
    早期版本按 `noiseVector` 找，在全部分景上恒返回 None ——
    **脚本里"扣噪"这段从来没执行过，但文档写了"已做热噪相减"**（与静默空列同源）。

    返回 (range_vecs, az_rows)：
      · range_vecs：与标定 LUT 同构（line, pixels, lut），逐行逐列
      · az_rows  ：{line: 标量}，由 azimuth LUT 在其覆盖的 line 区间内平均得到
      · 两者皆 None 表示该产品确实没有噪声信息
    量纲（实测暗尾核对）：noiseRangeLut 是线性 σ⁰ 放大 10⁶ 倍的量，故 σ⁰_noise = range_lut × 1e-6。
    证据：AC3C/BBAA 逐行 P1 暗尾 −28.1—−32.2 dB，与 noiseRangeLut×1e-6（−29.8—−30.8 dB）吻合；
    若按 noiseRangeLut/A² 则得 −25.2—−26.2 dB，高于 P5/P10，不可能是噪声地板。
    noiseAzimuthLut 为**无量纲乘性因子**（实测 1.00—1.14），不是加性项。
    组合（近似）：σ⁰_noise = (range_lut × 1e-6) × az_scalar(line)。
    azimuth LUT 本应在其 range 块内逐线取值，这里在块内取均值；用 `--denoise range`
    与 `range+az` 两版对照评估该近似的差异。
    """
    if not path or not os.path.exists(path):
        return None, None
    root = ET.parse(path).getroot()

    # (1) v8 的 range 向量：结构与标定 LUT 相同
    rvecs = []
    for v in root.findall(".//noiseRangeVector"):
        try:
            line = int(v.findtext("line"))
            pix = np.array([float(x) for x in v.findtext("pixel").split()])
            lut = np.array([float(x) for x in v.findtext("noiseRangeLut").split()])
            rvecs.append((line, pix, lut))
        except (TypeError, ValueError):
            continue

    # (2) v8 的 azimuth 向量：每个块覆盖一段 line 与一段 sample，LUT 逐线
    az_rows = {}
    for v in root.findall(".//noiseAzimuthVector"):
        try:
            l0 = int(v.findtext("firstAzimuthLine"))
            l1 = int(v.findtext("lastAzimuthLine"))
            lut = np.array([float(x) for x in v.findtext("noiseAzimuthLut").split()])
        except (TypeError, ValueError):
            continue
        if lut.size == 0:
            continue
        val = float(lut.mean())
        for ln in range(l0, l1 + 1):
            az_rows[ln] = val

    return (rvecs or None), (az_rows or None)


def lut_rows(vecs, n_rows):
    """把逐向量 LUT 插值到每一行（按需惰性计算）。"""
    lines = np.array([v[0] for v in vecs], dtype=float)
    pix = vecs[0][1]

    def get(r):
        if len(vecs) == 1:
            return vecs[0][2]
        i = np.searchsorted(lines, r)
        i = min(max(i, 1), len(lines) - 1)
        r0, r1 = lines[i - 1], lines[i]
        w = 0.0 if r1 == r0 else (r - r0) / (r1 - r0)
        return (1 - w) * vecs[i - 1][2] + w * vecs[i][2]

    return pix, get


def abs_orbit(scene_id: str) -> str:
    """绝对轨道号：S1A_IW_GRDH_1SDV_<start>_<stop>_025330_02CD9D_AC3C → '025330'.

    同一次过境会被切成多个相邻帧（实测 AC3C/BBAA/B67E 都是 025330、时刻首尾相接）。
    这些帧必须归入同一景簇，否则会被当成独立景参与配对——测出来的是空间位置差，
    而不是天气差（正是 R2″ 的另一种形态）。
    """
    for p in scene_id.replace(".SAFE", "").split("_"):
        if len(p) == 6 and p.isdigit():
            return p
    return scene_id


# --------------------------------------------------------------------------- #
# 3. 主处理
# --------------------------------------------------------------------------- #
def process(args):
    safe = ensure_safe(args.zip, args.workdir)
    scene_id = os.path.basename(safe).replace(".SAFE", "")
    cluster = abs_orbit(scene_id)
    print(f"[OK] 产品 {scene_id}")
    print(f"     景簇（绝对轨道） {cluster}")

    with rasterio.open(find_measurement(safe)) as ds:
        n_rows, n_cols = ds.height, ds.width
        ml = max(1, args.multilook)
        if ml > 1:
            dn = ds.read(1, out_shape=(n_rows // ml, n_cols // ml),
                         resampling=Resampling.average)
            n_rows, n_cols = dn.shape
        else:
            dn = ds.read(1)
    print(f"     尺寸 {n_rows}×{n_cols}（multilook={ml}）")

    grid = parse_grid(find_annotation(safe, "main"))
    cal = parse_lut(find_annotation(safe, "calibration-sigma"), "calibrationVector")
    # 热噪：默认不扣（保持既有行为）；--denoise / --denoise range+az 才启用。
    # 归一化开关：用户侧可能是布尔 --no-denoise，也可能是字符串模式，两者都兼容。
    raw_mode = getattr(args, "denoise", False)
    if raw_mode is True:
        mode = "range"
    elif raw_mode in (False, None, "none", ""):
        mode = "none"
    else:
        mode = str(raw_mode)
    print(f"     热噪扣除模式 {mode}")
    range_vecs, az_rows = (None, None)
    if mode != "none":
        range_vecs, az_rows = parse_noise(find_annotation(safe, "noise-sigma"))
        if range_vecs is None and az_rows is None:
            print("[WARN] 噪声 XML 里未找到 noiseRangeVector / noiseAzimuthVector，"
                  "本景将按**不扣噪**处理——不要把它记成'已扣噪'")
        else:
            print(f"     热噪 LUT：range 向量 {len(range_vecs) if range_vecs else 0} 个，"
                  f"azimuth 覆盖 {len(az_rows) if az_rows else 0} 行")
    if not cal:
        sys.exit("[FATAL] 缺 calibration-sigma.xml，无法定标")

    # 标定 → dB（逐行，避免整幅 float64）
    pix_pos, cal_get = lut_rows(cal, n_rows)
    px_idx = np.arange(n_cols) * ml          # 降采样后的像元位置（原始栅格坐标）
    db = np.empty((n_rows, n_cols), dtype=np.float32)
    npix_n = noi_get = None
    if range_vecs:
        npix_n, noi_get = lut_rows(range_vecs, n_rows)
    sub_diffs = []
    for r in range(n_rows):
        # sigmaNought 是幅度 A（实测约 556—663），定标 σ⁰ = DN²/A²，故分母要 A 的平方。
        a = np.interp(px_idx, pix_pos, cal_get(r * ml))
        a = np.where(a <= 0, np.nan, a)
        a2 = a ** 2
        row = dn[r].astype(np.float32)
        sig = (row ** 2) / a2                # 线性 σ⁰ = DN²/A²
        if mode != "none":
            # noiseRangeLut 为线性 σ⁰ × 1e-6；azimuth LUT 是无量纲乘子
            nz = np.zeros(n_cols, dtype=np.float32)
            if noi_get is not None:
                nz = (np.interp(px_idx, npix_n, noi_get(r * ml)) * 1e-6).astype(np.float32)
            if mode == "range+az" and az_rows is not None:
                az = float(az_rows.get(r * ml, az_rows.get(r, 1.0)))
                nz = nz * az
            before = sig.copy()
            sig = sig - np.maximum(nz, 0)
            ok = np.isfinite(before) & np.isfinite(nz) & (before > 0) & (nz > 0)
            if ok.any() and r % 500 == 0:
                sub_diffs.append(float(np.median(
                    10.0 * np.log10(before[ok]) - 10.0 * np.log10(np.maximum(sig[ok], 1e-12)))))
        with np.errstate(divide="ignore", invalid="ignore"):
            db[r] = np.maximum(10.0 * np.log10(np.maximum(sig, 1e-12)), DB_FLOOR)
        if r % 2000 == 0:
            print(f"     定标 {r}/{n_rows}")
    if mode != "none":
        if sub_diffs:
            print(f"     扣噪影响（抽样行中位数）{np.median(sub_diffs):+.3f} dB，"
                  f"最大 {max(sub_diffs):+.3f} dB  ← 量级异常时改用 range 与 range+az 对照")
        else:
            print("     扣噪未产生可见差异（LUT 可能未命中）")

    # 切片
    step_px = max(8, int(round(args.stride_m / (PIX_M * ml))))
    size_px = max(16, int(round(args.patch_m / (PIX_M * ml))))
    print(f"     patch {size_px}px ({args.patch_m:.0f} m)，步长 {step_px}px ({args.stride_m:.0f} m)")

    objects = load_objects(args.meta, scene_id)
    print(f"     本产品含 {len(objects)} 个已标注油目标")

    wind = load_wind(args.wind_csv, scene_id)
    rows_out = []
    for r0 in range(0, max(1, n_rows - size_px + 1), step_px):
        for c0 in range(0, max(1, n_cols - size_px + 1), step_px):
            blk = db[r0:r0 + size_px, c0:c0 + size_px]
            if blk.size == 0:
                continue
            valid = np.isfinite(blk) & (blk > DB_FLOOR + 0.5)
            vr = float(valid.mean())
            if vr < args.min_valid:
                continue
            vals = blk[valid]
            m_db = float(vals.mean())
            sd_db = float(vals.std())
            med_db = float(np.median(vals))
            # 低分位是"暗斑有多暗"的稳健代理：油膜只占 3—5% 面积时，
            # 均值几乎不动（−7 dB × 3% ≈ −0.1 dB），只有低分位能反映出来。
            p10_db = float(np.percentile(vals, 10))
            p05_db = float(np.percentile(vals, 5))

            # 地理足迹（四个角）
            lons, lats = [], []
            for rr, cc in ((r0, c0), (r0, c0 + size_px), (r0 + size_px, c0 + size_px), (r0 + size_px, c0)):
                la, lo, _ = geo_at(grid, rr * ml, cc * ml, n_rows * ml, n_cols * ml)
                lats.append(la)
                lons.append(lo)
            if any(v is None for v in lats):
                continue
            _, _, inc_c = geo_at(grid, (r0 + size_px // 2) * ml, (c0 + size_px // 2) * ml,
                                 n_rows * ml, n_cols * ml)

            lon_min, lon_max = min(lons), max(lons)
            lat_min, lat_max = min(lats), max(lats)
            n_obj = sum(1 for ob in objects if rect_overlap(ob, lon_min, lon_max, lat_min, lat_max))
            label = 1 if n_obj > 0 else 0

            # 伪影判据改看**中位数**：SNAP v8 的热噪环状伪影会让整片回波压低，
            # 故中位数显著偏低；而油膜只压暗 3—5% 面积，中位数几乎不动。
            # 原规则（>20% 像元 < −28 dB）会把真实的油片误判成伪影。
            #
            # ⚠ 口径耦合：−28 dB 是在**未扣噪**数据上标定的。实测扣噪后暗尾整体下移约
            # 1.9 dB（P5 −29.31 → −30.91），若沿用 −28 dB，artifact 率会从 16% 跳到 37%
            # ——那是把"暗水"当成"伪影"。故门槛随模式可覆盖，且必须与主分析一致。
            art_db = float(getattr(args, "artifact_db", ARTIFACT_DB))
            artifact = int(med_db < art_db or float((vals < art_db).mean()) > 0.6)
            homog = glcm_homog(blk, valid) if args.texture else float("nan")

            rows_out.append({
                "patch_id": f"{scene_id}_r{r0}_c{c0}",
                "scene_id": scene_id,
                "scene_cluster_id": cluster,   # 按绝对轨道归并，不是产品名
                "label": label,
                "sigma0_db": round(m_db, 3),
                "sigma0_db_sd": round(sd_db, 3),
                "sigma0_db_med": round(med_db, 3),
                "sigma0_db_p10": round(p10_db, 3),
                "sigma0_db_p05": round(p05_db, 3),
                "tex_homog": (round(homog, 4) if np.isfinite(homog) else ""),
                "inc_deg": (round(inc_c, 2) if inc_c is not None else ""),
                "wind_ms": ("" if wind is None else round(wind, 3)),
                "valid_ratio": round(vr, 4),
                "artifact_flag": artifact,
                "lon_center": round(float(np.mean(lons)), 4),
                "lat_center": round(float(np.mean(lats)), 4),
                "n_obj": n_obj,
            })
            if args.limit_patches and len(rows_out) >= args.limit_patches:
                break
        if args.limit_patches and len(rows_out) >= args.limit_patches:
            break

    write_csv(rows_out, args.out)
    n_oil = sum(1 for r in rows_out if r["label"] == 1)
    print(f"\n[完成] 切片 {len(rows_out)}（油 {n_oil} / 无油 {len(rows_out)-n_oil}）"
          f" → {args.out}")
    if rows_out:
        s = np.array([r["sigma0_db"] for r in rows_out])
        print(f"       σ⁰ 均值 {s.mean():.2f} dB，标准差 {s.std():.2f} dB，"
              f"范围 {s.min():.1f}—{s.max():.1f} dB")
        print("       若 σ⁰ 落在 -25—-5 dB 量级，说明定标正确；若集中在 0 附近或全为 -40，"
              "检查 calibration 的 sigmaNought 是否被当作振幅读入。")

        # ---- 出口自检：每列是否真的有值（防止"静默空列"再次发生）----
        checks = [("inc_deg", "θ 缺失：查 geolocationGridPoint 的 incidenceAngle 元素名"),
                  ("wind_ms", "风速未匹配：查 scene_id 与 pangaea_scene_wind.csv"),
                  ("tex_homog", "纹理未算：去掉 --no-texture")]
        bad = []
        for key, hint in checks:
            filled = sum(1 for r in rows_out if r.get(key) not in ("", None)) / len(rows_out)
            flag = "OK " if filled > 0.99 else "FAIL"
            print(f"       [{flag}] {key:<10} 非空率 {filled*100:5.1f}%"
                  + ("" if filled > 0.99 else f"  ← {hint}"))
            if filled <= 0.99:
                bad.append(key)
        if bad:
            print(f"       注意：{', '.join(bad)} 不完整时，build_pairs.py 会把这些切片全部过滤掉。")


def geo_at(grid, line, pixel, n_rows, n_cols):
    """在 geolocationGrid 上做双线性插值，返回 (lat, lon, inc)。"""
    ul, up = grid["lines"], grid["pixels"]
    li = np.clip(np.searchsorted(ul, line), 1, len(ul) - 1)
    pi = np.clip(np.searchsorted(up, pixel), 1, len(up) - 1)
    l0, l1 = ul[li - 1], ul[li]
    p0, p1 = up[pi - 1], up[pi]
    wl = 0.0 if l1 == l0 else (line - l0) / (l1 - l0)
    wp = 0.0 if p1 == p0 else (pixel - p0) / (p1 - p0)
    out = []
    for k in ("lat", "lon", "inc"):
        g = grid[k]
        v00, v01 = g[li - 1, pi - 1], g[li - 1, pi]
        v10, v11 = g[li, pi - 1], g[li, pi]
        if np.isnan([v00, v01, v10, v11]).any():
            out.append(None)
            continue
        out.append(float((1 - wl) * (1 - wp) * v00 + (1 - wl) * wp * v01
                         + wl * (1 - wp) * v10 + wl * wp * v11))
    return out[0], out[1], out[2]


def rect_overlap(ob, lon_min, lon_max, lat_min, lat_max):
    return not (ob["lon_max"] < lon_min or ob["lon_min"] > lon_max or
                ob["lat_max"] < lat_min or ob["lat_min"] > lat_max)


def load_objects(meta_path, scene_id):
    """从 PANGAEA 元数据表取出该产品的油目标 bbox（地理坐标）。"""
    if not meta_path or not os.path.exists(meta_path):
        print("[WARN] 无元数据表，所有切片将标为无油")
        return []
    with open(meta_path, "r", encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    hi = None
    for i, ln in enumerate(lines):
        if "Sentinel_ID" in ln and "obj_ul_lat" in ln:
            hi = i
            break
    if hi is None:
        print("[WARN] 元数据表表头不符，标签置空")
        return []
    head = [h.strip() for h in lines[hi].split("\t")]
    # PANGAEA 列名形如 "ID (Sentinel_ID)"/"Latitude (obj_ul_lat)"，
    # 按括号内的语义名匹配，兼容有无前缀（如 "ID "）。
    def col(semantic):
        for j, h in enumerate(head):
            if h == semantic or h.endswith("(" + semantic + ")"):
                return j
        return None
    ix = {k: col(k) for k in ["Sentinel_ID", "Latitude (obj_ul_lat)",
                              "Latitude (obj_br_lat)", "Longitude (obj_ul_lon)",
                              "Longitude (obj_br_lon)"]}
    # 坐标列的语义名在括号内是 obj_ul_lat 等
    ix["Latitude (obj_ul_lat)"] = col("obj_ul_lat")
    ix["Latitude (obj_br_lat)"] = col("obj_br_lat")
    ix["Longitude (obj_ul_lon)"] = col("obj_ul_lon")
    ix["Longitude (obj_br_lon)"] = col("obj_br_lon")
    if any(v is None for v in ix.values()):
        print("[WARN] 缺 obj 坐标列，标签置空")
        return []
    objs = []
    for ln in lines[hi + 1:]:
        p = ln.split("\t")
        if len(p) < len(head):
            continue
        sids = p[ix["Sentinel_ID"]].replace(",", ";").split(";")
        if scene_id not in [s.strip().replace(".SAFE", "") for s in sids]:
            continue
        try:
            la = [float(p[ix["Latitude (obj_ul_lat)"]]), float(p[ix["Latitude (obj_br_lat)"]])]
            lo = [float(p[ix["Longitude (obj_ul_lon)"]]), float(p[ix["Longitude (obj_br_lon)"]])]
        except ValueError:
            continue
        objs.append({"lat_min": min(la), "lat_max": max(la),
                     "lon_min": min(lo), "lon_max": max(lo)})
    return objs


def load_wind(path, scene_id):
    if not path or not os.path.exists(path):
        return None
    with open(path, "r", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r.get("scene_id", "").replace(".SAFE", "") == scene_id:
                try:
                    return float(r["wind_ms"])
                except (KeyError, ValueError):
                    return None
    return None


def glcm_homog(blk, valid):
    try:
        from skimage.feature import graycomatrix, graycoprops  # noqa: PLC0415
    except Exception:
        return float("nan")
    sub = blk[::8, ::8]                      # 降采样加速
    if sub.size < 64:
        return float("nan")
    lo, hi = np.nanpercentile(sub, [1, 99])
    if not np.isfinite(lo) or hi <= lo:
        return float("nan")
    q = np.clip((sub - lo) / (hi - lo) * 31, 0, 31).astype(np.uint8)
    g = graycomatrix(q, distances=[1], angles=[0, np.pi / 4, np.pi / 2], levels=32,
                     symmetric=True, normed=True)
    return float(graycoprops(g, "homogeneity").mean())


def write_csv(rows, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    cols = ["patch_id", "scene_id", "scene_cluster_id", "label", "sigma0_db",
            "sigma0_db_sd", "sigma0_db_med", "sigma0_db_p10", "sigma0_db_p05",
            "tex_homog", "inc_deg", "wind_ms", "valid_ratio",
            "artifact_flag", "lon_center", "lat_center", "n_obj"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def main():
    ap = argparse.ArgumentParser(description="GRD → σ⁰/θ/标签 的自生成 patch 索引")
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--zip", required=True, help="S1 GRD 的 .zip（或已解压的 .SAFE 路径）")
    ap.add_argument("--workdir", default=os.path.join(here, "..", "data", "raw", "grd_safe"))
    ap.add_argument("--meta", default=os.path.join(here, "..", "data", "refs", "pangaea_980773_meta.tsv"))
    ap.add_argument("--wind-csv", default=os.path.join(here, "..", "results", "pangaea_scene_wind.csv"))
    ap.add_argument("--out", default=os.path.join(here, "..", "results", "patch_index.csv"))
    ap.add_argument("--patch-m", type=float, default=6400.0, help="切片边长（米，默认 6400）")
    ap.add_argument("--stride-m", type=float, default=3200.0, help="步长（米，默认 3200）")
    ap.add_argument("--multilook", type=int, default=2, help="多视因子（1=原生 10 m，2=约 20 m）")
    ap.add_argument("--min-valid", type=float, default=0.95)
    # 纹理默认开启：build_pairs.py 的 texture_matched 零分布强依赖 tex_homog，
    # 默认关闭会造成"静默缺列"，故改为默认开、提供 --no-texture 手动关。
    ap.add_argument("--no-texture", dest="texture", action="store_false",
                    help="不计算 GLCM 同质性（默认计算）")
    ap.set_defaults(texture=True)
    # 热噪扣除：**默认关闭**。原因：ESA GRD v8 的噪声 XML 用 noiseRangeVector +
    # noiseAzimuthVector，早期按 noiseVector 解析恒为 None → "扣噪"从未真正执行，
    # 而文档却写了"已相减"（与静默空列同源的静默空操作）。
    # 现在提供显式模式：none（默认，与既有结果一致）/ range / range+az。
    ap.add_argument("--denoise", dest="denoise", nargs="?", const="range", default="none",
                    choices=["none", "range", "range+az"],
                    help="热噪扣除模式：none（默认）/ range（只用 range LUT）/ range+az（加 azimuth LUT）")
    ap.add_argument("--no-denoise", dest="denoise", action="store_const", const="none",
                    help="等价于 --denoise none（保留旧参数名以兼容既有命令）")
    # 伪影门槛：默认 −28 dB（在未扣噪数据上标定）。扣噪后暗尾整体下移，
    # 若沿用同一门槛会把"暗水"判成"伪影"——换模式时必须同步换门槛。
    ap.add_argument("--artifact-db", type=float, default=ARTIFACT_DB,
                    help=f"伪影判据的 σ⁰ 中位数门槛（默认 {ARTIFACT_DB} dB）。"
                         f"实测扣噪后暗尾下移约 1.9 dB，用 range 模式时建议取 "
                         f"{ARTIFACT_DB - 1.9:.1f}")
    ap.add_argument("--limit-patches", type=int, default=0)
    args = ap.parse_args()

    if os.path.isdir(args.zip):
        args.zip = args.zip.rstrip("/\\")
    elif not os.path.exists(args.zip):
        sys.exit(f"[FATAL] 找不到输入：{args.zip}")
    process(args)


if __name__ == "__main__":
    main()

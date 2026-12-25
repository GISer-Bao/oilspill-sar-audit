# data/ —— 什么在这里，什么不在这里

本目录对应论文 v3 1.45（*Sea-State Conditioning Cannot Be Tested on a Low-Wind-Label SAR Oil-Spill Archive: Bounds from Labels and Physics*）的数据契约。

## 已随仓库分发（可直接复算）

| 路径 | 内容 | 用途 |
|---|---|---|
| `refs/pangaea_980773_meta.tsv` | PANGAEA 980773 元数据 5,515 行（3,225 油对象 + 2,290 无油块） | 块级风普查、Fig.5 PASCAL-VOC 油膜框 |
| `refs/pangaea_980773_README.pdf` | 数据集官方说明 | CC-BY-4.0 与字段定义依据 |
| `refs/Oil_Stats_manual_windows_16bits_800x600.csv` | Cantarell 67 列特征表（385 行，分号分隔） | §IV 跨区域分带普查与 24 图级回归点 |

元数据三层单位与论文 §II 一致：*block* = 一个 640×640 标注瓦片；*object* = 一个带边界框的独立油膜；*patch* = 本工作 6.4 km 标称地距网格单元。412 条记录（284 油对象记录 + 128 无油块）列出两个产品，因为瓦片跨相邻帧；剔除后 3,527 个评估块（1,365 含油、2,162 无油）与 2,941 个对象。块级风普查覆盖 3,650 块（含 123 个跨帧剔除的无油块）。

## 未随仓库分发（体积原因，给出获取方式）

| 数据 | 体积 | 获取方式 |
|---|---|---|
| Sentinel-1 IW GRD（VV+VH），1,063 产品 / 409 次独立过境 | ≈1.9 TB | Copernicus Data Space Ecosystem（https://dataspace.copernicus.eu），按 `results/tables/pangaea_scenes.csv` 的产品名逐个检索；`src/grd_fetch.py` 支持断点续传。论文只使用 VH 通道 |
| Cantarell 发布包 | 429 MB | Zenodo doi:10.5281/zenodo.22728926（论文 [8]，v0.2.1；仅作下载出处，本仓库只需其 67 列特征表，已在 `refs/`） |
| ERA5 10 m 风 | — | Copernicus Climate Data Store / Open-Meteo Archive API；论文 [12]（Hersbach et al. 2020），0.25° 格点在块中心采样；所有格点风值已物化在 `results/tables/block_wind.csv` |

## 复现所需的"最小影像集"

若只想复算论文全部数字，**不需要任何影像**——所有界都由 `results/tables/` 里的派生表算出。

若要重跑切块与定标（`src/grd_to_patches.py`），需要以下 16 帧（13 次独立过境；论文 §III-C 的 154 油片 / 62,552 无油片来自这一工作子集，非按风分层抽样）：

```
results/tables/patch_index/ 的文件名即为产品名
```

若要**重出 Fig.5**（`src/make_fig_imagery_1.32.py`），还需要对应 SAFE 产品自带的 `preview/quick-look.png`（未定标幅度快视图，ESA 逐产品独立拉伸，不可横向比较）与 `preview/map-overlay.kml`（`gx:LatLonQuad` 四角，用于经纬刻度重采样）；三帧为：

1. `20191015T035216_20191015T035241_029464_035A19_207B`（0.41 m s⁻¹，n_oil = 27，Δσ⁰ = +0.90 dB）
2. `20190104T155638_20190104T155703_025330_02CD9D_AC3C`（4.13 m s⁻¹，n_oil = 4，Δσ⁰ = −4.24 dB）
3. `20190324T035850_20190324T035915_015491_01D05D_576D`（17.03 m s⁻¹，n_oil = 0，Δσ⁰ = undefined）

Fig.5 的 PNG/PDF 已随 `results/figures/` 发布，与论文 `figures_1.44/fig5.*` 逐字节一致；其定标对比度可由 `results/tables/panel_contrast.json` 离线复算。

## Open-Meteo 风值缓存（已剔除）

62 个 Open-Meteo 原始响应 JSON（136.6 MB）**不随仓库分发**：论文全部数字的重算不经过缓存，风值已物化在 `results/tables/block_wind.csv`。`results/cache/om_manifest.json` 给出这 62 个请求的格点清单、日期范围与 SHA1 标签，重抓是确定性的（同格点同日期 → 同响应），**重抓需联网**；离线复算风值不需要缓存。

## 许可

- PANGAEA 980773：CC-BY-4.0（引用见论文 [1]）
- Cantarell：Zenodo 记录所列许可（论文 [8]）
- 本仓库代码：MIT；文字与图：CC-BY-4.0

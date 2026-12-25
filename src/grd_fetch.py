#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""grd_fetch.py —— 按 Sentinel_ID 从 Copernicus Data Space 下载原始 GRD（研究计划 v3 §3.6.1）

为什么需要这一步
----------------
PANGAEA 的 jpg 是 `I_N = 255/(1+exp(-(I-β)/α))` 的逐产品 sigmoid 拉伸（ESSD §2.1），
绝对 σ⁰ 丢失且跨景不可比。要算 1 dB / 0.5 dB 判据，必须回到原始 GRD 自己定标。
数据集明确支持"自行预处理"：元数据表给了 Sentinel_ID 与四角经纬度。

前置
----
1. 注册 Copernicus Data Space Ecosystem 账号（免费）：https://dataspace.copernicus.eu
2. 装依赖：pip install requests
3. 设环境变量（PowerShell）：
     $env:CDSE_USER = "你的邮箱"
     $env:CDSE_PASS = "你的密码"

用法
----
  # 列出将要下载的产品（不下载）
  python grd_fetch.py --scenes ..\\results\\pangaea_scenes.csv --limit 5 --dry-run

  # 真下载前 5 景到 data/raw/grd/
  python grd_fetch.py --scenes ..\\results\\pangaea_scenes.csv --limit 5

  # 按显式清单下载（每行一个 Sentinel_ID）
  python grd_fetch.py --ids ids.txt --outdir ..\\data\\raw\\grd

注意
----
· 单景 S1 IW GRD 约 0.8—1.5 GB。**先跑 --limit 3~5 验证管线**，别一次拉全量。
· 已完成的 .zip（>100 MB）会跳过；**未完成的 .part 走 HTTP Range 续传**（1.12 起真正支持，
  旧版注释"断点续传"属于误称：没有 Range 头，断流会清零重下）。
· 若返回 401：账号或密码错；403：token 已过期（批量下载耗时长时每景自动刷新）或未在网页端接受条款。
· token 在每景开始时重新获取：实测批量下载 2 景耗时约 50 分钟，单 token 到第三景已失效返回 403。
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time

TOKEN_URL = ("https://identity.dataspace.copernicus.eu/auth/realms/CDSE/"
             "protocol/openid-connect/token")
SEARCH_URL = "https://catalogue.dataspace.copernicus.eu/odata/v1/Products"
DOWNLOAD_URL = "https://download.dataspace.copernicus.eu/odata/v1/Products({pid})/$value"
MIN_OK_BYTES = 100 * 1024 * 1024      # 小于此视为未下载完


def get_token(user: str, pwd: str) -> str:
    import requests
    # CDSE 认证偶发 400 invalid_grant（实测同一凭据重试即 200），加有限重试
    last = None
    for attempt in range(1, 4):
        r = requests.post(TOKEN_URL, data={
            "client_id": "cdse-public",
            "grant_type": "password",
            "username": user,
            "password": pwd,
        }, timeout=60)
        if r.status_code == 200:
            return r.json()["access_token"]
        last = r
        if attempt < 3:
            time.sleep(2)
    sys.exit(f"[FATAL] 取 token 失败 {last.status_code}（重试 3 次）：{last.text[:300]}")


def normalise(name: str) -> str:
    """统一补上 .SAFE 后缀——CDSE 目录里产品名带 .SAFE，去掉会查不到。
    清单若来自 revisit_pairs.csv（scene_a/b 不带 .SAFE），不补会让落盘文件名变成
    `<base>.zip`，与既有 `<base>.SAFE.zip` 不一致，导致已下载产品被重复下载。"""
    s = name.strip().rstrip("/")
    return s if s.endswith(".SAFE") else s + ".SAFE"


def find_product_id(token: str, name: str):
    import requests
    H = {"Authorization": f"Bearer {token}"}
    # 兼容清单里可能不带 .SAFE 的情况，逐个变体尝试（带 .SAFE 优先）
    candidates = [name]
    candidates.append(name[:-5] if name.endswith(".SAFE") else name + ".SAFE")
    seen = set()
    for cand in candidates:
        if cand in seen or not cand:
            continue
        seen.add(cand)
        r = requests.get(SEARCH_URL, params={
            "$filter": f"Name eq '{cand}'",
            "$select": "Id,Name,ContentLength,Online",
        }, headers=H, timeout=60)
        if r.status_code != 200:
            print(f"  [WARN] 查询失败 {r.status_code}：{r.text[:200]}")
            continue
        vals = r.json().get("value", [])
        if vals:
            v = vals[0]
            return v["Id"], int(v.get("ContentLength") or 0)
    return None, 0


def download(token: str, pid: str, dst: str):
    """流式下载，支持 HTTP Range 断点续传。

    1.12 修正：旧版**没有** Range 头，所谓"断点续传"其实是"跳过已完成的 .zip"；
       一旦断流，重跑会把 .part 清零重下（4 个 .part 曾因此从 400 MiB 反复归零）。
       现在：取 .part 现有字节数 → `Range: bytes=<n>-` → 206 时以 `ab` 追加；
       若服务端回 200（不支持 Range），则告警并从头重下。
    """
    import requests
    url = DOWNLOAD_URL.format(pid=pid)
    tmp = dst + ".part"
    have = os.path.getsize(tmp) if os.path.exists(tmp) else 0
    headers = {"Authorization": f"Bearer {token}"}
    if have > 0:
        headers["Range"] = f"bytes={have}-"

    with requests.get(url, headers=headers, stream=True, timeout=300) as r:
        if r.status_code == 416:
            size = os.path.getsize(tmp) if os.path.exists(tmp) else 0
            print(f"  [WARN] 416：.part（{size/2**30:.2f} GB）不短于远端或与远端不一致，"
                  f"删除后下次从 0 重下")
            try:
                os.remove(tmp)
            except OSError:
                pass
            return False
        if r.status_code == 206:
            total = 0
            cr = r.headers.get("Content-Range", "")
            tail = cr.rsplit("/", 1)
            if len(tail) == 2 and tail[1].isdigit():
                total = int(tail[1])
            mode, done = "ab", have
            print(f"  [RESUME] 从 {have/2**30:.2f} GB 续传"
                  + (f"（总 {total/2**30:.2f} GB）" if total else ""))
        elif r.status_code == 200:
            total = int(r.headers.get("Content-Length") or 0)
            mode, done = "wb", 0
            if have > 0:
                print("  [WARN] 服务端未按 Range 返回（200），从头重下")
        else:
            print(f"  [FAIL] {r.status_code}：{r.text[:200]}")
            return False

        with open(tmp, mode) as f:
            for chunk in r.iter_content(chunk_size=8 * 1024 * 1024):
                if not chunk:
                    continue
                f.write(chunk)
                done += len(chunk)
                if total and done % (256 * 1024 * 1024) < 8 * 1024 * 1024:
                    print(f"    ... {done/2**30:.2f}/{total/2**30:.2f} GB")

    size = os.path.getsize(tmp)
    if total and size != total:
        print(f"  [FAIL] 大小不符：{size} != {total}；保留 .part 以便下次续传")
        return False
    os.replace(tmp, dst)
    return True


def read_ids(args):
    ids = []
    if args.ids and os.path.exists(args.ids):
        with open(args.ids, "r", encoding="utf-8-sig") as f:
            ids = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
    elif args.scenes and os.path.exists(args.scenes):
        with open(args.scenes, "r", encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                sid = r.get("sentinel_id", "")
                # 一个块可能对应多个产品（跨景拼接），这里只取第一个
                sid = sid.split(";")[0].strip()
                if sid:
                    ids.append(sid)
    return ids


def main():
    ap = argparse.ArgumentParser(description="按 Sentinel_ID 下载原始 GRD")
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--scenes", default=os.path.join(here, "..", "results", "pangaea_scenes.csv"))
    ap.add_argument("--ids", default=None, help="每行一个 Sentinel_ID 的文本文件")
    ap.add_argument("--outdir", default=os.path.join(here, "..", "data", "raw", "grd"))
    ap.add_argument("--limit", type=int, default=5, help="最多下载景数（默认 5，先验证管线）")
    ap.add_argument("--dry-run", action="store_true", help="只查询与打印，不下载")
    args = ap.parse_args()

    ids = read_ids(args)
    if not ids:
        sys.exit("[FATAL] 没有拿到任何 Sentinel_ID，检查 --scenes / --ids")

    # 去重并保留顺序
    seen, uniq = set(), []
    for i in ids:
        n = normalise(i)
        if n not in seen:
            seen.add(n)
            uniq.append(n)
    print(f"[OK] 清单内 {len(ids)} 条，去重后 {len(uniq)} 个产品；本次处理前 {args.limit} 个")
    os.makedirs(args.outdir, exist_ok=True)

    user, pwd = os.environ.get("CDSE_USER"), os.environ.get("CDSE_PASS")
    if not user or not pwd:
        sys.exit("[FATAL] 未设置 CDSE_USER / CDSE_PASS 环境变量（见文件头）")
    ok = skip = fail = 0
    for i, name in enumerate(uniq[:args.limit], 1):
        dst = os.path.join(args.outdir, name + ".zip")
        print(f"[{i}/{min(args.limit, len(uniq))}] {name}")
        if os.path.exists(dst) and os.path.getsize(dst) > MIN_OK_BYTES:
            print(f"  跳过（已存在 {os.path.getsize(dst)/2**30:.2f} GB）")
            skip += 1
            continue
        # 每景开始时重新取 token：批量下载耗时长（实测 2 景约 50 分钟），
        # 单个 token 到第三景已过期，查询会返回 403。
        token = get_token(user, pwd)
        pid, size = find_product_id(token, name)
        if args.dry_run:
            if pid:
                print(f"  [dry-run] 产品 UUID={pid} 预计 {size/2**30:.2f} GB")
            else:
                print("  [dry-run] [MISS] 目录中找不到该产品（检查产品名）")
            continue
        if not pid:
            print("  [FAIL] 目录中找不到该产品")
            fail += 1
            continue
        if download(token, pid, dst):
            print(f"  OK {os.path.getsize(dst)/2**30:.2f} GB → {dst}")
            ok += 1
        else:
            fail += 1
        time.sleep(2)

    if not args.dry_run:
        print(f"\n[完成] 成功 {ok}，跳过 {skip}，失败 {fail}；目录 {args.outdir}")
        print("下一步：python grd_to_patches.py --zip <某个 .zip> --scene <product名>")


if __name__ == "__main__":
    main()

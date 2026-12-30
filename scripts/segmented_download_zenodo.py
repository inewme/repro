"""Zenodo 分段并行下载器（8 连接聚合提速，单流实测 17KB/s、4 连接 ~49KB/s）。

- 分块 64MB，每块独立断点续传（part 文件累加，断线安全）
- 完成后按 Zenodo 记录的 sha256 校验并拼接为最终文件
用法: python segmented_download_zenodo.py <record_api_url> <outfile> <workdir>
"""
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
import urllib.request

URL_API = "https://zenodo.org/api/records/13883177"
OUT = r"D:\code\bioinformatics\repro\data\raw\Sun2024_spatial\reprogramming.h5ad"
WORK = r"D:\code\bioinformatics\repro\data\raw\Sun2024_spatial\parts"
N_WORKERS = 8
CHUNK = 64 * 1024 * 1024

os.makedirs(WORK, exist_ok=True)

rec = json.load(urllib.request.urlopen(URL_API))
f = next(x for x in rec["files"] if x["key"] == "reprogramming.h5ad")
TOTAL = f["size"]
CHECKSUM = f["checksum"]  # "md5:..." or "sha256:..."
algo, expect_hex = CHECKSUM.split(":", 1)
print(f"total={TOTAL} bytes, checksum={CHECKSUM}", flush=True)

URL = f"{URL_API}/files/reprogramming.h5ad/content"
N_CHUNKS = (TOTAL + CHUNK - 1) // CHUNK
print(f"chunks={N_CHUNKS} x 64MB", flush=True)


def dl_range(start: int, end: int, dest: str):
    """下载 [start,end] 到 dest（追加模式，断线续传由外层控制）。"""
    cmd = ["curl.exe", "-s", "-L", "--max-time", "1800", "-r", f"{start}-{end}",
           "-o", dest, URL]
    return subprocess.run(cmd).returncode


def worker(idx: int):
    while True:
        mine = [c for c in range(N_CHUNKS) if c % N_WORKERS == idx
                and not os.path.exists(rf"{WORK}\c{c:03d}.done")]
        if not mine:
            return
        c = mine[0]
        cs, ce = c * CHUNK, min((c + 1) * CHUNK, TOTAL) - 1
        need = ce - cs + 1
        part = rf"{WORK}\c{c:03d}.part"
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have >= need:
            open(rf"{WORK}\c{c:03d}.done", "w").close()
            continue
        tmp = rf"{WORK}\t{c:03d}.tmp"
        rc = dl_range(cs + have, ce, tmp)
        got = os.path.getsize(tmp) if os.path.exists(tmp) else 0
        if got:
            with open(part, "ab") as fo, open(tmp, "rb") as fi:
                while True:
                    b = fi.read(1 << 20)
                    if not b:
                        break
                    fo.write(b)
            os.remove(tmp)
        if os.path.getsize(part) >= need:
            open(rf"{WORK}\c{c:03d}.done", "w").close()


def progress():
    while True:
        time.sleep(60)
        done = sum(os.path.getsize(rf"{WORK}\{f2}") for f2 in os.listdir(WORK)
                   if f2.endswith(".part"))
        nd = len([f2 for f2 in os.listdir(WORK) if f2.endswith(".done")])
        # chunk0/1 复用旧单流文件前缀
        legacy = os.path.getsize(OUT) if os.path.exists(OUT) else 0
        legacy_covered = min(legacy, 2 * CHUNK)
        total_have = done + legacy_covered
        rate = (total_have - progress.last) / 60 / 1024
        progress.last = total_have
        print(f"{total_have/1e6:.0f}/{TOTAL/1e6:.0f} MB ({100*total_have/TOTAL:.1f}%) "
              f"chunks_done={nd} rate={rate:.1f} KB/s", flush=True)


progress.last = 0
threads = [threading.Thread(target=worker, args=(i,), daemon=True)
           for i in range(N_WORKERS)]
pt = threading.Thread(target=progress, daemon=True)
pt.start()
for t in threads:
    t.start()
for t in threads:
    t.join()
print("all chunks done, merging...", flush=True)

# 拼接：旧文件前缀(2*CHUNK) + c002..cN（旧单流文件须已覆盖前 2 块）
legacy = os.path.getsize(OUT) if os.path.exists(OUT) else 0
assert legacy >= min(2 * CHUNK, TOTAL), \
    f"旧文件前缀不足: {legacy} < {2 * CHUNK}，需先把 c000/c001 纳入合并"
with open(OUT, "r+b" if os.path.exists(OUT) else "wb") as fo:
    fo.truncate(min(2 * CHUNK, TOTAL))
    fo.seek(min(2 * CHUNK, TOTAL))
    for c in range(2, N_CHUNKS):
        with open(rf"{WORK}\c{c:03d}.part", "rb") as fi:
            while True:
                b = fi.read(1 << 22)
                if not b:
                    break
                fo.write(b)
print(f"merged size={os.path.getsize(OUT)}", flush=True)

h = hashlib.new(algo)
with open(OUT, "rb") as fi:
    for b in iter(lambda: fi.read(1 << 22), b""):
        h.update(b)
got_hex = h.hexdigest()
print(f"{algo}: {got_hex}", flush=True)
print("VERIFY OK" if got_hex == expect_hex else "VERIFY MISMATCH", flush=True)
if got_hex == expect_hex:
    for f2 in os.listdir(WORK):
        os.remove(os.path.join(WORK, f2))
    print("cleaned parts", flush=True)

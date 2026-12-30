"""figshare 大文件下载（Playwright + 官方 Chromium，标准浏览器 TLS 指纹）。

背景：AWS WAF 对 ndownloader 路径按 TLS 指纹判定——Electron(内嵌浏览器)被拒、
curl 收 202 challenge(需 JS)。Playwright 的 Chromium 是标准浏览器指纹，
可直接过 WAF 并原生下载到磁盘。

用法: python dl_figshare_pw.py
输出: D:\code\bioinformatics\repro\data\raw\perturbseq_rejuvenation.h5ad
"""
import os
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

URL = "https://figshare.com/ndownloader/files/60428597"
OUT = Path(r"D:\code\bioinformatics\repro\data\raw\perturbseq_rejuvenation.h5ad")
DLDIR = OUT.parent


def main():
    part = DLDIR / "60428597.crdownload"
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        ctx = browser.new_context(accept_downloads=True,
                                  user_agent=("Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
                                              "AppleWebKit/537.36 (KHTML, like Gecko) "
                                              "Chrome/142.0.0.0 Safari/537.36"))
        page = ctx.new_page()
        # 先访问文章页拿 WAF clearance cookie
        page.goto("https://figshare.com/articles/dataset/_/30898748/2",
                  wait_until="domcontentloaded", timeout=120000)
        page.wait_for_timeout(5000)
        print("article page:", page.title()[:60])

        with page.expect_download(timeout=1200000) as dl_info:
            try:
                page.goto(URL, wait_until="domcontentloaded", timeout=60000)
            except Exception as e:  # 下载触发时导航可能中断，忽略
                print(f"goto note: {e}")
        dl = dl_info.value
        print("download started:", dl.suggested_filename)
        dl.save_as(str(OUT))  # 立即落盘到目标（ctx.close 会清临时 artifacts）
        size = os.path.getsize(OUT)
        print(f"saved {size} bytes -> {OUT}")
        ctx.close()
        browser.close()
    if size < 1_300_000_000:
        OUT.unlink()
        sys.exit(f"incomplete: {size}")
    print(f"OK: {size} bytes")


if __name__ == "__main__":
    main()

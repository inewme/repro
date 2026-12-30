# 断点续传循环下载器
# 用法: powershell -File dl_resume.ps1 -Url <url> -Out <path> -ExpectedSize <bytes>
# 每轮失败后自动续传，直到达到期望大小
param(
    [Parameter(Mandatory=$true)][string]$Url,
    [Parameter(Mandatory=$true)][string]$Out,
    [Parameter(Mandatory=$true)][long]$ExpectedSize,
    [int]$MaxRounds = 2000
)
$dir = Split-Path $Out -Parent
if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Force -Path $dir | Out-Null }
for ($i = 1; $i -le $MaxRounds; $i++) {
    $size = 0
    if (Test-Path $Out) { $size = (Get-Item $Out).Length }
    if ($size -ge $ExpectedSize) { Write-Output "DONE $size"; exit 0 }
    Write-Output ("round {0}: {1}/{2} bytes" -f $i, $size, $ExpectedSize)
    curl.exe --ssl-no-revoke -L -C - --retry 3 --retry-delay 2 --connect-timeout 30 --speed-time 60 --speed-limit 1000 -o $Out $Url 2>$null
}
$size = 0; if (Test-Path $Out) { $size = (Get-Item $Out).Length }
Write-Output "EXIT size=$size expected=$ExpectedSize"
exit 1

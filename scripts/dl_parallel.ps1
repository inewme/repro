# 并行分块下载器（NCBI 按连接限速，多连接并行可显著提速）
# 用法: powershell -ExecutionPolicy Bypass -File dl_parallel.ps1 -Url <url> -Out <path> -ExpectedSize <bytes> [-Chunks 12]
param(
    [Parameter(Mandatory=$true)][string]$Url,
    [Parameter(Mandatory=$true)][string]$Out,
    [Parameter(Mandatory=$true)][long]$ExpectedSize,
    [int]$Chunks = 12
)
$ErrorActionPreference = "Continue"
$partDir = "$Out.parts"
New-Item -ItemType Directory -Force -Path $partDir | Out-Null

$chunkSize = [long][math]::Ceiling($ExpectedSize / $Chunks)
$jobs = @()

function Get-ChunkRange($idx) {
    $start = $idx * $chunkSize
    $end = [math]::Min(($idx + 1) * $chunkSize - 1, $ExpectedSize - 1)
    if ($start -gt $end) { return $null }
    return @($start, $end)
}

for ($i = 0; $i -lt $Chunks; $i++) {
    $r = Get-ChunkRange $i
    if ($null -eq $r) { continue }
    $chunkPath = Join-Path $partDir ("chunk_{0:d3}" -f $i)
    $start = $r[0]; $end = $r[1]
    $jobs += Start-Job -ScriptBlock {
        param($url, $chunkPath, $start, $end)
        $need = $end - $start + 1
        for ($try = 1; $try -le 500; $try++) {
            $have = 0
            if (Test-Path $chunkPath) { $have = (Get-Item $chunkPath).Length }
            if ($have -ge $need) { exit 0 }
            $rs = $start + $have
            curl.exe --ssl-no-revoke -s -f -L --connect-timeout 30 --speed-time 120 --speed-limit 300 -r "$rs-$end" -o "$chunkPath.tmp" $url 2>$null
            if ((Test-Path "$chunkPath.tmp") -and ((Get-Item "$chunkPath.tmp").Length -gt 0)) {
                $tmpBytes = [System.IO.File]::ReadAllBytes("$chunkPath.tmp")
                $fs = [System.IO.File]::Open($chunkPath, 'Append')
                $fs.Write($tmpBytes, 0, $tmpBytes.Length)
                $fs.Close()
                Remove-Item "$chunkPath.tmp" -Force -ErrorAction SilentlyContinue
            } else { Start-Sleep 2 }
        }
        exit 1
    } -ArgumentList $Url, $chunkPath, $start, $end
}

Write-Output "started $($jobs.Count) chunk jobs"
Wait-Job $jobs -Timeout 36000 | Out-Null
$failed = ($jobs | Where-Object { $_.State -ne 'Completed' }).Count
if ($failed -gt 0) { Write-Output "FAILED_CHUNKS $failed"; exit 1 }

# 合并
$outStream = [System.IO.File]::Create($Out)
foreach ($i in 0..($Chunks - 1)) {
    $chunkPath = Join-Path $partDir ("chunk_{0:d3}" -f $i)
    if (-not (Test-Path $chunkPath)) { continue }
    $inStream = [System.IO.File]::OpenRead($chunkPath)
    $inStream.CopyTo($outStream)
    $inStream.Close()
}
$outStream.Close()
$final = (Get-Item $Out).Length
if ($final -eq $ExpectedSize) {
    Remove-Item $partDir -Recurse -Force
    Write-Output "DONE $final"
    exit 0
} else {
    Write-Output "SIZE_MISMATCH got=$final want=$ExpectedSize"
    exit 1
}

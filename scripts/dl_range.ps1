# Fixed-range resume downloader (PS5-safe, ASCII comments only).
# Downloads byte range [st,en] of url into <dir>\<tag>, resuming on repeat runs.
param([string]$url, [long]$st, [long]$en, [string]$dir, [string]$tag)
$part = Join-Path $dir $tag
$tmp = Join-Path $dir ($tag + ".tmp")
$want = $en - $st + 1
for ($k = 0; $k -lt 300; $k++) {
    $cur = 0
    if (Test-Path $part) { $cur = (Get-Item $part).Length }
    if ($cur -ge $want) { exit 0 }
    curl.exe -sfS --ssl-revoke-best-effort --max-time 600 -r "$($st+$cur)-$en" -o $tmp $url
    if ((Test-Path $tmp) -and ((Get-Item $tmp).Length -gt 0)) {
        $len = (Get-Item $tmp).Length
        $head = [IO.File]::ReadAllBytes($tmp)[0..([Math]::Min(99, $len - 1))]
        $s = [Text.Encoding]::ASCII.GetString($head)
        if ($s.TrimStart() -match "^(<\?xml|<!DOCTYPE|<html|\{)") {
            Remove-Item $tmp -Force
            Start-Sleep 10
            continue
        }
        $bytes = [IO.File]::ReadAllBytes($tmp)
        $fs = [IO.File]::Open($part, [IO.FileMode]::Append)
        $fs.Write($bytes, 0, $bytes.Length)
        $fs.Close()
        Remove-Item $tmp -Force
    } else {
        Start-Sleep 5
    }
}
$cur = 0
if (Test-Path $part) { $cur = (Get-Item $part).Length }
if ($cur -ge $want) { exit 0 } else { exit 1 }

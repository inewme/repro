# Resume downloader for a whole file (PS5-safe, ASCII comments only).
# Loop: request remaining bytes from server and append to output.
param([string]$url, [string]$out)
for ($k = 0; $k -lt 100; $k++) {
    $cur = 0
    if (Test-Path $out) { $cur = (Get-Item $out).Length }
    $r = curl.exe -sfSI --ssl-revoke-best-effort --max-time 60 $url | Select-String -Pattern "^content-length: (\d+)"
    if ($r) {
        $total = [long]$r.Matches[0].Groups[1].Value
        if ($cur -ge $total) { break }
        curl.exe -sfS --ssl-revoke-best-effort --max-time 900 -r "$cur-" -o "$out.tmp" $url
        if ((Test-Path "$out.tmp") -and ((Get-Item "$out.tmp").Length -gt 0)) {
            $len = (Get-Item "$out.tmp").Length
            $head = [IO.File]::ReadAllBytes("$out.tmp")[0..([Math]::Min(99, $len - 1))]
            $s = [Text.Encoding]::ASCII.GetString($head)
            if ($s.TrimStart() -match "^(<\?xml|<!DOCTYPE|<html|\{)") {
                Remove-Item "$out.tmp" -Force
                Start-Sleep 10
                continue
            }
            $bytes = [IO.File]::ReadAllBytes("$out.tmp")
            $fs = [IO.File]::Open($out, [IO.FileMode]::Append)
            $fs.Write($bytes, 0, $bytes.Length)
            $fs.Close()
            Remove-Item "$out.tmp" -Force
        }
    } else {
        Start-Sleep 3
    }
}
exit 0

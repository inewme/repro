# 批量下载 GSE153562 肾脏+脑 dge 文件（老年段，用于 A 轴）
$files = @(
    "GSM4647174_OneYearBrain_1_dge.txt.gz","GSM4647175_OneYearBrain_2_dge.txt.gz",
    "GSM4647176_OneYearBrain_3_dge.txt.gz","GSM4647177_EighteenMonthsBrain_1_dge.txt.gz",
    "GSM4647178_TwoYearsBrain_1_dge.txt.gz","GSM4647179_TwoYearsBrain_2_dge.txt.gz",
    "GSM4647180_TwoYearsBrain_3_dge.txt.gz","GSM4647226_OneYearKidney_1_dge.txt.gz",
    "GSM4647227_OneYearKidney_2_dge.txt.gz","GSM4647228_EighteenMonthsKidney_1_dge.txt.gz",
    "GSM4647229_TwoYearsKidney_3_dge.txt.gz","GSM4647230_TwoYearsKidney_4_dge.txt.gz",
    "GSM6731158_TwoYearsBrain_4_dge.txt.gz","GSM6731159_TwoYearsBrain_5_dge.txt.gz",
    "GSM6731160_TwoYearsBrain_6_dge.txt.gz","GSM6731161_TwoYearsBrain_7_dge.txt.gz",
    "GSM6731162_TwoYearsBrain_8_dge.txt.gz","GSM6731174_TwoYearsKidney_5_dge.txt.gz",
    "GSM6731175_TwoYearsKidney_6_dge.txt.gz"
)
$dir = "D:\code\bioinformatics\repro\data\raw\GSE153562"
if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Force -Path $dir | Out-Null }
$repo = "https://ftp.ncbi.nlm.nih.gov/geo/samples"

foreach ($f in $files) {
    $gsm = ($f -split "_")[0]
    $gsmGroup = $gsm.Substring(0, $gsm.Length - 3) + "nnn"
    $url = "$repo/$gsmGroup/$gsm/suppl/$f"
    $out = Join-Path $dir $f
    for ($i = 1; $i -le 100; $i++) {
        curl.exe --ssl-no-revoke -L -C - --connect-timeout 30 --speed-time 60 --speed-limit 1000 -o $out $url 2>$null
        if ($LASTEXITCODE -eq 0) { Write-Output "OK $f $((Get-Item $out).Length)"; break }
        Write-Output "retry $i $f (exit $LASTEXITCODE)"
        Start-Sleep 2
    }
}
Write-Output "ALL_DONE"

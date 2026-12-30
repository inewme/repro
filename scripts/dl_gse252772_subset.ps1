# GSE252772 snRNA 子集下载（10x MTX 格式，无需 Seurat）
# 选样：每个年龄×性别尽量覆盖，共 8 个 matrix（~2.4GB）
#   E16.5×1, newborn×1, 3w×2, 12w×2, 52w×1, 92w×1
$files = @(
    "GSE252772_20220130-E16_5F_matrix.mtx.gz","GSE252772_20220130-E16_5F_barcodes.tsv.gz","GSE252772_20220130-E16_5F_features.tsv.gz",
    "GSE252772_20210125-NMK0M_matrix.mtx.gz","GSE252772_20210125-NMK0M_barcodes.tsv.gz","GSE252772_20210125-NMK0M_features.tsv.gz",
    "GSE252772_20201201-NMK3M_matrix.mtx.gz","GSE252772_20201201-NMK3M_barcodes.tsv.gz","GSE252772_20201201-NMK3M_features.tsv.gz",
    "GSE252772_20210419-NMK3F_matrix.mtx.gz","GSE252772_20210419-NMK3F_barcodes.tsv.gz","GSE252772_20210419-NMK3F_features.tsv.gz",
    "GSE252772_20210423-NMK12M1_matrix.mtx.gz","GSE252772_20210423-NMK12M1_barcodes.tsv.gz","GSE252772_20210423-NMK12M1_features.tsv.gz",
    "GSE252772_20210423-NMK12F1_matrix.mtx.gz","GSE252772_20210423-NMK12F1_barcodes.tsv.gz","GSE252772_20210423-NMK12F1_features.tsv.gz",
    "GSE252772_20201213-NMK52F_matrix.mtx.gz","GSE252772_20201213-NMK52F_barcodes.tsv.gz","GSE252772_20201213-NMK52F_features.tsv.gz",
    "GSE252772_20210907-NMK92M1_matrix.mtx.gz","GSE252772_20210907-NMK92M1_barcodes.tsv.gz","GSE252772_20210907-NMK92M1_features.tsv.gz"
)
$dir = "D:\code\bioinformatics\repro\data\raw\GSE252772"
if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Force -Path $dir | Out-Null }
$repo = "https://ftp.ncbi.nlm.nih.gov/geo/samples"

foreach ($f in $files) {
    $gsmAcc = "GSE252772"  # 补充文件挂在 series 目录
    $url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252772/suppl/$f"
    $out = Join-Path $dir $f
    for ($i = 1; $i -le 100; $i++) {
        curl.exe --ssl-no-revoke -L -C - --connect-timeout 30 --speed-time 90 --speed-limit 300 -o $out $url 2>$null
        if ($LASTEXITCODE -eq 0) { Write-Output "OK $f $((Get-Item $out).Length)"; break }
        Write-Output "retry $i $f (exit $LASTEXITCODE)"
        Start-Sleep 2
    }
}
Write-Output "ALL_DONE"

# Module-5 download queue orchestrator (ASCII comments only, PS5-safe).
# Runs remaining downloads sequentially (max 1 NCBI connection for small
# files) to avoid NCBI per-host throttling. All targets support resume.
# Queue:
#   1. GSE201710 IMR90 xlsx          6.5MB  (small, needed for script 20)
#   2. GSE144600 plusDox.h5          ~6.8MB (small)
#   3. GSE167665 RAW.tar finish      11.4MB total
#   4. GSE144600 minusDox.h5 finish  8.4MB total
#   5. GSE171993 h5 finish           ~120MB total
param()
$base = "https://ftp.ncbi.nlm.nih.gov/geo"
$raw = "D:\code\bioinformatics\repro\data\raw"
$scripts = "D:\code\bioinformatics\repro\scripts"

# 1. IMR90 xlsx
& "$scripts\dl_file.ps1" -url "$base/series/GSE201nnn/GSE201710/suppl/GSE201710_IMR90_OSK_TPM_merge.xlsx" -out "$raw\GSE201710\GSE201710_IMR90_OSK_TPM_merge.xlsx"
Write-Output "queue: imr90 xlsx done $((Get-Item "$raw\GSE201710\GSE201710_IMR90_OSK_TPM_merge.xlsx" -ErrorAction SilentlyContinue).Length)"

# 2. GSE144600 plusDox
& "$scripts\dl_file.ps1" -url "$base/series/GSE144nnn/GSE144600/suppl/GSE144600_liver4F_SC_plusDox_filtered_feature_bc_matrix.h5" -out "$raw\GSE144600\plusDox.h5"
Write-Output "queue: plusDox done $((Get-Item "$raw\GSE144600\plusDox.h5" -ErrorAction SilentlyContinue).Length)"

# 3. GSE167665 tar (resume from current size)
& "$scripts\dl_file.ps1" -url "$base/series/GSE167nnn/GSE167665/suppl/GSE167665_RAW.tar" -out "$raw\GSE167665\GSE167665_RAW.tar"
Write-Output "queue: gse167665 tar $((Get-Item "$raw\GSE167665\GSE167665_RAW.tar").Length)"

# 4. GSE144600 minusDox (resume)
& "$scripts\dl_file.ps1" -url "$base/series/GSE144nnn/GSE144600/suppl/GSE144600_liver4F_SC_minusDox_filtered_feature_bc_matrix.h5" -out "$raw\GSE144600\minusDox.h5"
Write-Output "queue: minusDox $((Get-Item "$raw\GSE144600\minusDox.h5").Length)"

# 5. GSE171993 h5 (resume, 115MB) then metadata
& "$scripts\dl_file.ps1" -url "$base/series/GSE171nnn/GSE171993/suppl/GSE171993_filtered_feature_bc_matrix.h5" -out "$raw\GSE171993\filtered_feature_bc_matrix.h5"
Write-Output "queue: gse171993 h5 $((Get-Item "$raw\GSE171993\filtered_feature_bc_matrix.h5").Length)"
& "$scripts\dl_file.ps1" -url "$base/series/GSE171nnn/GSE171993/suppl/GSE171993_metadata.csv.gz" -out "$raw\GSE171993\GSE171993_metadata.csv.gz"
Write-Output "queue: gse171993 metadata $((Get-Item "$raw\GSE171993\GSE171993_metadata.csv.gz" -ErrorAction SilentlyContinue).Length)"
Write-Output "queue: ALL DONE"

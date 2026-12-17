# Phase 0 Batch B (Fast NCBI WWW Gateway Edition): Core Single-Cell & CosMx Spatial Cohorts
$ErrorActionPreference = "Stop"
$repoRoot = "C:\omics_data_repos"
$manifestPath = "c:\Users\guoch\OneDrive\01-研究\2026-40 MDS sweet\00_docs\download_manifest_batchB.csv"

function Download-Fast {
    param([string]$Url, [string]$Dest, [int]$MaxAttempts = 12)
    $expected = -1L
    try {
        $req = [System.Net.HttpWebRequest]::Create($Url)
        $req.Method = "HEAD"
        $req.Timeout = 15000
        $resp = $req.GetResponse()
        $expected = $resp.ContentLength
        $resp.Close()
    } catch { }

    if ((Test-Path $Dest) -and ($expected -gt 0) -and ((Get-Item $Dest).Length -eq $expected)) {
        Write-Output "[SKIP-OK] $(Split-Path $Dest -Leaf) ($([Math]::Round($expected/1MB,2)) MB)"
        return
    }
    if ((Test-Path $Dest) -and ($expected -gt 0) -and ((Get-Item $Dest).Length -gt $expected)) {
        Remove-Item $Dest -Force
    }
    for ($a = 1; $a -le $MaxAttempts; $a++) {
        $cur = if (Test-Path $Dest) { (Get-Item $Dest).Length } else { 0 }
        Write-Output ("[DOWN a={0}/{1}] {2} (cur={3:N2} / exp={4:N2} MB)" -f $a, $MaxAttempts, (Split-Path $Dest -Leaf), ($cur/1MB), ($expected/1MB))
        & curl.exe -fL --silent --show-error --connect-timeout 20 --speed-limit 20000 --speed-time 30 -C - -o $Dest $Url
        $rc = $LASTEXITCODE
        $now = if (Test-Path $Dest) { (Get-Item $Dest).Length } else { 0 }
        if ($rc -eq 0 -and ($expected -le 0 -or $now -eq $expected)) {
            Write-Output ("[DONE] {0} ({1:N2} MB)" -f (Split-Path $Dest -Leaf), ($now/1MB))
            return
        }
        Start-Sleep -Seconds 2
    }
    throw "Failed after $MaxAttempts attempts: $Url"
}

$items = @(
    @{g="GSE291004"; sub="非测序数据"; fname="GSE291004_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291004/matrix/GSE291004_series_matrix.txt.gz"},
    @{g="GSE291004"; sub="测序数据"; fname="GSE291004_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE291004&format=file"},

    @{g="GSE249131"; sub="非测序数据"; fname="GSE249131_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE249nnn/GSE249131/matrix/GSE249131_series_matrix.txt.gz"},
    @{g="GSE249131"; sub="非测序数据"; fname="GSE249131_PBMCmetaData.csv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE249131&format=file&file=GSE249131_PBMCmetaData.csv.gz"},
    @{g="GSE249131"; sub="测序数据"; fname="GSE249131_PBMCcount.RData.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE249131&format=file&file=GSE249131_PBMCcount.RData.gz"},

    @{g="GSE299795"; sub="非测序数据"; fname="GSE299795_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE299nnn/GSE299795/matrix/GSE299795_series_matrix.txt.gz"},
    @{g="GSE299795"; sub="测序数据"; fname="GSE299795_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE299795&format=file"},

    @{g="GSE216548"; sub="非测序数据"; fname="GSE216548_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216548/matrix/GSE216548_series_matrix.txt.gz"},
    @{g="GSE216548"; sub="测序数据"; fname="GSE216548_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE216548&format=file"},

    @{g="GSE272816"; sub="非测序数据"; fname="GSE272816_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272816/matrix/GSE272816_series_matrix.txt.gz"},
    @{g="GSE272816"; sub="测序数据"; fname="GSE272816_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE272816&format=file"},

    @{g="GSE297091"; sub="非测序数据"; fname="GSE297091_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297091/matrix/GSE297091_series_matrix.txt.gz"},
    @{g="GSE297091"; sub="测序数据"; fname="GSE297091_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE297091&format=file"}
)

$records = @()
foreach ($it in $items) {
    $dir = Join-Path (Join-Path $repoRoot $it.g) $it.sub
    if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Path $dir -Force | Out-Null }
    $dest = Join-Path $dir $it.fname
    Download-Fast -Url $it.url -Dest $dest
    $fi = Get-Item $dest
    $hash = (Get-FileHash -Path $dest -Algorithm SHA256).Hash
    $records += [PSCustomObject]@{
        GSE = $it.g; Subdir = $it.sub; Filename = $it.fname; Path = $dest
        SizeMB = [Math]::Round($fi.Length / 1MB, 3); SHA256 = $hash; URL = $it.url
        Timestamp = (Get-Date -Format "yyyy-MM-dd HH:mm:ss")
    }
}
$records | Export-Csv -Path $manifestPath -NoTypeInformation -Encoding UTF8
Write-Output "=== BATCH B ALL $($records.Count) FILES COMPLETE ==="

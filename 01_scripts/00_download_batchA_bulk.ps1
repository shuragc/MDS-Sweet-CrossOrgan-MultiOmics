# Phase 0 Batch A (Fast NCBI WWW Gateway Edition): All remaining Tier 1 bulk + GSE196052 scRNA CSVs
$ErrorActionPreference = "Stop"
$repoRoot = "C:\omics_data_repos"
$manifestPath = "c:\Users\guoch\OneDrive\01-研究\2026-40 MDS sweet\00_docs\download_manifest_batchA.csv"

function Download-Fast {
    param([string]$Url, [string]$Dest, [int]$MaxAttempts = 8)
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
    @{g="GSE245639"; sub="测序数据"; fname="GSE245639_gene_reads.tsv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE245639&format=file&file=GSE245639_gene_reads.tsv.gz"},
    @{g="GSE245639"; sub="测序数据"; fname="GSE245639_gene_tpm.tsv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE245639&format=file&file=GSE245639_gene_tpm.tsv.gz"},
    @{g="GSE245639"; sub="非测序数据"; fname="GSE245639_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245639/matrix/GSE245639_series_matrix.txt.gz"},

    @{g="GSE298908"; sub="测序数据"; fname="GSE298908_counts_ddsHTSseq_NN_PG_SS.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE298908&format=file&file=GSE298908_counts_ddsHTSseq_NN_PG_SS.txt.gz"},
    @{g="GSE298908"; sub="非测序数据"; fname="GSE298908_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298908/matrix/GSE298908_series_matrix.txt.gz"},

    @{g="GSE190335"; sub="测序数据"; fname="GSE190335_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190335/matrix/GSE190335_series_matrix.txt.gz"},

    @{g="GSE255248"; sub="测序数据"; fname="GSE255248_RAW.tar"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE255248&format=file"},
    @{g="GSE255248"; sub="非测序数据"; fname="GSE255248_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255248/matrix/GSE255248_series_matrix.txt.gz"},

    @{g="GSE160268"; sub="测序数据"; fname="GSE160268_DESeq_CD14dep.matrix.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE160268&format=file&file=GSE160268_DESeq_CD14dep.matrix.txt.gz"},
    @{g="GSE160268"; sub="测序数据"; fname="GSE160268_DESeq_CD14plus.matrix.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE160268&format=file&file=GSE160268_DESeq_CD14plus.matrix.txt.gz"},
    @{g="GSE160268"; sub="测序数据"; fname="GSE160268_DESeq_neu.matrix.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE160268&format=file&file=GSE160268_DESeq_neu.matrix.txt.gz"},
    @{g="GSE160268"; sub="测序数据"; fname="GSE160268_DESeq_wholeblood.matrix.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE160268&format=file&file=GSE160268_DESeq_wholeblood.matrix.txt.gz"},
    @{g="GSE160268"; sub="非测序数据"; fname="GSE160268_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE160nnn/GSE160268/matrix/GSE160268_series_matrix.txt.gz"},

    @{g="GSE272578"; sub="测序数据"; fname="GSE272578_count_matrix_HSCPs.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE272578&format=file&file=GSE272578_count_matrix_HSCPs.txt.gz"},
    @{g="GSE272578"; sub="测序数据"; fname="GSE272578_count_matrix_monocytes.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE272578&format=file&file=GSE272578_count_matrix_monocytes.txt.gz"},
    @{g="GSE272578"; sub="非测序数据"; fname="GSE272578_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272578/matrix/GSE272578_series_matrix.txt.gz"},

    @{g="GSE295539"; sub="测序数据"; fname="GSE295539_raw_counts_GEO.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE295539&format=file&file=GSE295539_raw_counts_GEO.txt.gz"},
    @{g="GSE295539"; sub="测序数据"; fname="GSE295539_processed_TMM_counts_GEO.txt.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE295539&format=file&file=GSE295539_processed_TMM_counts_GEO.txt.gz"},
    @{g="GSE295539"; sub="非测序数据"; fname="GSE295539_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295539/matrix/GSE295539_series_matrix.txt.gz"},

    @{g="GSE238153"; sub="测序数据"; fname="GSE238153_ProcessedCountMatrix_STAR_Rsubread.csv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE238153&format=file&file=GSE238153_ProcessedCountMatrix_STAR_Rsubread.csv.gz"},
    @{g="GSE238153"; sub="非测序数据"; fname="GSE238153_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE238nnn/GSE238153/matrix/GSE238153_series_matrix.txt.gz"},

    @{g="GSE196052"; sub="测序数据"; fname="GSE196052_dataTPMbulk.csv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE196052&format=file&file=GSE196052_dataTPMbulk.csv.gz"},
    @{g="GSE196052"; sub="非测序数据"; fname="GSE196052_series_matrix.txt.gz"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196052/matrix/GSE196052_series_matrix.txt.gz"},
    @{g="GSE196052"; sub="测序数据"; fname="GSE196052_dataCount_BM.csv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE196052&format=file&file=GSE196052_dataCount_BM.csv.gz"},
    @{g="GSE196052"; sub="测序数据"; fname="GSE196052_dataCount_CD34.csv.gz"; url="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE196052&format=file&file=GSE196052_dataCount_CD34.csv.gz"}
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
Write-Output "=== BATCH A ALL $($records.Count) FILES COMPLETE ==="

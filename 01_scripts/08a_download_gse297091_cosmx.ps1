$ErrorActionPreference = "Continue"
$root = "C:\omics_data_repos\GSE297091"
$seq  = Join-Path $root "测序数据"
$meta = Join-Path $root "非测序数据"
New-Item -ItemType Directory -Force -Path $seq, $meta | Out-Null

$downloads = @(
  @{ name="GSM8983566_Skin_fov_sample_metadata.csv.gz"; dst=$meta; minBytes=500 },
  @{ name="GSM8983566_Skin_fov_positions_file.csv.gz";  dst=$meta; minBytes=300 },
  @{ name="GSM8983566_Skin_metadata_file.csv.gz";       dst=$meta; minBytes=2500000 },
  @{ name="GSM8983566_Skin_exprMat_file.csv.gz";        dst=$seq;  minBytes=4000000 },
  @{ name="GSM8983566_Skin-polygons.csv.gz";            dst=$seq;  minBytes=12000000 }
)

foreach ($d in $downloads) {
  $out = Join-Path $d.dst $d.name
  if ((Test-Path $out) -and ((Get-Item $out).Length -ge $d.minBytes)) {
    Write-Output "[SKIP] $($d.name) already complete ($((Get-Item $out).Length) bytes)"
    continue
  }
  $urls = @(
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8983nnn/GSM8983566/suppl/$($d.name)",
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSM8983566&format=file&file=$([uri]::EscapeDataString($d.name))"
  )
  $ok = $false
  for ($attempt = 1; $attempt -le 20; $attempt++) {
    $u = $urls[($attempt - 1) % $urls.Count]
    Write-Output "[Attempt $attempt] $($d.name) <- $u"
    & curl.exe -fL --http1.1 -C - --connect-timeout 15 --speed-limit 20000 --speed-time 15 -o $out $u
    if ($LASTEXITCODE -eq 0 -and (Test-Path $out) -and ((Get-Item $out).Length -ge $d.minBytes)) {
      Write-Output "[OK] $($d.name) complete ($((Get-Item $out).Length) bytes)"
      $ok = $true
      break
    }
    Start-Sleep -Seconds 2
  }
  if (-not $ok) {
    Write-Output "[WARN] Failed to finish $($d.name)"
  }
}

$soft = Join-Path $meta "GSE297091_series_metadata.txt"
if (-not (Test-Path $soft) -or (Get-Item $soft).Length -lt 500) {
  & curl.exe -sL --connect-timeout 15 "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297091&targ=all&form=text&view=quick" -o $soft
}

Get-ChildItem $root -Recurse -File | Select-Object Name, Length | Format-Table -AutoSize

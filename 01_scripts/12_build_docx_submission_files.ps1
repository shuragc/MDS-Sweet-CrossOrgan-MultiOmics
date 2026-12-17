# =============================================================================
# Phase 12: Build Publication-Grade Haematologica Word Documents (.docx)
#   - 01_Manuscript_Haematologica.docx (standard submission copy; NO EndNote)
#   - 02_Cover_Letter_Haematologica.docx
# Uses Pandoc + Microsoft Word COM styling ensuring:
#   - Clean Times New Roman academic formatting, 1-inch margins, 1.5 spacing
#   - Running header (<=50 chars) & page numbering
#   - Soft pale blue-grey table headers (#E8EEF5) with DARK text (#111827)
#   - STRICTLY ZERO hidden text and ZERO white text
# =============================================================================

$ErrorActionPreference = "Stop"
$subRoot = "C:\Users\guoch\OneDrive\01-研究\2026-40 Sweet-like inflammatory endotype in MDS\05_haematologica_submission"
$pandoc  = "C:\Program Files\RStudio\resources\app\bin\quarto\bin\tools\pandoc.exe"

$msMd   = Join-Path $subRoot "01_Manuscript_Haematologica.md"
$msDocx = Join-Path $subRoot "01_Manuscript_Haematologica.docx"
$clMd   = Join-Path $subRoot "02_Cover_Letter_Haematologica.md"
$clDocx = Join-Path $subRoot "02_Cover_Letter_Haematologica.docx"

Write-Output "=== Converting Markdown -> DOCX via Pandoc ==="
& $pandoc $msMd -f markdown+superscript+subscript+pipe_tables -t docx -o $msDocx
if ($LASTEXITCODE -ne 0) { throw "Pandoc failed on Manuscript" }
& $pandoc $clMd -f markdown+superscript+subscript -t docx -o $clDocx
if ($LASTEXITCODE -ne 0) { throw "Pandoc failed on Cover Letter" }

Write-Output "=== Applying Publication-Grade Haematologica Styling via Word COM ==="
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0

function Format-Docx {
    param([string]$Path, [bool]$IsManuscript)
    $doc = $word.Documents.Open($Path)
    try {
        # 1-inch margins
        $doc.PageSetup.TopMargin    = 72
        $doc.PageSetup.BottomMargin = 72
        $doc.PageSetup.LeftMargin   = 72
        $doc.PageSetup.RightMargin  = 72

        # Base font & color across entire body (strictly dark #111827 = RGB(17,24,39) = 2562065 in BGR)
        $darkColor = 17 + (24 * 256) + (39 * 65536)
        $navyColor = 30 + (58 * 256) + (95 * 65536)
        $tintFill  = 232 + (238 * 256) + (245 * 65536) # #E8EEF5
        $altFill   = 248 + (250 * 256) + (252 * 65536) # #F8FAFC

        $doc.Content.Font.Name   = "Times New Roman"
        $doc.Content.Font.Size   = 11
        $doc.Content.Font.Color  = $darkColor
        $doc.Content.Font.Hidden = 0

        foreach ($p in $doc.Paragraphs) {
            $txt = $p.Range.Text.Trim()
            $p.Range.Font.Hidden = 0
            $sty = $p.Style.NameLocal

            if ($sty -like "Heading 1*" -or $sty -like "Title*" -or $sty -like "*标题 1*") {
                $p.Range.Font.Name  = "Arial"
                $p.Range.Font.Size  = $(if ($IsManuscript) { 14 } else { 13 })
                $p.Range.Font.Bold  = 1
                $p.Range.Font.Color = $navyColor
                $p.Format.SpaceBefore = 6
                $p.Format.SpaceAfter  = 10
                $p.Format.LineSpacingRule = 0
            } elseif ($sty -like "Heading 2*" -or $sty -like "*标题 2*") {
                $p.Range.Font.Name  = "Arial"
                $p.Range.Font.Size  = 12
                $p.Range.Font.Bold  = 1
                $p.Range.Font.Color = $navyColor
                $p.Format.SpaceBefore = 12
                $p.Format.SpaceAfter  = 6
                $p.Format.KeepWithNext = $true
                if ($IsManuscript -and ($txt -in @("Abstract","Introduction","References","Tables","Figure Legends"))) {
                    $p.Format.PageBreakBefore = $true
                }
            } elseif ($sty -like "Heading 3*" -or $sty -like "*标题 3*") {
                $p.Range.Font.Name  = "Arial"
                $p.Range.Font.Size  = 11
                $p.Range.Font.Bold  = 1
                $p.Range.Font.Color = $darkColor
                $p.Format.SpaceBefore = 10
                $p.Format.SpaceAfter  = 4
                $p.Format.KeepWithNext = $true
            } else {
                $p.Range.Font.Name  = "Times New Roman"
                $p.Range.Font.Size  = 11
                $p.Range.Font.Color = $darkColor
                if ($IsManuscript) {
                    $p.Format.LineSpacingRule = 1 # 1.5 lines
                    $p.Format.SpaceAfter = 6
                } else {
                    $p.Format.LineSpacingRule = 0 # single
                    $p.Format.SpaceAfter = 6
                }
            }
        }

        # Style tables cleanly (ZERO white text — dark text on soft pale tint!)
        foreach ($tbl in $doc.Tables) {
            $tbl.AllowAutoFit = $true
            $tbl.Range.Font.Name   = "Arial"
            $tbl.Range.Font.Size   = 9
            $tbl.Range.Font.Color  = $darkColor
            $tbl.Range.Font.Hidden = 0
            $tbl.Range.ParagraphFormat.LineSpacingRule = 0
            $tbl.Range.ParagraphFormat.SpaceAfter = 2
            $tbl.Range.ParagraphFormat.SpaceBefore = 2

            $tbl.Borders.InsideLineStyle  = 1
            $tbl.Borders.OutsideLineStyle = 1
            $tbl.Borders.InsideColor      = 203 + (213 * 256) + (225 * 65536) # #CBD5E1
            $tbl.Borders.OutsideColor     = 71 + (85 * 256) + (105 * 65536)   # #475569

            for ($r = 1; $r -le $tbl.Rows.Count; $r++) {
                $row = $tbl.Rows.Item($r)
                if ($r -eq 1) {
                    $row.HeadingFormat = -1
                    $row.Range.Font.Bold = 1
                    $row.Range.Font.Color = $darkColor
                    $row.Shading.BackgroundPatternColor = $tintFill
                } elseif ($r % 2 -eq 0) {
                    $row.Shading.BackgroundPatternColor = $altFill
                }
            }
        }

        # Running header & page numbers for Manuscript
        if ($IsManuscript) {
            $sec = $doc.Sections.Item(1)
            $sec.PageSetup.DifferentFirstPageHeaderFooter = -1
            $hdr = $sec.Headers.Item(1).Range
            $hdr.Text = "Sweet-like inflammatory endotype in MDS"
            $hdr.Font.Name  = "Arial"
            $hdr.Font.Size  = 9
            $hdr.Font.Italic = 1
            $hdr.Font.Color = $darkColor
            $hdr.ParagraphFormat.Alignment = 2 # right

            $ftr = $sec.Footers.Item(1)
            $ftr.PageNumbers.Add(2, $true) | Out-Null
            $ftr.Range.Font.Name  = "Arial"
            $ftr.Range.Font.Size  = 9
            $ftr.Range.Font.Color = $darkColor
        }

        $doc.Save()
        Write-Output "  Styled successfully: $Path"
    } finally {
        $doc.Close()
    }
}

try {
    Format-Docx -Path $msDocx -IsManuscript $true
    Format-Docx -Path $clDocx -IsManuscript $false
} finally {
    $word.Quit()
    [System.Runtime.Interopservices.Marshal]::ReleaseComObject($word) | Out-Null
}
Write-Output "=== WORD SUBMISSION FILES COMPLETE! ==="

param(
    [string]$Docx = 'main.docx',
    [string]$Pdf = ''
)
# Opens a COPY of the Word version in WPS Office (invisible, read-only), prints the page count and the
# word count that WPS shows in its status bar, and optionally exports a PDF for a look at the layout.
# Run from the paper\ folder:  & ([ScriptBlock]::Create((Get-Content -Raw .\check_docx_wps.ps1 -Encoding UTF8))) -Pdf ..\build\out\check_wps.pdf
$ErrorActionPreference = 'Stop'
$src = (Resolve-Path -LiteralPath $Docx).Path
$copy = Join-Path $env:TEMP ('seu_check_' + [System.IO.Path]::GetFileName($src))
Copy-Item -LiteralPath $src -Destination $copy -Force
$app = New-Object -ComObject KWPS.Application
# an instance that already shows documents belongs to the user: it is neither hidden nor closed here
$own = ($app.Documents.Count -eq 0)
if ($own) { $app.Visible = $false }
try {
    $doc = $app.Documents.Open($copy, $false, $true)
    $words = $doc.ComputeStatistics(0, $true)
    $inMath = 0
    for ($i = 1; $i -le $doc.OMaths.Count; $i++) { $inMath += $doc.OMaths.Item($i).Range.ComputeStatistics(0) }
    "pages: $($doc.ComputeStatistics(2))"
    "word count shown by WPS (footnote included): $words"
    "  of which inside formulas: $inMath (WPS counts every symbol of a formula)"
    "  text without formulas: $($words - $inMath)   (journal limit: 8000)"
    if ($Pdf) {
        $out = [System.IO.Path]::GetFullPath((Join-Path (Get-Location).Path $Pdf))
        if (Test-Path -LiteralPath $out) { Remove-Item -LiteralPath $out -Force }
        $doc.ExportAsFixedFormat($out, 17)
        "exported $out"
    }
    $doc.Close(0)
}
finally {
    if ($own -and $app.Documents.Count -eq 0) { $app.Quit() }
    [void][System.Runtime.InteropServices.Marshal]::ReleaseComObject($app)
    Remove-Item -LiteralPath $copy -Force -ErrorAction SilentlyContinue
}

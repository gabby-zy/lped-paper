# Reads the statistics stored in a .docx (docProps/app.xml) and counts the text of the document parts with and without formulas.
param([string]$Docx = 'C:\Users\AMD\Desktop\paper\build\lit\seu_format.docx')
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [IO.Compression.ZipFile]::OpenRead($Docx)
function ReadEntry($name) {
    $e = $zip.Entries | Where-Object { $_.FullName -eq $name } | Select-Object -First 1
    if (-not $e) { return $null }
    $sr = New-Object IO.StreamReader($e.Open(), [Text.Encoding]::UTF8)
    $s = $sr.ReadToEnd(); $sr.Close(); return $s
}
"file: $Docx"
$app = ReadEntry 'docProps/app.xml'
foreach ($k in 'Application', 'AppVersion', 'Pages', 'Words', 'Characters', 'CharactersWithSpaces', 'Lines', 'Paragraphs') {
    $m = [regex]::Match($app, "<$k>([^<]*)</$k>")
    if ($m.Success) { "  app.xml {0,-22} {1}" -f $k, $m.Groups[1].Value }
}
$core = ReadEntry 'docProps/core.xml'
foreach ($k in 'dcterms:modified', 'cp:lastModifiedBy', 'cp:revision') {
    $m = [regex]::Match($core, "<$k[^>]*>([^<]*)</$k>")
    if ($m.Success) { "  core.xml {0,-21} {1}" -f $k, $m.Groups[1].Value }
}
function CountText($s) {
    # CJK ideographs, CJK / full-width punctuation, runs of other non-space characters
    $han = [regex]::Matches($s, '[\u3400-\u9fff]').Count
    $fw = [regex]::Matches($s, '[\u3000-\u303f\uff00-\uffef\u2018-\u201f\u2026\u2014]').Count
    $rest = [regex]::Replace($s, '[\u3400-\u9fff\u3000-\u303f\uff00-\uffef\u2018-\u201f\u2026\u2014]', ' ')
    $lat = [regex]::Matches($rest, '\S+').Count
    $nonspace = [regex]::Matches($s, '\S').Count
    return @($han, $fw, $lat, $nonspace)
}
foreach ($part in 'word/document.xml', 'word/footnotes.xml', 'word/endnotes.xml') {
    $x = ReadEntry $part
    if (-not $x) { continue }
    $nMath = [regex]::Matches($x, '<m:oMath[ >]').Count
    $nMathPara = [regex]::Matches($x, '<m:oMathPara[ >]').Count
    $nObj = [regex]::Matches($x, '<w:object[ >]').Count
    $prog = ([regex]::Matches($x, 'ProgID="([^"]*)"') | ForEach-Object { $_.Groups[1].Value } | Group-Object | ForEach-Object { "$($_.Name) x$($_.Count)" }) -join ', '
    # text of the math zones
    $mt = ([regex]::Matches($x, '<m:t[^>]*>([^<]*)</m:t>') | ForEach-Object { $_.Groups[1].Value }) -join ''
    # paragraphs: join w:t inside each w:p, formulas removed first
    $noMath = [regex]::Replace($x, '(?s)<m:oMathPara[ >].*?</m:oMathPara>|<m:oMath[ >].*?</m:oMath>', ' ')
    $paras = [regex]::Matches($noMath, '(?s)<w:p[ >].*?</w:p>')
    $sb = New-Object Text.StringBuilder
    foreach ($p in $paras) {
        $t = ([regex]::Matches($p.Value, '<w:t[^>]*>([^<]*)</w:t>') | ForEach-Object { $_.Groups[1].Value }) -join ''
        [void]$sb.AppendLine([Net.WebUtility]::HtmlDecode($t))
    }
    $c = CountText $sb.ToString()
    $cm = CountText ([Net.WebUtility]::HtmlDecode($mt))
    "  $part : oMath $nMath (oMathPara $nMathPara), embedded objects $nObj [$prog]"
    "     text outside formulas: Han $($c[0]) + CJK punctuation $($c[1]) + other tokens $($c[2]) = $($c[0] + $c[1] + $c[2]);  non-space characters $($c[3])"
    "     text inside formulas (m:t): non-space characters $($cm[3])"
}
$zip.Dispose()

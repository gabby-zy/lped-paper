param(
    [string]$Tex = 'main.tex',
    [string]$Out = 'main.docx'
)
# Builds the Word version of the manuscript from the LaTeX source:
#   1. reference.docx = pandoc's default reference document with the styles of the journal template
#   2. pandoc (LaTeX reader + docx.lua) -> docx
#   3. post-processing of word/document.xml: equation tables get the border-less style EqTable
# Run from the paper\ folder:  & ([ScriptBlock]::Create((Get-Content -Raw .\make_docx.ps1 -Encoding UTF8)))
$ErrorActionPreference = 'Stop'
$root = 'C:\Users\AMD\Desktop\paper'
$pandoc = Join-Path $root 'build\tools\pandoc\pandoc-3.14\pandoc.exe'
$work = Join-Path $root 'build\docx'
$paper = Join-Path $root 'paper'
Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem
$utf8 = New-Object System.Text.UTF8Encoding($false)

function Write-Zip([string]$dir, [string]$zipPath) {
    if (Test-Path -LiteralPath $zipPath) { Remove-Item -LiteralPath $zipPath -Force }
    $fs = [System.IO.File]::Open($zipPath, [System.IO.FileMode]::Create)
    $zip = New-Object System.IO.Compression.ZipArchive($fs, [System.IO.Compression.ZipArchiveMode]::Create)
    $files = Get-ChildItem -LiteralPath $dir -Recurse -File
    $ordered = @($files | Where-Object { $_.Name -eq '[Content_Types].xml' }) + @($files | Where-Object { $_.Name -ne '[Content_Types].xml' })
    foreach ($f in $ordered) {
        $rel = $f.FullName.Substring($dir.Length + 1).Replace('\', '/')
        $entry = $zip.CreateEntry($rel, [System.IO.Compression.CompressionLevel]::Optimal)
        $es = $entry.Open()
        $bytes = [System.IO.File]::ReadAllBytes($f.FullName)
        $es.Write($bytes, 0, $bytes.Length)
        $es.Dispose()
    }
    $zip.Dispose(); $fs.Dispose()
}
function Expand-Zip([string]$zipPath, [string]$dir) {
    if (Test-Path -LiteralPath $dir) { Remove-Item -LiteralPath $dir -Recurse -Force }
    [System.IO.Compression.ZipFile]::ExtractToDirectory($zipPath, $dir)
}
function Replace-Style([string]$xml, [string]$id, [string]$new) {
    $pattern = '<w:style [^>]*w:styleId="' + $id + '"[\s\S]*?</w:style>'
    if (-not [regex]::IsMatch($xml, $pattern)) { throw "style $id not found" }
    return [regex]::Replace($xml, $pattern, [System.Text.RegularExpressions.MatchEvaluator] { param($m) $new })
}

# ---------------------------------------------------------------- 1. reference.docx
New-Item -ItemType Directory -Force $work | Out-Null
$refDefault = Join-Path $work 'ref_default.docx'
& $pandoc -o $refDefault --print-default-data-file reference.docx
$refDir = Join-Path $work 'ref'
Expand-Zip $refDefault $refDir
$stylesPath = Join-Path $refDir 'word\styles.xml'
$s = [System.IO.File]::ReadAllText($stylesPath, $utf8)

$song = '<w:rFonts w:ascii="Times New Roman" w:eastAsia="宋体" w:hAnsi="Times New Roman" w:cs="Times New Roman" />'
$docDefaults = @"
<w:docDefaults>
    <w:rPrDefault>
      <w:rPr>
        $song
        <w:sz w:val="21" />
        <w:szCs w:val="21" />
        <w:lang w:val="en-US" w:eastAsia="zh-CN" w:bidi="ar-SA" />
      </w:rPr>
    </w:rPrDefault>
    <w:pPrDefault>
      <w:pPr>
        <w:spacing w:after="0" w:line="320" w:lineRule="auto" />
        <w:jc w:val="both" />
      </w:pPr>
    </w:pPrDefault>
  </w:docDefaults>
"@
$s = [regex]::Replace($s, '<w:docDefaults>[\s\S]*?</w:docDefaults>', [System.Text.RegularExpressions.MatchEvaluator] { param($m) $docDefaults })

$s = Replace-Style $s 'BodyText' '<w:style w:type="paragraph" w:styleId="BodyText"><w:name w:val="Body Text" /><w:basedOn w:val="Normal" /><w:link w:val="BodyTextChar" /><w:qFormat /><w:pPr><w:spacing w:before="0" w:after="0" /><w:ind w:firstLineChars="200" w:firstLine="420" /></w:pPr></w:style>'
$s = Replace-Style $s 'Compact' '<w:style w:type="paragraph" w:customStyle="1" w:styleId="Compact"><w:name w:val="Compact" /><w:basedOn w:val="BodyText" /><w:qFormat /><w:pPr><w:spacing w:before="20" w:after="20" w:line="280" w:lineRule="auto" /><w:ind w:firstLineChars="0" w:firstLine="0" /></w:pPr><w:rPr><w:sz w:val="18" /><w:szCs w:val="18" /></w:rPr></w:style>'
function Heading([string]$id, [string]$name, [int]$lvl, [string]$east, [bool]$bold, [int]$sz, [int]$before, [int]$after) {
    $b = if ($bold) { '<w:b /><w:bCs />' } else { '' }
    return '<w:style w:type="paragraph" w:styleId="' + $id + '"><w:name w:val="' + $name + '" /><w:basedOn w:val="Normal" /><w:next w:val="BodyText" /><w:link w:val="' + $id + 'Char" /><w:uiPriority w:val="9" /><w:qFormat /><w:pPr><w:keepNext /><w:keepLines /><w:spacing w:before="' + $before + '" w:after="' + $after + '" /><w:jc w:val="left" /><w:outlineLvl w:val="' + $lvl + '" /></w:pPr><w:rPr><w:rFonts w:ascii="Times New Roman" w:eastAsia="' + $east + '" w:hAnsi="Times New Roman" w:cs="Times New Roman" />' + $b + '<w:color w:val="000000" /><w:sz w:val="' + $sz + '" /><w:szCs w:val="' + $sz + '" /></w:rPr></w:style>'
}
$s = Replace-Style $s 'Heading1' (Heading 'Heading1' 'heading 1' 0 '宋体' $true 24 200 100)
$s = Replace-Style $s 'Heading2' (Heading 'Heading2' 'heading 2' 1 '宋体' $true 21 120 60)
$s = Replace-Style $s 'Heading3' (Heading 'Heading3' 'heading 3' 2 '楷体' $false 21 80 40)
$s = Replace-Style $s 'Table' '<w:style w:type="table" w:default="1" w:styleId="Table"><w:name w:val="Table" /><w:basedOn w:val="TableNormal" /><w:qFormat /><w:tblPr><w:jc w:val="center" /><w:tblInd w:w="0" w:type="dxa" /><w:tblBorders><w:top w:val="single" w:sz="12" w:space="0" w:color="000000" /><w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000" /></w:tblBorders><w:tblCellMar><w:top w:w="0" w:type="dxa" /><w:left w:w="85" w:type="dxa" /><w:bottom w:w="0" w:type="dxa" /><w:right w:w="85" w:type="dxa" /></w:tblCellMar></w:tblPr><w:tblStylePr w:type="firstRow"><w:tcPr><w:tcBorders><w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000" /></w:tcBorders><w:vAlign w:val="center" /></w:tcPr></w:tblStylePr></w:style>'

function Para-Style([string]$id, [string]$east, [bool]$bold, [int]$sz, [string]$jc, [int]$before, [int]$after, [string]$ind) {
    $b = if ($bold) { '<w:b /><w:bCs />' } else { '' }
    return '<w:style w:type="paragraph" w:customStyle="1" w:styleId="' + $id + '"><w:name w:val="' + $id + '" /><w:basedOn w:val="Normal" /><w:qFormat /><w:pPr><w:spacing w:before="' + $before + '" w:after="' + $after + '" />' + $ind + '<w:jc w:val="' + $jc + '" /></w:pPr><w:rPr><w:rFonts w:ascii="Times New Roman" w:eastAsia="' + $east + '" w:hAnsi="Times New Roman" w:cs="Times New Roman" />' + $b + '<w:sz w:val="' + $sz + '" /><w:szCs w:val="' + $sz + '" /></w:rPr></w:style>'
}
$noInd = '<w:ind w:firstLineChars="0" w:firstLine="0" />'
$hang = '<w:ind w:left="420" w:hanging="420" />'
$custom = ''
$custom += Para-Style 'CNTitle' '黑体' $false 44 'center' 240 160 $noInd
$custom += Para-Style 'CNAuthors' '仿宋' $false 24 'center' 60 60 $noInd
$custom += Para-Style 'CNAffil' '宋体' $false 21 'center' 0 120 $noInd
$custom += Para-Style 'CNAbstract' '宋体' $false 21 'both' 0 0 $noInd
$custom += Para-Style 'ENTitle' '宋体' $true 36 'center' 240 160 $noInd
$custom += Para-Style 'ENAuthors' '宋体' $false 24 'center' 60 60 $noInd
$custom += Para-Style 'ENAffil' '宋体' $false 21 'center' 0 120 $noInd
$custom += Para-Style 'ENAbstract' '宋体' $false 21 'both' 0 0 $noInd
$custom += (Para-Style 'FigureBox' '宋体' $false 21 'center' 120 0 $noInd).Replace('<w:pPr>', '<w:pPr><w:keepNext />')
$custom += (Para-Style 'FigCaption' '宋体' $false 18 'center' 60 0 $noInd).Replace('<w:pPr>', '<w:pPr><w:keepNext />')
$custom += Para-Style 'FigCaptionEN' '宋体' $false 18 'center' 0 120 $noInd
$custom += (Para-Style 'TabCaption' '宋体' $false 18 'center' 120 0 $noInd).Replace('<w:pPr>', '<w:pPr><w:keepNext />')
$custom += (Para-Style 'TabCaptionEN' '宋体' $false 18 'center' 0 40 $noInd).Replace('<w:pPr>', '<w:pPr><w:keepNext />')
$custom += Para-Style 'TabNote' '宋体' $false 18 'left' 0 120 $noInd
$custom += Para-Style 'FirstPageNote' '宋体' $false 18 'both' 120 120 $noInd
$custom += Para-Style 'AlgoBox' '宋体' $false 18 'both' 0 0 $noInd
$custom += Para-Style 'RefList' '宋体' $false 18 'both' 0 0 $hang
$custom += '<w:style w:type="paragraph" w:customStyle="1" w:styleId="BodyContinued"><w:name w:val="BodyContinued" /><w:basedOn w:val="BodyText" /><w:qFormat /><w:pPr><w:ind w:firstLineChars="0" w:firstLine="0" /></w:pPr></w:style>'
$custom += '<w:style w:type="table" w:customStyle="1" w:styleId="EqTable"><w:name w:val="EqTable" /><w:basedOn w:val="TableNormal" /><w:tblPr><w:jc w:val="center" /><w:tblInd w:w="0" w:type="dxa" /><w:tblCellMar><w:top w:w="0" w:type="dxa" /><w:left w:w="0" w:type="dxa" /><w:bottom w:w="0" w:type="dxa" /><w:right w:w="0" w:type="dxa" /></w:tblCellMar></w:tblPr></w:style>'
$s = Replace-Style $s 'FootnoteText' '<w:style w:type="paragraph" w:styleId="FootnoteText"><w:name w:val="Footnote Text" /><w:basedOn w:val="Normal" /><w:next w:val="FootnoteText" /><w:uiPriority w:val="9" /><w:unhideWhenUsed /><w:qFormat /><w:pPr><w:snapToGrid w:val="0" /><w:spacing w:before="0" w:after="0" w:line="260" w:lineRule="auto" /><w:jc w:val="both" /></w:pPr><w:rPr><w:sz w:val="18" /><w:szCs w:val="18" /></w:rPr></w:style>'
$s = $s.Replace('</w:styles>', $custom + '</w:styles>')
[System.IO.File]::WriteAllText($stylesPath, $s, $utf8)

# page set-up of the journal template (A4, margins 2.54 cm top/bottom and 3.17 cm left/right)
$docPath = Join-Path $refDir 'word\document.xml'
$d = [System.IO.File]::ReadAllText($docPath, $utf8)
$sect = '<w:sectPr><w:footerReference w:type="default" r:id="rIdSeuFooter" /><w:footnotePr><w:numRestart w:val="eachSect" /></w:footnotePr><w:pgSz w:w="11906" w:h="16838" /><w:pgMar w:top="1440" w:right="1800" w:bottom="1440" w:left="1800" w:header="851" w:footer="992" w:gutter="0" /></w:sectPr>'
$d = [regex]::Replace($d, '<w:sectPr[\s\S]*?</w:sectPr>', [System.Text.RegularExpressions.MatchEvaluator] { param($m) $sect })
[System.IO.File]::WriteAllText($docPath, $d, $utf8)
# page number in the footer as in the journal template (a centred PAGE field); pandoc takes the footer of the reference document
$pgRun = '<w:rPr><w:sz w:val="18" /><w:szCs w:val="18" /></w:rPr>'
$footer = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' + "`n" + '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><w:p><w:pPr><w:spacing w:before="0" w:after="0" /><w:ind w:firstLineChars="0" w:firstLine="0" /><w:jc w:val="center" /></w:pPr><w:r>' + $pgRun + '<w:fldChar w:fldCharType="begin" /></w:r><w:r>' + $pgRun + '<w:instrText xml:space="preserve"> PAGE </w:instrText></w:r><w:r>' + $pgRun + '<w:fldChar w:fldCharType="separate" /></w:r><w:r>' + $pgRun + '<w:t>1</w:t></w:r><w:r>' + $pgRun + '<w:fldChar w:fldCharType="end" /></w:r></w:p></w:ftr>'
[System.IO.File]::WriteAllText((Join-Path $refDir 'word\footer1.xml'), $footer, $utf8)
$relsPath = Join-Path $refDir 'word\_rels\document.xml.rels'
$rels = [System.IO.File]::ReadAllText($relsPath, $utf8)
$rels = $rels.Replace('</Relationships>', '<Relationship Id="rIdSeuFooter" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="footer1.xml" /></Relationships>')
[System.IO.File]::WriteAllText($relsPath, $rels, $utf8)
$ctPath = Join-Path $refDir '[Content_Types].xml'
$ct = [System.IO.File]::ReadAllText($ctPath, $utf8)
$ct = $ct.Replace('</Types>', '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml" /></Types>')
[System.IO.File]::WriteAllText($ctPath, $ct, $utf8)
$reference = Join-Path $work 'reference.docx'
Write-Zip $refDir $reference

# ---------------------------------------------------------------- 2. pandoc
# pandoc runs in a folder WITHOUT seupaper.sty: it would otherwise read the layout definitions and expand
# the semantic environments (cntitle, figcap, ...) that docx.lua maps to Word styles.
$raw = Join-Path $work 'raw.docx'
$src = Join-Path $work 'src'
if (Test-Path -LiteralPath $src) { Remove-Item -LiteralPath $src -Recurse -Force }
New-Item -ItemType Directory -Force $src | Out-Null
Copy-Item -LiteralPath (Join-Path $paper $Tex) -Destination $src
Copy-Item -LiteralPath (Join-Path $paper 'docx.lua') -Destination $src
Get-ChildItem -LiteralPath $paper -Filter *.png | Copy-Item -Destination $src
if (Test-Path -LiteralPath $raw) { Remove-Item -LiteralPath $raw -Force }
Push-Location $src
& $pandoc $Tex -f latex -t docx --lua-filter docx.lua --reference-doc $reference --number-sections --default-image-extension png -o $raw 2>&1 | ForEach-Object { "pandoc: $_" }
Pop-Location
if (-not (Test-Path -LiteralPath $raw)) { throw 'pandoc produced no file' }

# ---------------------------------------------------------------- 3. post-processing
$outDir = Join-Path $work 'out'
Expand-Zip $raw $outDir
$docPath = Join-Path $outDir 'word\document.xml'
$d = [System.IO.File]::ReadAllText($docPath, $utf8)
$d = [regex]::Replace($d, '<w:tbl>[\s\S]*?</w:tbl>', [System.Text.RegularExpressions.MatchEvaluator] {
        param($m)
        $t = $m.Value
        if ($t.Contains('<m:oMathPara>') -and ([regex]::Matches($t, '<w:gridCol ')).Count -eq 3 -and ([regex]::Matches($t, '<w:tr>|<w:tr ')).Count -eq 1) {
            $t = $t.Replace('<w:tblStyle w:val="Table" />', '<w:tblStyle w:val="EqTable" />')
            $t = $t.Replace('<w:tcPr />', '<w:tcPr><w:vAlign w:val="center" /></w:tcPr>')
            $t = [regex]::Replace($t, '<w:pStyle w:val="Compact" />', '<w:pStyle w:val="BodyContinued" />')
            # text width of the page is 8306 twips: number column wide enough for "(17)"
            $t = [regex]::Replace($t, '<w:tblGrid>[\s\S]*?</w:tblGrid>', '<w:tblGrid><w:gridCol w:w="620" /><w:gridCol w:w="7066" /><w:gridCol w:w="620" /></w:tblGrid>')
        }
        return $t
    })
$eqTables = ([regex]::Matches($d, '<w:tblStyle w:val="EqTable" />')).Count
# data tables (three-line tables): the rule under the header row is written on the cells themselves
# (not every program applies the first-row formatting of the table style), and the rows are kept
# together so that a table is not split between two pages
$d = [regex]::Replace($d, '(<w:tbl>[\s\S]*?</w:tbl>)(\s*<w:p><w:pPr><w:pStyle w:val="TabNote" />)?', [System.Text.RegularExpressions.MatchEvaluator] {
        param($m)
        $t = $m.Groups[1].Value
        if ($t.Contains('<w:tblStyle w:val="Table" />')) {
            $end = $t.IndexOf('</w:tr>')
            if ($end -gt 0) {
                $head = $t.Substring(0, $end).Replace('<w:tcPr />', '<w:tcPr><w:tcBorders><w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000" /></w:tcBorders></w:tcPr>')
                $t = $head + $t.Substring($end)
            }
            # the last row is glued to what follows only if that is the note of the table
            $cut = if ($m.Groups[2].Success) { $t.Length } else { $t.LastIndexOf('<w:tr>') }
            $t = $t.Substring(0, $cut).Replace('<w:pStyle w:val="Compact" />', '<w:pStyle w:val="Compact" /><w:keepNext />') + $t.Substring($cut)
        }
        return $t + $m.Groups[2].Value
    })
# a little air between a table and the paragraph that follows it
$d = [regex]::Replace($d, '(<w:tblStyle w:val="Table" />(?:(?!</w:tbl>)[\s\S])*</w:tbl>\s*<w:p><w:pPr><w:pStyle w:val="(?:FirstParagraph|BodyText)" />)', '$1<w:spacing w:before="120" />')
# consecutive numbered equations: the empty paragraph that separates the two tables is made 3 pt high
$d = [regex]::Replace($d, '(</w:tbl>\s*)<w:p />(\s*<w:tbl>)', '$1<w:p><w:pPr><w:spacing w:before="0" w:after="0" w:line="60" w:lineRule="exact" /><w:rPr><w:sz w:val="2" /><w:szCs w:val="2" /></w:rPr></w:pPr></w:p>$2')
# sums inside running text carry their limits at the side (as in TeX), displayed ones keep them below
$d = [regex]::Replace($d, '(<m:oMathPara>[\s\S]*?</m:oMathPara>)|<m:limLoc m:val="undOvr" />', [System.Text.RegularExpressions.MatchEvaluator] { param($m) if ($m.Groups[1].Success) { $m.Value } else { '<m:limLoc m:val="subSup" />' } })
# function names are plain upright runs in pandoc's output: a thin space separates them from a letter or
# a number that stands directly before or after them ("ln 2", "tanh o", "2 max{...}")
$fnNames = '(?:exp|ln|tanh|max|min|diag|col)'
$thin = [string][char]0x2009
$d = [regex]::Replace($d, '(?<=<m:t>[A-Za-z0-9\u03b1-\u03c9\u03d1]</m:t></m:r>|</m:sSub>|</m:sSup>|</m:sSubSup>)(<m:r><m:rPr><m:sty m:val="p" /></m:rPr><m:t)>(' + $fnNames + ')(</m:t></m:r>)', ('$1 xml:space="preserve">' + $thin + '$2$3'))
$d = [regex]::Replace($d, '(<m:r><m:rPr><m:sty m:val="p" /></m:rPr><m:t)( xml:space="preserve")?>(' + $thin + '?' + $fnNames + ')(</m:t></m:r>)(?=<m:r>(?:<m:rPr><m:sty m:val="[a-z]+" /></m:rPr>)?<m:t>[A-Za-z0-9\u03b1-\u03c9\u03d1])', ('$1 xml:space="preserve">$3' + $thin + '$4'))
# numbers inside formulas are upright (bold upright for the vectors 0 and 1); Word does this by itself,
# other programs follow the run properties
$d = [regex]::Replace($d, '<m:r><m:t>(\d[\d.,]*)</m:t></m:r>', '<m:r><m:rPr><m:sty m:val="p" /></m:rPr><m:t>$1</m:t></m:r>')
$d = [regex]::Replace($d, '<m:r><m:rPr><m:sty m:val="bi" /></m:rPr><m:t>(\d+)</m:t></m:r>', '<m:r><m:rPr><m:sty m:val="b" /></m:rPr><m:t>$1</m:t></m:r>')
# heading number and heading text are separated by two spaces (template: "1  一级标题"), not by a tab
$d = [regex]::Replace($d, '(<w:rStyle w:val="SectionNumber" /></w:rPr><w:t xml:space="preserve">[^<]*</w:t></w:r>)<w:r><w:tab /></w:r>', '$1<w:r><w:t xml:space="preserve">  </w:t></w:r>')
# thousands separator: pandoc writes U+2006 for \, in text; a no-break space is safe in every font
$d = [regex]::Replace($d, '(<w:t(?: [^>]*)?>)([^<]*)(</w:t>)', [System.Text.RegularExpressions.MatchEvaluator] { param($m) $m.Groups[1].Value + $m.Groups[2].Value.Replace([string][char]0x2006, [string][char]0x00A0) + $m.Groups[3].Value })
# first-page footnote as in the template: the reference mark is white and the note carries no mark
$d = $d.Replace('<w:rStyle w:val="FootnoteReference" /></w:rPr><w:footnoteReference', '<w:rStyle w:val="FootnoteReference" /><w:color w:val="FFFFFF" /></w:rPr><w:footnoteReference')
# sums inside running text: pandoc writes an n-ary object whose hidden upper limit still takes room in
# some programs; a plain summation sign with a subscript is used instead (displayed sums are not touched)
$xd = New-Object System.Xml.XmlDocument
$xd.PreserveWhitespace = $true
$xd.LoadXml($d)
$mns = 'http://schemas.openxmlformats.org/officeDocument/2006/math'
$nsm = New-Object System.Xml.XmlNamespaceManager($xd.NameTable)
$nsm.AddNamespace('m', $mns)
function New-M([string]$name) { return $xd.CreateElement('m', $name, $mns) }
$inlineSums = 0
foreach ($n in @($xd.SelectNodes('//m:nary[not(ancestor::m:oMathPara)]', $nsm))) {
    $chr = $n.SelectSingleNode('m:naryPr/m:chr/@m:val', $nsm)
    $supHide = $n.SelectSingleNode('m:naryPr/m:supHide/@m:val', $nsm)
    $sub = $n.SelectSingleNode('m:sub', $nsm); $sup = $n.SelectSingleNode('m:sup', $nsm); $arg = $n.SelectSingleNode('m:e', $nsm)
    if (-not $chr -or -not $sub -or -not $arg) { continue }
    $hidden = $supHide -and (@('on', '1', 'true') -contains $supHide.Value)
    $new = if ($hidden -or -not $sup) { New-M 'sSub' } else { New-M 'sSubSup' }
    $base = New-M 'e'; $run = New-M 'r'; $rPr = New-M 'rPr'; $sty = New-M 'sty'; $txt = New-M 't'
    $val = $xd.CreateAttribute('m', 'val', $mns); $val.Value = 'p'; [void]$sty.Attributes.Append($val)
    $txt.InnerText = $chr.Value
    [void]$rPr.AppendChild($sty); [void]$run.AppendChild($rPr); [void]$run.AppendChild($txt); [void]$base.AppendChild($run)
    [void]$new.AppendChild($base); [void]$new.AppendChild($sub)
    if ($new.LocalName -eq 'sSubSup') { [void]$new.AppendChild($sup) }
    $parent = $n.ParentNode
    [void]$parent.InsertBefore($new, $n)
    foreach ($child in @($arg.ChildNodes)) { [void]$parent.InsertBefore($child, $n) }
    [void]$parent.RemoveChild($n)
    $inlineSums++
}
$d = $xd.OuterXml
[System.IO.File]::WriteAllText($docPath, $d, $utf8)
$fnPath = Join-Path $outDir 'word\footnotes.xml'
$fn = [System.IO.File]::ReadAllText($fnPath, $utf8)
$fn = [regex]::Replace($fn, '<w:r>\s*<w:rPr>\s*<w:rStyle w:val="FootnoteReference" />\s*</w:rPr>\s*<w:footnoteRef />\s*</w:r>(<w:r><w:t xml:space="preserve"> </w:t></w:r>)?', '')
[System.IO.File]::WriteAllText($fnPath, $fn, $utf8)
foreach ($p in $docPath, $fnPath, (Join-Path $outDir 'word\styles.xml')) { $null = [xml][System.IO.File]::ReadAllText($p, $utf8) }   # well-formedness check
$final = Join-Path $paper $Out
Write-Zip $outDir $final

# ---------------------------------------------------------------- report
# Word counts every East Asian character (punctuation included) and every Western word as one;
# whether a formula counts is not known here, so formulas are reported separately.
function Get-WordStat([string]$xml) {
    $t = $xml -replace '<m:oMath>[\s\S]*?</m:oMath>', ' ' -replace '</w:p>', "`n" -replace '<w:tab ?/>', ' ' -replace '<[^>]+>', ''
    $t = [System.Net.WebUtility]::HtmlDecode($t)
    $ea = '[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef\u2014\u2026\u201c\u201d\u2018\u2019]'
    $east = ([regex]::Matches($t, $ea)).Count
    $west = ([regex]::Matches([regex]::Replace($t, $ea, ' '), '\S+')).Count
    return @($east, $west)
}
$math = ([regex]::Matches($d, '<m:oMath>')).Count
$rawTex = ([regex]::Matches($d, '<w:t[^>]*>[^<]*\\(bm|frac|begin|mathrm|lVert|tilde|quad)[^<]*</w:t>')).Count
$a = Get-WordStat $d
$b = Get-WordStat $fn
$east = $a[0] + $b[0]; $west = $a[1] + $b[1]
"wrote $final ($((Get-Item -LiteralPath $final).Length) bytes)"
"equations in tables: $eqTables, math objects: $math, footnotes: $(([regex]::Matches($d, '<w:footnoteReference ')).Count), raw TeX fragments left in text: $rawTex"
"estimated Word count: East Asian characters $east + Western words $west = $($east + $west); with each formula counted as one word: $($east + $west + $math) (journal limit 8000)"

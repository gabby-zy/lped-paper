# Rough word count of paper\main.tex per section (CJK characters + Latin/number tokens, formulas removed).
param([string]$Tex = 'C:\Users\AMD\Desktop\paper\paper\main.tex')
$t = [IO.File]::ReadAllText($Tex, [Text.Encoding]::UTF8)
$t = $t.Substring($t.IndexOf('\begin{document}'))
# split into blocks at section commands and a few landmarks
$marks = [regex]::Matches($t, '\\(section|subsection)\{([^}]*)\}|\\begin\{(cnabstract|enabstract|reflist|cntitle)\}|\\refheading')
function Count($s) {
    $s = [regex]::Replace($s, '(?s)\\begin\{(equation|aligned)\}.*?\\end\{\1\}', ' ')
    $s = [regex]::Replace($s, '(?s)\\\[.*?\\\]', ' ')
    $s = [regex]::Replace($s, '\$[^$]*\$', ' ')
    $s = [regex]::Replace($s, '\\(eqref|label|includegraphics)(\[[^\]]*\])?\{[^}]*\}', ' ')
    $s = [regex]::Replace($s, '\\(begin|end)\{[^}]*\}(\{[^}]*\})?', ' ')
    $s = [regex]::Replace($s, '\\[a-zA-Z]+', ' ')
    $s = $s -replace '\\,', ''
    $cjk = [regex]::Matches($s, '[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef]').Count
    $lat = [regex]::Matches($s, '[A-Za-z0-9][A-Za-z0-9.\-/%]*').Count
    return @($cjk, $lat)
}
$tot = 0
for ($k = 0; $k -lt $marks.Count; $k++) {
    $start = $marks[$k].Index
    $end = if ($k + 1 -lt $marks.Count) { $marks[$k + 1].Index } else { $t.Length }
    $c = Count $t.Substring($start, $end - $start)
    $name = $marks[$k].Value
    if ($name.Length -gt 44) { $name = $name.Substring(0, 44) }
    "{0,-46} {1,5} + {2,4} = {3,5}" -f $name, $c[0], $c[1], ($c[0] + $c[1])
    $tot += $c[0] + $c[1]
}
$c0 = Count $t.Substring(0, $marks[0].Index)
"before the first mark: $($c0[0] + $c0[1]);  total $($tot + $c0[0] + $c0[1])"

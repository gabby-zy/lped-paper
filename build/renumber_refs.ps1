# One-off (12-08): renumbers the citations of paper\main.tex after three references were inserted.
# Temporary markers N1, N2, N3 stand for the new references; old numbers shift accordingly.
$u = New-Object System.Text.UTF8Encoding($false)
$path = 'C:\Users\AMD\Desktop\paper\paper\main.tex'
$t = [System.IO.File]::ReadAllText($path, $u)
if ($t -notmatch 'ucite\{N1\}') { 'markers not found: already renumbered, nothing done'; exit }
$k = $t.IndexOf('\refheading')
$body = $t.Substring(0, $k); $tail = $t.Substring($k)
$map = @{ 'N1' = 8; 'N2' = 12; 'N3' = 22; '20' = 23 }
1..7 | ForEach-Object { $map["$_"] = $_ }
8..10 | ForEach-Object { $map["$_"] = $_ + 1 }
11..19 | ForEach-Object { $map["$_"] = $_ + 2 }
$script:n = 0
$body2 = [regex]::Replace($body, '\\ucite\{([^}]*)\}', [System.Text.RegularExpressions.MatchEvaluator] {
        param($m)
        $script:n++
        $inner = [regex]::Replace($m.Groups[1].Value, '[A-Za-z0-9]+', [System.Text.RegularExpressions.MatchEvaluator] {
                param($x)
                if (-not $map.ContainsKey($x.Value)) { throw "unmapped $($x.Value)" }
                [string]$map[$x.Value]
            })
        '\ucite{' + $inner + '}'
    })
[System.IO.File]::WriteAllText($path, $body2 + $tail, $u)
"renumbered $($script:n) citations"
$c = [regex]::Matches($body2, '\\ucite\{([^}]*)\}') | ForEach-Object { $_.Groups[1].Value }
'citations in order: ' + ($c -join ' ')
$items = [regex]::Matches($tail, '\\item ([^.]+)\.')
"reference items: $($items.Count)"
$i = 0
foreach ($it in $items) { $i++; $s = $it.Groups[1].Value; if ($s.Length -gt 34) { $s = $s.Substring(0, 34) }; "  [$i] $s" }

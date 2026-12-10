# Line diff of paper\main.tex against a reference copy (default: the copy made by the last docx build).
param([string]$Ref = 'C:\Users\AMD\Desktop\paper\build\docx\src\main.tex', [string]$Cur = 'C:\Users\AMD\Desktop\paper\paper\main.tex', [int]$Show = 46)
$a = [IO.File]::ReadAllLines($Ref, [Text.Encoding]::UTF8)
$b = [IO.File]::ReadAllLines($Cur, [Text.Encoding]::UTF8)
"reference: $($a.Count) lines, current: $($b.Count) lines"
# longest common subsequence on lines (files are small)
$n = $a.Count; $m = $b.Count
$L = New-Object 'int[,]' ($n + 1), ($m + 1)
for ($i = $n - 1; $i -ge 0; $i--) {
    for ($j = $m - 1; $j -ge 0; $j--) {
        if ($a[$i] -ceq $b[$j]) { $L[$i, $j] = $L[($i + 1), ($j + 1)] + 1 }
        else {
            $down = $L[($i + 1), $j]
            $right = $L[$i, ($j + 1)]
            if ($down -ge $right) { $L[$i, $j] = $down } else { $L[$i, $j] = $right }
        }
    }
}
function Cut($s) { if ($s.Length -le 2 * $Show) { $s } else { $s.Substring(0, $Show) + ' ... ' + $s.Substring($s.Length - $Show) } }
$i = 0; $j = 0
while ($i -lt $n -or $j -lt $m) {
    $same = ($i -lt $n) -and ($j -lt $m) -and ($a[$i] -ceq $b[$j])
    $takeNew = $false
    if (-not $same -and $j -lt $m) {
        if ($i -eq $n) { $takeNew = $true }
        else {
            $right = $L[$i, ($j + 1)]
            $down = $L[($i + 1), $j]
            if ($right -ge $down) { $takeNew = $true }
        }
    }
    if ($same) { $i++; $j++ }
    elseif ($takeNew) { "+ {0,3}: {1}" -f ($j + 1), (Cut $b[$j]); $j++ }
    else { "- {0,3}: {1}" -f ($i + 1), (Cut $a[$i]); $i++ }
}

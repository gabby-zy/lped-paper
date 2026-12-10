# Compares the re-run of 'eval' and 'gen' (final code) with the result files the paper was written from.
function Norm($path) { Get-Content $path | ForEach-Object { ($_ -replace '\s+', ' ').Trim() } | Where-Object { $_ -ne '' } }
foreach ($pair in @(@('results\dol_eval.txt', 'build\recheck_eval.txt'), @('results\dol_gen.txt', 'build\recheck_gen.txt'))) {
    $a = @(Norm (Join-Path 'C:\Users\AMD\Desktop\paper' $pair[0]))
    $b = @(Norm (Join-Path 'C:\Users\AMD\Desktop\paper' $pair[1]))
    "{0} ({1} lines)  vs  {2} ({3} lines)" -f $pair[0], $a.Count, $pair[1], $b.Count
    $n = [Math]::Max($a.Count, $b.Count); $diff = 0
    for ($i = 0; $i -lt $n; $i++) {
        $x = if ($i -lt $a.Count) { $a[$i] } else { '<missing>' }
        $y = if ($i -lt $b.Count) { $b[$i] } else { '<missing>' }
        if ($x -cne $y) { $diff++; if ($diff -le 12) { "  line $($i + 1):"; "    old: $x"; "    new: $y" } }
    }
    "  differing lines: $diff"
}

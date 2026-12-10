# Checks the statements made about Fig. 1 against results\fig_trace.csv (t is relative to the burst start).
$rows = Import-Csv 'C:\Users\AMD\Desktop\paper\results\fig_trace.csv'
function Stat($sel, $name) {
    $c = ($sel | Measure-Object -Property regC -Average).Average
    $l = ($sel | Measure-Object -Property regL -Average).Average
    $th = ($sel | Measure-Object -Property thetaL -Average -Minimum -Maximum)
    "{0,-34} slots {1,4}  regC {2,8:F3}  regL {3,8:F3}  L/C {4:F3}  thetaL mean {5:F3} min {6:F3} max {7:F3}" -f $name, $sel.Count, $c, $l, ($l / $c), $th.Average, $th.Minimum, $th.Maximum
}
$rows | ForEach-Object { $_.t = [int]$_.t; $_.burst = [int]$_.burst; $_.regC = [double]$_.regC; $_.regL = [double]$_.regL; $_.thetaL = [double]$_.thetaL }
$burst = @($rows | Where-Object { $_.burst -eq 1 -and $_.t -ge 0 })
$tEnd = ($burst | Measure-Object -Property t -Maximum).Maximum
"first slot {0}, last slot {1}, burst of the plotted coordinate: 0..{2}" -f $rows[0].t, $rows[-1].t, $tEnd
Stat @($rows | Where-Object { $_.t -lt -15 }) 'before the burst (t < -15)'
Stat @($rows | Where-Object { $_.t -ge 0 -and $_.t -le $tEnd }) 'during the burst'
Stat @($rows | Where-Object { $_.t -gt $tEnd -and $_.t -le $tEnd + 100 }) 'first 100 slots after the burst'
Stat @($rows | Where-Object { $_.t -gt $tEnd + 100 }) 'later than 100 slots after'
# step right before the burst, a few slots into it, and the decay after it
foreach ($t in @(-20, -5, 0, 2, 5, 10, 20)) { $r = $rows | Where-Object { $_.t -eq $t }; "t {0,4}: thetaL {1:F3}" -f $t, $r.thetaL }
foreach ($dt in @(1, 25, 50, 100, 200, 300)) { $r = $rows | Where-Object { $_.t -eq ($tEnd + $dt) }; if ($r) { "burst end + {0,3}: thetaL {1:F3}" -f $dt, $r.thetaL } }
Get-Content 'C:\Users\AMD\Desktop\paper\results\dol_trace.txt'

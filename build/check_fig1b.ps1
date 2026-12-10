# Checks the statements made about Fig. 1 against results\fig_trace.csv (t is relative to the burst start).
$rows = Import-Csv 'C:\Users\AMD\Desktop\paper\results\fig_trace.csv'
$rows | ForEach-Object { $_.t = [int]$_.t; $_.burst = [int]$_.burst; $_.regC = [double]$_.regC; $_.regL = [double]$_.regL; $_.thetaL = [double]$_.thetaL; $_.thetaF = [double]$_.thetaF }
function Stat($sel, $name) {
    $c = ($sel | Measure-Object -Property regC -Average).Average
    $l = ($sel | Measure-Object -Property regL -Average).Average
    $th = ($sel | Measure-Object -Property thetaL -Average -Minimum -Maximum)
    "{0,-34} slots {1,4}  regC {2,8:F3}  regL {3,8:F3}  L/C {4:F3}  thetaL mean {5:F3} min {6:F3} max {7:F3}" -f $name, $sel.Count, $c, $l, ($l / $c), $th.Average, $th.Minimum, $th.Maximum
}
# burst intervals of the plotted coordinate inside the window
$iv = @(); $start = $null
foreach ($r in $rows) {
    if ($r.burst -eq 1 -and $null -eq $start) { $start = $r.t }
    if ($r.burst -eq 0 -and $null -ne $start) { $iv += , @($start, ($r.t - 1)); $start = $null }
}
if ($null -ne $start) { $iv += , @($start, $rows[-1].t) }
"window {0}..{1}; burst intervals of the plotted coordinate: {2}" -f $rows[0].t, $rows[-1].t, (($iv | ForEach-Object { "$($_[0])..$($_[1])" }) -join ', ')
$e = $iv[0][1]
Stat @($rows | Where-Object { $_.t -lt -15 }) 'before the burst (t < -15)'
Stat @($rows | Where-Object { $_.t -ge 0 -and $_.t -le $e }) 'during the first burst'
Stat @($rows | Where-Object { $_.t -ge 10 -and $_.t -le $e }) 'during it, from slot 10 on'
Stat @($rows | Where-Object { $_.t -gt $e -and $_.t -le $e + 100 }) 'first 100 slots after it'
"theta of the plotted node and coordinate (L-PED, L-PED-free):"
foreach ($t in @(-20, -1, 0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 80, 118)) { $r = $rows | Where-Object { $_.t -eq $t }; "  t {0,4}: {1:F3}  {2:F3}   regC {3:F2} regL {4:F2}" -f $t, $r.thetaL, $r.thetaF, $r.regC, $r.regL }
foreach ($dt in @(1, 10, 25, 50, 75, 100, 150)) { $r = $rows | Where-Object { $_.t -eq ($e + $dt) }; if ($r) { "  end + {0,3}: {1:F3}  {2:F3}   burst flag {3}" -f $dt, $r.thetaL, $r.thetaF, $r.burst } }

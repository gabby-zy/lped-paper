@echo off
rem Re-evaluation of the GPS experiment with the wider GTAdam step range (weights are loaded, no training), and the two
rem scales added AFTER the three declared ones had been seen (100 m and 300 m per normalized unit: post hoc).
cd /d C:\Users\AMD\Desktop\paper
copy /y build\exp_dol.exe build\exp_dol_gps.exe >nul
echo %date% %time% gps re-evaluation start >> build\queue.log
for %%s in (10 3 30) do (
    if not exist results\dol_gps_S%%s_trainlog.txt move /y results\dol_gps_S%%s.txt results\dol_gps_S%%s_trainlog.txt >nul
    build\exp_dol_gps.exe gps data\geolife_tracks.txt %%s > results\dol_gps_S%%s.txt 2>&1
)
echo %date% %time% gps re-evaluation done >> build\queue.log
for %%s in (100 300) do (
    build\exp_dol_gps.exe gps data\geolife_tracks.txt %%s > results\dol_gps_S%%s.txt 2>&1
)
echo %date% %time% gps post-hoc scales done >> build\queue.log

@echo off
rem Tracking of real GPS tracks (Geolife), protocol in the header of code\tool_geolife.cpp: the three declared scales.
cd /d C:\Users\AMD\Desktop\paper
copy /y build\exp_dol.exe build\exp_dol_gps.exe >nul
echo %date% %time% gps start >> build\queue.log
build\exp_dol_gps.exe gps data\geolife_tracks.txt 10 > results\dol_gps_S10.txt 2>&1
echo %date% %time% gps S=10 done %errorlevel% >> build\queue.log
build\exp_dol_gps.exe gps data\geolife_tracks.txt 3 > results\dol_gps_S3.txt 2>&1
echo %date% %time% gps S=3 done %errorlevel% >> build\queue.log
build\exp_dol_gps.exe gps data\geolife_tracks.txt 30 > results\dol_gps_S30.txt 2>&1
echo %date% %time% gps S=30 done %errorlevel% >> build\queue.log

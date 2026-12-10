@echo off
rem Re-evaluation of the four factor cells with the start-up transient separated (weights are loaded, no training),
rem and the main test set without the first 500 slots. Run after exp_dol_het.exe (factor training) has finished.
cd /d C:\Users\AMD\Desktop\paper
:wait
tasklist /FI "IMAGENAME eq exp_dol_het.exe" 2>nul | find /I "exp_dol_het.exe" >nul
if not errorlevel 1 (
  ping -n 16 127.0.0.1 >nul
  goto wait
)
echo %date% %time% factor training finished, re-evaluation starts >> build\queue.log
copy /Y results\dol_factor.txt results\dol_factor_trainlog.txt >nul
build\exp_dol_f2.exe factor > results\dol_factor.txt 2>&1
echo %date% %time% factor re-evaluation done >> build\queue.log
build\exp_dol_f2.exe late 500 > results\dol_late.txt 2>&1
echo %date% %time% late done >> build\queue.log

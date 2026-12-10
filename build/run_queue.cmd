@echo off
rem Supplementary experiments (12-08): conditioning control, box lower bound, training seeds.
rem Uses a copy of the program so that exp_dol.exe can be rebuilt while this runs.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% cond start > build\queue.log
build\exp_dol_run.exe cond > results\dol_cond.txt 2>&1
echo %date% %time% cond done %errorlevel% >> build\queue.log
build\exp_dol_run.exe box > results\dol_box.txt 2>&1
echo %date% %time% box done %errorlevel% >> build\queue.log
build\exp_dol_run.exe seeds 6 > results\dol_seeds6.txt 2>&1
echo %date% %time% seeds6 done %errorlevel% >> build\queue.log
build\exp_dol_run.exe seeds 8 > results\dol_seeds.txt 2>&1
echo %date% %time% seeds8 done %errorlevel% >> build\queue.log

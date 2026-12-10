@echo off
rem The four factor cells with two more training seeds each (8 trainings); weights in results\seeds\tm05_*_7101.txt, _7201.txt.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% factorseeds start >> build\queue.log
build\exp_dol_fs.exe factorseeds 2 > results\dol_factor_seeds.txt 2>&1
echo %date% %time% factorseeds done %errorlevel% >> build\queue.log

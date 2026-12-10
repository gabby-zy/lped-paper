@echo off
rem Re-evaluation of the four factor cells with all trained weights (loaded, no training) after adding the reference
rem line "constant at the box lower bound". The first output (with the training log) is kept as dol_factor_seeds_trainlog.txt.
cd /d C:\Users\AMD\Desktop\paper
if not exist results\dol_factor_seeds_trainlog.txt copy /Y results\dol_factor_seeds.txt results\dol_factor_seeds_trainlog.txt >nul
echo %date% %time% factorseeds re-evaluation start >> build\queue.log
build\exp_dol.exe eval quick > build\regress_eval_quick.txt 2>&1
build\exp_dol.exe factorseeds 2 > build\factor_seeds_new.txt 2>&1
echo %date% %time% factorseeds re-evaluation done %errorlevel% >> build\queue.log

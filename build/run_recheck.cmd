@echo off
rem Full re-run of the main comparison (Table 1) and of the scenarios (Table 3) with the final code, for comparison
rem with results\dol_eval.txt and results\dol_gen.txt (both written before the later changes of code\dol.hpp).
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% recheck eval start >> build\queue.log
build\exp_dol_rc.exe eval > build\recheck_eval.txt 2>&1
echo %date% %time% recheck eval done >> build\queue.log
build\exp_dol_rc.exe gen > build\recheck_gen.txt 2>&1
echo %date% %time% recheck gen done >> build\queue.log

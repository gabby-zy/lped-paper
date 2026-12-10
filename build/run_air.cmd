@echo off
rem Second real-data experiment (Beijing multi-site air quality, protocol in the header of code\tool_air_sites.cpp):
rem hindsight step tables (room for any step adaptation) and the full comparison on the four blocks.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% air start >> build\queue.log
if exist results\dol_oracle_air.txt del results\dol_oracle_air.txt
build\exp_dol_air.exe oracle data\air_b1.csv 4242 1 >> results\dol_oracle_air.txt 2>&1
echo %date% %time% air oracle block 1 done >> build\queue.log
build\exp_dol_air.exe azure data\air_b1.csv _air1 4242 1 > results\dol_air_b1.txt 2>&1
echo %date% %time% air comparison block 1 done >> build\queue.log
build\exp_dol_air.exe azure data\air_b2.csv _air2 4243 1 > results\dol_air_b2.txt 2>&1
echo %date% %time% air comparison block 2 done >> build\queue.log
build\exp_dol_air.exe azure data\air_b3.csv _air3 4244 1 > results\dol_air_b3.txt 2>&1
echo %date% %time% air comparison block 3 done >> build\queue.log
build\exp_dol_air.exe azure data\air_b4.csv _air4 4245 1 > results\dol_air_b4.txt 2>&1
echo %date% %time% air comparison block 4 done >> build\queue.log
build\exp_dol_air.exe oracle data\air_b2.csv 4243 1 >> results\dol_oracle_air.txt 2>&1
build\exp_dol_air.exe oracle data\air_b3.csv 4244 1 >> results\dol_oracle_air.txt 2>&1
build\exp_dol_air.exe oracle data\air_b4.csv 4245 1 >> results\dol_oracle_air.txt 2>&1
echo %date% %time% air all done >> build\queue.log

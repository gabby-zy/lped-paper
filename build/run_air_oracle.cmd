@echo off
rem Hindsight step tables for all four blocks of the air-quality experiment (the first run was cut off after block 1).
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% air oracle (all blocks) start >> build\queue.log
if exist results\dol_oracle_air.txt del results\dol_oracle_air.txt
build\exp_dol_air.exe oracle data\air_b1.csv 4242 1 >> results\dol_oracle_air.txt 2>&1
build\exp_dol_air.exe oracle data\air_b2.csv 4243 1 >> results\dol_oracle_air.txt 2>&1
build\exp_dol_air.exe oracle data\air_b3.csv 4244 1 >> results\dol_oracle_air.txt 2>&1
build\exp_dol_air.exe oracle data\air_b4.csv 4245 1 >> results\dol_oracle_air.txt 2>&1
echo %date% %time% air oracle (all blocks) done >> build\queue.log

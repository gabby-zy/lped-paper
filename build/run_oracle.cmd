@echo off
rem Hindsight step tables (upper estimates of the gain of any step adaptation) and the box control lines.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% oracle start >> build\queue.log
build\exp_dol_or.exe box > results\dol_box.txt 2>&1
echo %date% %time% box rerun done >> build\queue.log
build\exp_dol_or.exe oracle data\azure_llm_2024_sites.csv 4242 > results\dol_oracle_azure.txt 2>&1
build\exp_dol_or.exe oracle data\azure_sites_s2.csv 4242 >> results\dol_oracle_azure.txt 2>&1
build\exp_dol_or.exe oracle data\azure_sites_s3.csv 4243 >> results\dol_oracle_azure.txt 2>&1
build\exp_dol_or.exe oracle data\azure_sites_s4.csv 4244 >> results\dol_oracle_azure.txt 2>&1
build\exp_dol_or.exe oracle data\azure_sites_s5.csv 4245 >> results\dol_oracle_azure.txt 2>&1
echo %date% %time% oracle azure done >> build\queue.log
build\exp_dol_or.exe oracle synth 16 > results\dol_oracle_synth.txt 2>&1
echo %date% %time% oracle synth done >> build\queue.log

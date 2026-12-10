@echo off
rem Azure LLM trace with longer slots (5 and 15 minutes; the one-minute site file of routing 1 is aggregated):
rem how much room is there for any step adaptation (hindsight step tables)? Also a regression run of the one-minute case.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% coarse-slot oracle start >> build\queue.log
build\exp_dol_cs.exe eval quick > build\regress_eval_quick.txt 2>&1
build\exp_dol_cs.exe oracle data\azure_llm_2024_sites.csv 4242 -15 > results\dol_oracle_azure_15min.txt 2>&1
build\exp_dol_cs.exe oracle data\azure_llm_2024_sites.csv 4242 -5 > results\dol_oracle_azure_5min.txt 2>&1
echo %date% %time% coarse-slot oracle 5 and 15 min done >> build\queue.log
build\exp_dol_cs.exe oracle data\azure_llm_2024_sites.csv 4242 1 > build\regress_oracle_1min.txt 2>&1
echo %date% %time% coarse-slot oracle regression done >> build\queue.log

@echo off
rem Azure trace with 10-second slots (6 slots per minute): same routing (seed 1) and graph as the main Azure experiment.
cd /d C:\Users\AMD\Desktop\paper
echo %date% %time% azure 10s start >> build\queue.log
build\tool_azure_sites.exe data\raw\AzureLLMInferenceTrace_code_1week.csv data\raw\AzureLLMInferenceTrace_conv_1week.csv build\azure_sites_1min_check.csv 1 1 > build\azure_tool_check.log 2>&1
fc /b data\azure_llm_2024_sites.csv build\azure_sites_1min_check.csv > build\azure_tool_fc.log 2>&1
echo %date% %time% tool regression: fc errorlevel %errorlevel% >> build\queue.log
build\tool_azure_sites.exe data\raw\AzureLLMInferenceTrace_code_1week.csv data\raw\AzureLLMInferenceTrace_conv_1week.csv data\azure_sites_10s.csv 1 6 > build\azure_tool_10s.log 2>&1
echo %date% %time% 10s site file written >> build\queue.log
build\exp_dol_az10.exe azure data\azure_sites_10s.csv _10s 4242 6 > results\dol_azure_10s.txt 2>&1
echo %date% %time% azure 10s main done >> build\queue.log
build\exp_dol_az10.exe oracle data\azure_sites_10s.csv 4242 6 > results\dol_oracle_azure_10s.txt 2>&1
echo %date% %time% azure 10s oracle done >> build\queue.log

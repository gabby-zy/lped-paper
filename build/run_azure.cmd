@echo off
rem Azure trace experiment repeated with four other random routings (seeds 2..5) and communication graphs.
cd /d C:\Users\AMD\Desktop\paper
for %%s in (2 3 4 5) do (
  echo %date% %time% azure seed %%s start >> build\queue.log
  if not exist data\azure_sites_s%%s.csv build\tool_azure_sites.exe data\raw\AzureLLMInferenceTrace_code_1week.csv data\raw\AzureLLMInferenceTrace_conv_1week.csv data\azure_sites_s%%s.csv %%s > build\azure_tool_s%%s.log 2>&1
  build\exp_dol_az.exe azure data\azure_sites_s%%s.csv _s%%s 424%%s > results\dol_azure_s%%s.txt 2>&1
)
echo %date% %time% azure seeds done >> build\queue.log

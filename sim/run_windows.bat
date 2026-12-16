@echo off
rem Runs the simulation on Windows using all but one core, then the summaries.
rem Usage: double-click (runs all schemes), or from a Command Prompt:
rem        run_windows.bat main        (or sensitivity, rare, bias_n, heavy, all)
rem        run_windows.bat main quick  (smoke test)
setlocal
cd /d "%~dp0"
set OMP_NUM_THREADS=1
set OPENBLAS_NUM_THREADS=1
rem Use the newest R installed under C:\Program Files\R, or edit RS below.
set "RS="
for /d %%d in ("C:\Program Files\R\R-*") do set "RS=%%d\bin\Rscript.exe"
if not exist "%RS%" (
  echo Rscript.exe not found. Edit the RS line in run_windows.bat to point to it.
  pause
  exit /b 1
)
set "SCHEME=%~1"
if "%SCHEME%"=="" set "SCHEME=all"
echo Using %RS%
echo Running scheme %SCHEME%. Progress is written to sim_log_%SCHEME%.txt
"%RS%" sim_run.R %SCHEME% %2 > "sim_log_%SCHEME%.txt" 2>&1
"%RS%" sim_summarise.R %SCHEME% %2 >> "sim_log_%SCHEME%.txt" 2>&1
echo Finished. See sim_log_%SCHEME%.txt and the results folder.
pause

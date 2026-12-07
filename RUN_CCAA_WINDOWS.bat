@echo off
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 goto pythoncmd
py -3 run_research.py
goto finish
:pythoncmd
python run_research.py
:finish
if errorlevel 1 echo Execution failed. Check the error above.
pause

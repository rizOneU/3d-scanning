@echo off
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
  echo Set up Python first using the instructions in README.md.
  pause
  exit /b 1
)
if "%~1"=="" (
  ".venv\Scripts\python.exe" launch_gui.py
) else (
  ".venv\Scripts\python.exe" launch_gui.py "%~1"
)
pause

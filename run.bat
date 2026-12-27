@echo off
cd /d "%~dp0"
set "PY="
if exist .venv\Scripts\python.exe (set "PY=.venv\Scripts\python.exe") else (
  python -m venv .venv || py -m venv .venv
  .venv\Scripts\python -m pip install --quiet biopython
  set "PY=.venv\Scripts\python.exe"
)
start "" /b %PY% server.py >nul 2>&1
timeout /t 2 /nobreak >nul
start http://localhost:8000

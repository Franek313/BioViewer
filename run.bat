@echo off
cd /d "%~dp0"
set "PY="
if exist .venv\Scripts\python.exe set "PY=.venv\Scripts\python.exe"
if not defined PY set "PY=python"
start "" /b %PY% server.py >nul 2>&1
timeout /t 2 /nobreak >nul
start http://localhost:8000

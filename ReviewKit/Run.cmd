@echo off
cd /d "%~dp0"
py -3.12 -B run.py
if errorlevel 1 exit /b 1

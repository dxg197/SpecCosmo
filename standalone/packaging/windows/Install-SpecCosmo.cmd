@echo off
setlocal enabledelayedexpansion
title SpecCosmo -- installer

REM =====================================================================================
REM  DOUBLE-CLICK THIS FILE. That is the whole interface.
REM
REM  WHY A .cmd AND NOT THE .ps1 DIRECTLY: Windows does not RUN a .ps1 on double-click --
REM  it OPENS IT IN NOTEPAD. There is no setting a normal user is expected to change to
REM  make that different, so a PowerShell script can never be the clickable thing. This
REM  wrapper is the clickable thing: it elevates itself, finds the archive, runs the
REM  script with the execution policy bypassed for that one process only, and holds the
REM  window open so the output is readable afterwards.
REM =====================================================================================

cd /d "%~dp0"

REM ---- elevate if we are not already administrator -----------------------------------
REM  `net session` fails for a non-elevated user and is the standard probe. WSL2
REM  installation needs administrator; everything after it does not, but re-prompting
REM  halfway through an install is worse than asking once at the start.
net session >nul 2>&1
if %errorlevel% neq 0 (
  echo Requesting administrator rights...
  powershell -NoProfile -ExecutionPolicy Bypass -Command "Start-Process -FilePath '%~f0' -Verb RunAs -WorkingDirectory '%~dp0'"
  exit /b
)

if not exist "%~dp0install_windows.ps1" (
  echo.
  echo   x install_windows.ps1 is not in this folder.
  echo     Keep this file next to install_windows.ps1, wsl_setup.sh and the
  echo     speccosmo-...-src.tar.gz archive - unzip the whole bundle first.
  echo.
  pause
  exit /b 1
)

powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_windows.ps1" %*
set RC=%errorlevel%

echo.
if %RC% neq 0 (
  echo   The installer stopped. A full transcript is at:
  echo     %USERPROFILE%\speccosmo-install-log.txt
  echo   Send that one file back -- it already contains the machine state.
) else (
  echo   Finished. If Windows asked to restart, restart and double-click this file again.
)
echo.
pause
exit /b %RC%

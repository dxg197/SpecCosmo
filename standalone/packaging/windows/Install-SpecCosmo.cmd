@echo off
setlocal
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
REM  fltmc needs administrator and, unlike net session, does not depend on the Server
REM  service, which hardened PCs disable. WSL2 installation needs administrator; asking once
REM  at the start beats re-prompting halfway. The elevated copy gets --elevated, so it can
REM  never ask again in a loop. Its own path goes through an environment variable, not
REM  through the command text, so an apostrophe or ampersand in a folder name is harmless.
set "SC_SELF=%~f0"
fltmc >nul 2>&1
if errorlevel 1 (
  if /i "%~1"=="--elevated" (
    echo   Could not get administrator rights. Nothing was installed.
    pause
    exit /b 1
  )
  echo Requesting administrator rights...
  echo   Click Yes in the Windows prompt. The installer then runs in a NEW window;
  echo   this one closes.
  powershell -NoProfile -ExecutionPolicy Bypass -Command "Start-Process -FilePath $env:SC_SELF -Verb RunAs -ArgumentList '--elevated'"
  if errorlevel 1 (
    echo.
    echo   Administrator rights were not granted, so nothing was installed.
    echo   Double-click Install-SpecCosmo.cmd again and choose Yes when Windows asks.
    echo.
    pause
  )
  exit /b
)

if not exist "%~dp0install_windows.ps1" (
  echo.
  echo   x install_windows.ps1 is not in this folder.
  echo     Keep this file next to install_windows.ps1, wsl_setup.sh and the
  echo     speccosmo-...-src.tar.gz archive.
  echo     If you opened it inside the zip, right-click the zip, choose Extract All,
  echo     and double-click Install-SpecCosmo.cmd in the extracted folder.
  echo.
  pause
  exit /b 1
)

powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_windows.ps1"
set RC=%errorlevel%

echo.
echo   ==================================================================================
if %RC% equ 0 goto :ok
if %RC% equ 3 goto :restart
if %RC% equ 4 goto :ubuntu
echo   THE INSTALL DID NOT FINISH. The reason is in red above.
echo   A full transcript is at:  %USERPROFILE%\speccosmo-install-log.txt
echo   Send that one file back; it already contains the machine state.
goto :result
:ok
echo   FINISHED: SpecCosmo is installed. Start it from the SpecCosmo shortcut
echo   on the Desktop or in the Start menu.
goto :result
:restart
echo   PART 1 DONE -- RESTART WINDOWS NOW. After you sign in again, the installer
echo   starts by itself and carries on. Nothing has gone wrong.
goto :result
:ubuntu
echo   ONE MORE STEP: open Ubuntu from the Start menu, choose a Linux user name and
echo   password, type  exit , then double-click Install-SpecCosmo.cmd again.
:result
echo   ==================================================================================
echo.
REM  The same result in a dialog that stays on top, with the next action on a button:
REM  start SpecCosmo, restart now, open Ubuntu, or open the log.
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install_windows.ps1" -Result %RC%
echo   You can read everything above. Press any key to close this window.
pause >nul
exit /b %RC%

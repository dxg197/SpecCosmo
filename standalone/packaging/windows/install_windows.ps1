<#
.SYNOPSIS
    One-command SpecCosmo install on Windows, via WSL2 (Ubuntu 24.04).

.DESCRIPTION
    SpecCosmo is an MPI program built on FFTW-MPI and HDF5 with a Fortran/C code base. Inside WSL2
    it is built with Ubuntu's own packages -- the same build that is tested on Linux -- and runs at
    native speed. The GUI (Tk) opens as a normal Windows window through WSLg.

    Steps: check Windows and the WSL2 optional components, install WSL2 + Ubuntu if needed, verify
    the source archive against SHA256SUMS.txt, install the Ubuntu packages (as root inside WSL, so
    there is no sudo prompt), build SpecCosmo as your WSL user, run a 2-iteration test, and add
    Start Menu and Desktop shortcuts for the GUI.

    Adapted from the Aufbau Windows installer, whose rules are kept here because each one was
    found on a real machine:
      * this file contains NO backtick (PowerShell's escape character; one stray backtick made a
        whole file fail to parse, blamed on its last line);
      * bash code never travels as a 'bash -lc' argument -- wsl.exe re-parses it and eats inner
        double quotes -- it is written to a file with LF endings and run as 'bash FILE';
      * wsl.exe output is streamed with Out-Host, never captured (a captured sudo prompt hung an
        install with nothing on screen);
      * the whole run is transcribed, and a failure collects the machine state into that file.

.PARAMETER Archive
    speccosmo-<version>-src.tar.gz. If omitted it is looked for beside this script, then in
    Downloads and on the Desktop (newest wins).

.PARAMETER Sums
    SHA256SUMS.txt. Default: beside this script, then beside the archive.

.PARAMETER NoVerify
    Skip the checksum verification. Only for an archive verified some other way.

.PARAMETER Distro
    WSL distribution. Default Ubuntu-24.04 (the tested Linux build).

.PARAMETER SkipCheck
    Skip the 2-iteration test run after the build.

.PARAMETER Diagnose
    Only collect diagnostics; install nothing.

.NOTES
    STATUS: first real run 2026-12-20 on Windows 11 build 26300 got through the packages and then
    failed on a bundle kept on a USB drive WSL had not mounted (fixed: the archive is staged on
    the system drive). wsl_setup.sh is tested in Ubuntu, Fedora and Debian containers. Treat the
    first install on each kind of machine as a test and keep the log.
#>
[CmdletBinding()]
param(
    [string]$Archive = "",
    [string]$Distro  = "Ubuntu-24.04",
    [string]$Sums    = "",
    [switch]$NoVerify,
    [switch]$SkipWslInstall,
    [switch]$SkipCheck,
    [switch]$Diagnose,
    [int]$Result = -1
)

$ErrorActionPreference = "Stop"
# Exit codes, read by Install-SpecCosmo.cmd: 0 installed, 1 failed (see the log),
# 3 Windows must restart (the installer is queued to run again after sign-in),
# 4 Ubuntu's first-run setup must be finished, then run the installer again.
$ExitRestart = 3
$ExitFinishUbuntu = 4
$env:WSL_UTF8 = 1 # make wsl.exe emit UTF-8 rather than UTF-16 with embedded NULs
$Here = Split-Path -Parent $PSCommandPath
# wsl.exe translates the CURRENT folder into Linux on every call, and prints "Failed to translate"
# when it cannot: the .cmd starts in the bundle folder, which can be on a drive WSL does not mount
# (a USB stick). Work from the profile folder instead, which is on a drive WSL does mount.
# Paths given by hand on the command line are made absolute first, against the folder it started in.
if ($Archive -and (Test-Path -LiteralPath $Archive)) { $Archive = (Resolve-Path -LiteralPath $Archive).ProviderPath }
if ($Sums -and (Test-Path -LiteralPath $Sums)) { $Sums = (Resolve-Path -LiteralPath $Sums).ProviderPath }
try { Set-Location -LiteralPath $env:USERPROFILE; [Environment]::CurrentDirectory = $env:USERPROFILE } catch { }

$LogPath = Join-Path $env:USERPROFILE "speccosmo-install-log.txt"
$LauncherVbs = Join-Path (Join-Path $env:LOCALAPPDATA "SpecCosmo") "speccosmo-launch.vbs"

# -Result N: Install-SpecCosmo.cmd calls this after the install with the exit code, to show the
# outcome in a dialog that stays on top. The console text alone is easy to miss: the window can be
# behind others, scrolled, or closed with one key press.
if ($PSBoundParameters.ContainsKey("Result")) {
    # no desktop to show a dialog on (SSH, a service): the console text is all there is
    if (-not [Environment]::UserInteractive) { exit 0 }
    $sh = New-Object -ComObject WScript.Shell
    $t = "SpecCosmo installer"
    $nl = [string][char]10
    # Popup flags: 4 Yes/No, 0 OK; 64 information, 48 warning, 16 error; 4096 stay on top. Yes = 6.
    switch ($Result) {
        0 {
            $a = $sh.Popup("SpecCosmo is installed.$($nl)$($nl)Start it any time from the SpecCosmo shortcut on the Desktop or in the Start menu.$($nl)$($nl)Start SpecCosmo now?", 0, $t, 4 + 64 + 4096)
            if ($a -eq 6) {
                # Explorer starts the shortcut as the normal user; started from here, the GUI
                # would inherit this elevated window's administrator rights.
                $lnk = Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs\SpecCosmo.lnk"
                if (Test-Path -LiteralPath $lnk) { Start-Process -FilePath "explorer.exe" -ArgumentList ('"' + $lnk + '"') }
                else { [void]$sh.Popup("The SpecCosmo shortcut was not found. Start the GUI from a terminal:  wsl -d $Distro -- speccosmo-gui", 0, $t, 48 + 4096) }
            }
        }
        3 {
            $resume = "After you sign in again, double-click Install-SpecCosmo.cmd again to carry on."
            try {
                $ro = Get-ItemProperty -Path "HKCU:\Software\Microsoft\Windows\CurrentVersion\RunOnce" -Name "SpecCosmoInstall" -ErrorAction Stop
                if ($ro.SpecCosmoInstall) { $resume = "After you sign in again, the installer starts by itself and carries on." }
            } catch { }
            $a = $sh.Popup("Part 1 is done: Windows must RESTART to finish setting up WSL (the Linux layer SpecCosmo runs in).$($nl)$($nl)$resume Nothing has gone wrong.$($nl)$($nl)Save your work in other programs, then click Yes to restart now (or No to restart later yourself).", 0, $t, 4 + 48 + 4096)
            if ($a -eq 6) { & shutdown.exe /r /t 15 /c "Restarting to finish the SpecCosmo install. It continues after you sign in." }
        }
        4 {
            $a = $sh.Popup("One more step before SpecCosmo can be built: Ubuntu needs a Linux user name and password (they do not have to match Windows).$($nl)$($nl)Click Yes to open Ubuntu now. Type a user name and a password when it asks, then type  exit  and press Enter. Then double-click Install-SpecCosmo.cmd again.$($nl)$($nl)If Ubuntu opens at a prompt ending in # without asking for a name, type  adduser yourname  there instead, answer its questions, then type  exit .", 0, $t, 4 + 48 + 4096)
            if ($a -eq 6) {
                # the Store launcher (ubuntu2404.exe) runs the first-run setup; plain wsl.exe may not
                $launcher = Get-Command ($Distro.ToLower().Replace("-", "").Replace(".", "") + ".exe") -ErrorAction SilentlyContinue
                if ($launcher) { Start-Process -FilePath $launcher.Source }
                else { Start-Process -FilePath "wsl.exe" -ArgumentList @("-d", $Distro) }
            }
        }
        default {
            $a = $sh.Popup("The install did NOT finish (exit code $Result).$($nl)$($nl)The window behind this one shows the reason in red, and everything is saved in:$($nl)$LogPath$($nl)$($nl)Click Yes to open that log now. Send that one file back if you need help.", 0, $t, 4 + 16 + 4096)
            if (($a -eq 6) -and (Test-Path -LiteralPath $LogPath)) { Start-Process -FilePath "notepad.exe" -ArgumentList ('"' + $LogPath + '"') }
        }
    }
    exit 0
}

try { Start-Transcript -Path $LogPath -Force | Out-Null } catch { }
try { $Host.UI.RawUI.WindowTitle = "SpecCosmo installer" } catch { }
if (-not $Diagnose) {
    Write-Host ""
    Write-Host "  ==================================================================================" -ForegroundColor Cyan
    Write-Host "   SpecCosmo installer" -ForegroundColor Cyan
    Write-Host "  ==================================================================================" -ForegroundColor Cyan
    Write-Host "   This window shows every step (1 of 7 ... 7 of 7). The first install takes"
    Write-Host "   20 to 40 minutes, most of it compiling. Leave this window open."
    Write-Host ""
    Write-Host "   On a PC without WSL, Windows needs a restart partway through. A dialog will say"
    Write-Host "   so; after you sign in again the installer carries on by itself."
    Write-Host "   When it ends, a dialog box tells you the result and what to do next."
    Write-Host "  ==================================================================================" -ForegroundColor Cyan
}

function Say($m)  { Write-Host "  $m" }
function Step($m) {
    Write-Host ""; Write-Host "== $m" -ForegroundColor Cyan
    try { $Host.UI.RawUI.WindowTitle = "SpecCosmo installer -- $m" } catch { }
}
function Warn($m) { Write-Host "  ! $m" -ForegroundColor Yellow }
function Die($m)  {
    Write-Host "  x $m" -ForegroundColor Red
    try { Collect-Diagnostics } catch { Write-Host "  (diagnostics failed: $($_.Exception.Message))" }
    Write-Host ""
    Write-Host "  Send this ONE file back: $LogPath" -ForegroundColor Yellow
    try { Stop-Transcript | Out-Null } catch { }
    exit 1
}

# A path with a shell metacharacter is refused before it goes near WSL; the paths that do go are
# substituted as SINGLE-quoted bash literals, inside which bash expands nothing.
function Test-SafePath([string]$p) {
    $bad = @('"', "'", '$', ';', '&', '|', '<', '>', [string][char]96)
    foreach ($c in $bad) { if ($p.Contains($c)) { return $false } }
    return $true
}
# After a restart the installer has to be started again; queue it once (HKCU RunOnce runs at the
# next sign-in and deletes its own entry). The launcher re-elevates itself, so this needs no admin.
function Queue-RunAfterRestart {
    $cmdPath = Join-Path $Here "Install-SpecCosmo.cmd"
    if (-not (Test-Path -LiteralPath $cmdPath)) { return }
    try {
        $key = "HKCU:\Software\Microsoft\Windows\CurrentVersion\RunOnce"
        if (-not (Test-Path $key)) { New-Item -Path $key -Force | Out-Null }
        $val = 'cmd.exe /c ""' + $cmdPath + '""'
        New-ItemProperty -Path $key -Name "SpecCosmoInstall" -Value $val -PropertyType String -Force | Out-Null
        Say "The installer will start again by itself after you restart and sign in."
    } catch {
        Warn "could not queue the installer for after the restart ($($_.Exception.Message)); start it again by hand."
    }
}
# A restart that did not help (virtualization off in the BIOS/UEFI) must not loop: the marker
# records why it was asked for, and a second stop for the SAME reason reports the likely cause
# instead (a new machine can need two different restarts: optional components, then WSL itself).
$RestartMarker = Join-Path $env:LOCALAPPDATA "SpecCosmo\restart-pending.txt"
function Stop-ForRestart([string]$why) {
    $boot = ""
    try { $boot = (Get-CimInstance Win32_OperatingSystem -ErrorAction Stop).LastBootUpTime.ToString("s") } catch { }
    $lastWhy = ""; $lastBoot = ""
    if (Test-Path -LiteralPath $RestartMarker) {
        $parts = (Get-Content -LiteralPath $RestartMarker -Raw).Trim() -split "\|", 2
        $lastWhy = $parts[0]
        if ($parts.Count -gt 1) { $lastBoot = $parts[1] }
    }
    if (($lastWhy -eq $why) -and ($lastBoot -ne $boot)) {
        Remove-Item -LiteralPath $RestartMarker -Force -ErrorAction SilentlyContinue
        Die ("WSL2 is still not ready after a restart (step: $why). If the output above shows " +
             "0x80370102 or mentions virtualization, enable Intel VT-x / AMD-V (SVM) in the " +
             "BIOS/UEFI. Otherwise check the internet connection and that the Microsoft Store is " +
             "not blocked, then run this installer again.")
    }
    New-Item -ItemType Directory -Force -Path (Split-Path -Parent $RestartMarker) | Out-Null
    Set-Content -LiteralPath $RestartMarker -Value ($why + "|" + $boot) -Encoding ASCII
    Queue-RunAfterRestart
    try { Stop-Transcript | Out-Null } catch { }
    exit $ExitRestart
}

function BashSingleQuote([string]$v) { return "'" + $v.Replace("'", "'\''") + "'" }

# Every CAPTURED wsl.exe call goes through WslOut. Under ErrorActionPreference Stop, PowerShell 5.1
# turns a native command's stderr into a TERMINATING error even with 2>$null, so one notice from
# wsl.exe (a proxy warning, a PATH translation warning) would kill the installer. WslOut runs with
# Continue, drops stderr, strips the NULs of UTF-16 output and returns the non-empty lines.
# On Windows 11 24H2 and later, wsl.exe in System32 is a stub until the WSL package is installed:
# run without --install it asks "press any key to install" and waits 60 s, invisibly if captured.
# Real WSL is the Store/MSI package in Program Files, or the inbox WSL of older builds.
function Test-WslReal {
    return ((Test-Path (Join-Path $env:ProgramFiles "WSL\wsl.exe")) -or
            ([System.Environment]::OSVersion.Version.Build -lt 26100))
}

function WslOut([string[]]$wslArgs) {
    $prev = $ErrorActionPreference; $ErrorActionPreference = "Continue"
    try { $lines = @(& wsl.exe @wslArgs 2>$null) } catch { $lines = @() }
    $ErrorActionPreference = $prev
    return @($lines | ForEach-Object { ([string]$_ -replace "\0", "").Trim() } | Where-Object { $_ -ne "" })
}

# A Windows path never travels as a wsl.exe ARGUMENT: PowerShell double-quotes an argument that
# contains a space and wsl.exe hands the raw command line to the shell, so a bundle under
# "OneDrive - Org" or "SpecCosmo-1.2.0-Windows (1)" arrived mangled. WSLENV with the /p flag
# translates the path itself on the way into Linux.
function ToWslPath([string]$winPath) {
    $prevP = $env:SC_WINPATH; $prevW = $env:WSLENV
    $env:SC_WINPATH = $winPath
    if ($env:WSLENV) { $env:WSLENV = "SC_WINPATH/p:" + $env:WSLENV } else { $env:WSLENV = "SC_WINPATH/p" }
    # @( ) is load-bearing: a function's one-element array arrives as a plain string, and [-1]
    # of a string is its last CHARACTER, not its last line
    try { $p = @(WslOut @("-d", $Distro, "--", "printenv", "SC_WINPATH")) }
    finally { $env:SC_WINPATH = $prevP; $env:WSLENV = $prevW }
    if ($p.Count -eq 0) { return "" }
    return [string]$p[-1]
}

function RunInWsl([string]$body, [string]$label, [switch]$AsRoot) {
    # written to a file with LF endings and run as 'bash FILE' (see .DESCRIPTION)
    $tmp = Join-Path $env:TEMP ("speccosmo_" + $label + "_" + [guid]::NewGuid().ToString("N") + ".sh")
    [IO.File]::WriteAllText($tmp, ($body -replace "\r", ""), (New-Object Text.UTF8Encoding $false))
    try {
        $wp = ToWslPath $tmp
        if (-not $wp) { Warn "wslpath returned nothing for $tmp"; return 127 }
        Say "running $label inside $Distro"
        $prevEAP = $ErrorActionPreference
        $ErrorActionPreference = "Continue"
        if ($AsRoot) { & wsl.exe -d $Distro --user root -- bash $wp 2>&1 | Out-Host }
        else         { & wsl.exe -d $Distro -- bash $wp 2>&1 | Out-Host }
        $rc = $LASTEXITCODE
        $ErrorActionPreference = $prevEAP
        return $rc
    } finally {
        Remove-Item $tmp -ErrorAction SilentlyContinue
    }
}

# wsl_setup.sh is copied into the Linux home (LF endings forced) and run from there, so its own
# path never has to survive wsl.exe argument parsing and a CRLF copy cannot break bash.
$SetupWsl = ""
function Install-SetupScript {
    $src = Join-Path $Here "wsl_setup.sh"
    if (-not (Test-Path -LiteralPath $src)) { Die "wsl_setup.sh is not beside this script ($Here)." }
    $body = (Get-Content -LiteralPath $src -Raw)
    $copy = @'
set -e
mkdir -p "$HOME/speccosmo"
cat > "$HOME/speccosmo/wsl_setup.sh" <<'SPECCOSMO_SETUP_EOF'
__BODY__
SPECCOSMO_SETUP_EOF
chmod +x "$HOME/speccosmo/wsl_setup.sh"
echo "setup script: $HOME/speccosmo/wsl_setup.sh"
'@
    $rc = RunInWsl ($copy.Replace("__BODY__", ($body -replace "\r", ""))) "copy-setup"
    if ($rc -ne 0) { Die "could not copy wsl_setup.sh into WSL (exit $rc)" }
    $script:SetupWsl = "~/speccosmo/wsl_setup.sh"
}

function Collect-Diagnostics {
    Write-Host ""
    Write-Host "== Collecting diagnostics" -ForegroundColor Cyan
    Write-Host "-- windows"
    Write-Host "   build      $([System.Environment]::OSVersion.Version)"
    Write-Host "   powershell $($PSVersionTable.PSVersion) $($PSVersionTable.PSEdition)"
    Write-Host "   script     $PSCommandPath"
    Write-Host "   distro     $Distro"
    Write-Host "   archive    $Archive"
    if (-not (Test-WslReal)) {
        Write-Host "-- wsl"
        Write-Host "   (WSL is not installed yet)"
        return
    }
    Write-Host "-- wsl"
    try { wsl.exe -l -v 2>&1 | ForEach-Object { Write-Host "   $_" } } catch { Write-Host "   <wsl -l -v failed>" }
    try { wsl.exe --status 2>&1 | ForEach-Object { Write-Host "   $_" } } catch { Write-Host "   <wsl --status failed>" }
    Write-Host "-- linux"
    $probe = @'
if [ -x "$HOME/speccosmo/wsl_setup.sh" ]; then bash "$HOME/speccosmo/wsl_setup.sh" diag
else echo "(wsl_setup.sh not installed yet)"; uname -a; (. /etc/os-release && echo "$PRETTY_NAME"); df -h "$HOME" | tail -1; fi
'@
    RunInWsl $probe "diag" | Out-Null
}

if ($Diagnose) {
    Step "Diagnostics only -- nothing will be installed"
    Collect-Diagnostics
    Write-Host ""
    Write-Host "  Send this file back: $LogPath" -ForegroundColor Yellow
    try { Stop-Transcript | Out-Null } catch { }
    exit 0
}

# ---- the account -----------------------------------------------------------------------------------
# WSL distros, the shortcuts, the log and the RunOnce entry all belong to the account this elevated
# process runs as. If UAC was answered with a DIFFERENT administrator's password, that is not the
# person at the desk, and the install would land in the wrong account.
try {
    $console = (Get-CimInstance Win32_ComputerSystem -ErrorAction Stop).UserName
    $me = $env:USERDOMAIN + "\" + $env:USERNAME
    if ($console -and ($console -ne $me)) {
        Die ("this installer is running as $me but $console is signed in. WSL and SpecCosmo are " +
             "per-user, so they would be installed for $me. Sign in as an administrator account " +
             "and run it there, or ask IT to make $console a local administrator for the install.")
    }
} catch { }

# ---- Windows and WSL2 ----------------------------------------------------------------------------
Step "Step 1 of 7: checking Windows and WSL"
$build = [System.Environment]::OSVersion.Version.Build
if ($build -lt 19041) {
    Die ("Windows build $build is too old for WSL2 (19041+ required). Update Windows, or run " +
         "SpecCosmo on a Linux or macOS machine.")
}
Say "Windows build $build -- WSL2 capable"
if ($build -lt 22000) {
    Warn "Windows 10: the GUI needs WSLg, which comes with the Store version of WSL (wsl --update)."
}

# WSL2 needs BOTH optional components. 'wsl --install' can finish with one of them still off
# (in-place upgrades, managed images), and WSL then falls back to v1 with a confusing message.
function Ensure-WslFeatures {
    Say "Checking the Windows optional components WSL2 needs"
    $needReboot = $false
    foreach ($f in @("Microsoft-Windows-Subsystem-Linux", "VirtualMachinePlatform")) {
        $state = $null
        try { $state = (Get-WindowsOptionalFeature -Online -FeatureName $f -ErrorAction Stop).State }
        catch { Warn "could not query $f ($($_.Exception.Message))" }
        if ($state -eq "Enabled") { Say "$f : enabled"; continue }
        Say "$f : $state -- enabling"
        $prevEAP = $ErrorActionPreference; $ErrorActionPreference = "Continue"
        & dism.exe /online /enable-feature /featurename:$f /all /norestart 2>&1 |
            ForEach-Object { Write-Host "    $_" }
        $ErrorActionPreference = $prevEAP
        $needReboot = $true
    }
    if ($needReboot) {
        Step "RESTART REQUIRED"
        Say "Windows has to restart before WSL2 can work."
        Say "Restart Windows; the installer picks up where it left off."
        Say ""
        Say "If it still fails after the restart, virtualization is off in the BIOS/UEFI:"
        Say "enable Intel VT-x / AMD-V (SVM, Virtualization Technology) there."
        Stop-ForRestart "features"
    }
}
Ensure-WslFeatures

function Get-Distros { return @(WslOut @("--list", "--quiet")) }
# the distros are listed only when real WSL is there (see Test-WslReal)
$haveDistros = @()
if (Test-WslReal) { $haveDistros = @(Get-Distros) }
Step "Step 2 of 7: Ubuntu ($Distro) for WSL"
if ($haveDistros -notcontains $Distro) {
    Say "Installing $Distro."
    Say "Ubuntu downloads (about 500 MB) and then asks for a NEW Linux user name and password."
    Say "They are only for Linux; they do not have to match Windows. If you then see a Linux"
    Say "prompt ending in a dollar sign, type  exit  and press Enter to carry on."
    # NOT piped or captured: Ubuntu's first-run setup prompts for a user name on this console, and a
    # prompt without a newline would stay invisible behind a pipe (the Aufbau sudo hang).
    $prev = $ErrorActionPreference; $ErrorActionPreference = "Continue"
    & wsl.exe --install -d $Distro
    $instRc = $LASTEXITCODE
    $ErrorActionPreference = $prev
    $registered = $false
    if (Test-WslReal) {
        $registered = (@(Get-Distros) -contains $Distro)
        # Windows 10 (inbox WSL) returns at once and runs the Ubuntu setup in a SECOND window.
        if ((-not $registered) -and ($instRc -eq 0) -and ($build -lt 22000)) {
            Say "waiting for the Ubuntu setup; if a second window opened, finish it there"
            $deadline = (Get-Date).AddMinutes(4)
            while ((-not $registered) -and ((Get-Date) -lt $deadline)) {
                Start-Sleep -Seconds 5
                $registered = (@(Get-Distros) -contains $Distro)
            }
        }
    }
    if (-not $registered) {
        Step "RESTART REQUIRED"
        Say "$Distro is not registered yet (wsl --install exit $instRc). That is normal the first time"
        Say "WSL is installed: Windows has to restart before Ubuntu can be set up."
        Say "If the output above says 0x80370102 or mentions virtualization, enable Intel VT-x /"
        Say "AMD-V (SVM) in the BIOS/UEFI first."
        if ($instRc -ne 0) {
            Say ""
            Say "wsl --install reported an error (exit $instRc). If the text above says the download"
            Say "failed or the Microsoft Store is blocked, fix the internet connection or ask IT first;"
            Say "a restart alone will not help then."
        }
        Stop-ForRestart "distro"
    }
}
Say "$Distro is present"
Remove-Item -LiteralPath $RestartMarker -Force -ErrorAction SilentlyContinue

# A distro whose first-run setup was skipped or closed runs as root: the build would land in /root
# and the GUI would run as root. Ask for the setup instead.
$wslUid = (@(WslOut @("-d", $Distro, "--", "id", "-u")) + @(""))[0]
if (($wslUid -eq "0") -and ($build -lt 22000)) {
    # Windows 10: the distro registers before the user name is typed in its setup window
    Say "waiting for the Ubuntu user to be created in the other window (up to 3 minutes)..."
    $deadline = (Get-Date).AddMinutes(3)
    while (($wslUid -eq "0") -and ((Get-Date) -lt $deadline)) {
        Start-Sleep -Seconds 5
        $wslUid = (@(WslOut @("-d", $Distro, "--", "id", "-u")) + @(""))[0]
    }
}
if ($wslUid -eq "0") {
    Step "FINISH THE UBUNTU SETUP"
    Say "$Distro has no Linux user yet. Open Ubuntu from the Start menu, choose a user name and"
    Say "password when it asks, type  exit , then double-click Install-SpecCosmo.cmd again."
    try { Stop-Transcript | Out-Null } catch { }
    exit $ExitFinishUbuntu
}

$prevEAP = $ErrorActionPreference; $ErrorActionPreference = "Continue"
$sv = & wsl.exe --set-version $Distro 2 2>&1
$ErrorActionPreference = $prevEAP
if ("$sv" -match "optional component|WSL1|not enabled|0x8007019e") {
    foreach ($l in $sv) { Write-Host "    $l" }
    Die ("WSL is still missing an optional component. Restart Windows and run this installer " +
         "again. If it persists, enable Intel VT-x / AMD-V in the BIOS/UEFI.")
}
$arch = (@(WslOut @("-d", $Distro, "--", "uname", "-m")) + @("unknown"))[0]
Say "WSL runs $arch Linux (SpecCosmo is built from source, so x86_64 and arm64 both work)"

# ---- the source archive ------------------------------------------------------------------------
if (-not $Archive) {
    Say "Looking for the source archive"
    $seen = @()
    foreach ($d in @($Here, (Join-Path $env:USERPROFILE "Downloads"), (Join-Path $env:USERPROFILE "Desktop"))) {
        if ($d -and (Test-Path $d)) {
            $seen += @(Get-ChildItem -Path $d -Filter "speccosmo-*-src.tar.gz" -ErrorAction SilentlyContinue)
        }
    }
    if ($seen.Count -gt 0) {
        $Archive = ($seen | Sort-Object LastWriteTime -Descending)[0].FullName
        Say "found: $Archive"
        if ($seen.Count -gt 1) { Warn "$($seen.Count) archives found; using the newest" }
    }
}
if (-not $Archive) {
    Die ("no speccosmo-<version>-src.tar.gz beside this script, in Downloads or on the Desktop. " +
         "Keep the files of the SpecCosmo Windows bundle together, or pass -Archive PATH.")
}
if (-not (Test-Path -LiteralPath $Archive)) { Die "archive not found: $Archive" }
$Archive = (Resolve-Path -LiteralPath $Archive).ProviderPath
if ($Archive.StartsWith("\\") -or ((Get-PSDrive -Name $Archive.Substring(0, 1) -ErrorAction SilentlyContinue).DisplayRoot)) {
    Die ("the bundle is on a network location ($Archive). Copy the whole SpecCosmo folder to a " +
         "local disk, for example C:\SpecCosmo\, and run the installer from there.")
}
if (-not (Test-SafePath $Archive)) {
    Die ("the archive path contains a quote, dollar sign, backtick, semicolon, ampersand, pipe or " +
         "angle bracket: $Archive. Move it to a plain path (for example C:\SpecCosmo\) and run again.")
}

Step "Step 3 of 7: verifying the downloaded files"
if ($NoVerify) {
    Warn "CHECKSUM VERIFICATION SKIPPED (-NoVerify)."
} else {
    if (-not $Sums) {
        foreach ($c in @((Join-Path $Here "SHA256SUMS.txt"), (Join-Path (Split-Path -Parent $Archive) "SHA256SUMS.txt"))) {
            if (Test-Path -LiteralPath $c) { $Sums = $c; break }
        }
    }
    if (-not $Sums -or -not (Test-Path -LiteralPath $Sums)) {
        Die ("no SHA256SUMS.txt beside this script or the archive. Keep it with the bundle, pass " +
             "-Sums PATH, or (only for an archive verified another way) -NoVerify.")
    }
    $table = @{}
    foreach ($ln in (Get-Content -LiteralPath $Sums)) {
        $parts = $ln.Trim() -split '\s+', 2
        if ($parts.Count -lt 2) { continue }
        $table[(($parts[1].TrimStart('*') -split '[\\/]')[-1]).ToLower()] = $parts[0].ToLower()
    }
    foreach ($f in @($Archive, (Join-Path $Here "wsl_setup.sh"))) {
        $base = ([IO.Path]::GetFileName($f)).ToLower()
        if (-not $table.ContainsKey($base)) { Die "$base is not listed in $Sums -- not part of this release." }
        $got = (Get-FileHash -LiteralPath $f -Algorithm SHA256).Hash.ToLower()
        if ($got -ne $table[$base]) {
            Die ("CHECKSUM MISMATCH for $base" + ": expected $($table[$base]), got $got. The file is " +
                 "corrupted, truncated or not the released one. Download the bundle again.")
        }
        Say "sha256 OK  $base"
    }
}

# ---- inside WSL ----------------------------------------------------------------------------------
Step "Step 4 of 7: installing the Ubuntu packages (compilers, Open MPI, FFTW, HDF5, Tk)"
Install-SetupScript
# as ROOT, so sudo never asks for a password the user might not see. Root's $HOME is /root, so the
# user's copy of the script is named by its absolute path.
$userHome = (@("") + @(WslOut @("-d", $Distro, "--", "printenv", "HOME")))[-1]
if (-not $userHome) { Die "could not read the WSL user's home directory" }
$rc = RunInWsl ("bash " + (BashSingleQuote ($userHome + "/speccosmo/wsl_setup.sh")) + " deps") "deps" -AsRoot
if ($rc -ne 0) { Die "the package installation failed (exit $rc); the apt output is above" }

Step "Step 5 of 7: building SpecCosmo inside $Distro"
Say "This is the long step (10 to 30 minutes). Lines scroll past while it compiles; that is normal."
# The bundle can sit on a drive WSL does not mount (a USB stick gave "Failed to translate
# 'D:\...'"), so Linux reads a copy staged under %LOCALAPPDATA%, on the system drive, which WSL
# always mounts. The source, the build and the runs then live in the Linux home, because I/O
# through /mnt/c is an order of magnitude slower.
$stageDir = Join-Path $env:LOCALAPPDATA "SpecCosmo"
New-Item -ItemType Directory -Force -Path $stageDir | Out-Null
$staged = Join-Path $stageDir ([IO.Path]::GetFileName($Archive))
$copied = $false
if ($staged -ne $Archive) {
    $sameCopy = $false
    try {
        Copy-Item -LiteralPath $Archive -Destination $staged -Force
        $copied = $true
        $sameCopy = ((Get-FileHash -LiteralPath $staged -Algorithm SHA256).Hash -eq (Get-FileHash -LiteralPath $Archive -Algorithm SHA256).Hash)
    } catch {
        Remove-Item -LiteralPath $staged -Force -ErrorAction SilentlyContinue
        Die "could not copy the archive to $staged ($($_.Exception.Message))"
    }
    if (-not $sameCopy) {
        Remove-Item -LiteralPath $staged -Force -ErrorAction SilentlyContinue
        Die "the copy of the archive at $staged does not match the original; check the disk and run again."
    }
}
try {
    $wslArchive = ToWslPath $staged
    if (-not $wslArchive) {
        Die ("WSL cannot see $staged. Check that 'wsl -d $Distro -- ls /mnt/c' lists the C: drive; " +
             "if it does not, WSL's automount is turned off in /etc/wsl.conf inside $Distro.")
    }
    $rc = RunInWsl ('bash "$HOME/speccosmo/wsl_setup.sh" build ' + (BashSingleQuote $wslArchive)) "build"
} finally {
    if ($copied) { Remove-Item -LiteralPath $staged -Force -ErrorAction SilentlyContinue }
}
if ($rc -ne 0) { Die "the build failed (exit $rc); the compiler output is above" }

if (-not $SkipCheck) {
    Step "Step 6 of 7: test run (2 iterations on 2 processes)"
    $rc = RunInWsl 'bash "$HOME/speccosmo/wsl_setup.sh" check' "check"
    if ($rc -ne 0) { Die "the test run failed (exit $rc); its output is above" }
}

# ---- shortcuts -----------------------------------------------------------------------------------
Step "Step 7 of 7: creating the Start menu and Desktop shortcuts"
# wscript.exe runs a tiny launcher with no console window; it starts the Tk GUI inside WSL, which
# WSLg shows as a Windows window. If that fails (no WSLg) it says so in a dialog.
$appDir = Join-Path $env:LOCALAPPDATA "SpecCosmo"
New-Item -ItemType Directory -Force -Path $appDir | Out-Null
$vbs = $LauncherVbs
$vbsText = @'
' SpecCosmo launcher, written by the installer: the GUI inside WSL, shown on the desktop by WSLg.
Set sh = CreateObject("WScript.Shell")
rc = sh.Run("wsl.exe -d __DISTRO__ --cd ~ -- bash -lc 'speccosmo-gui >> .speccosmo-gui.log 2>&1'", 0, True)
If rc <> 0 Then
  sh.Popup "The SpecCosmo window could not open (exit code " & rc & "). The GUI needs WSLg: Windows 11, or Windows 10 with 'wsl --update'. The command line works without it:  wsl -d __DISTRO__ -- speccosmo run.par   Details: ~/.speccosmo-gui.log inside WSL.", 30, "SpecCosmo", 48
End If
'@
Set-Content -Path $vbs -Value ($vbsText.Replace("__DISTRO__", $Distro)) -Encoding ASCII
$targets = @((Join-Path $env:APPDATA "Microsoft\Windows\Start Menu\Programs\SpecCosmo.lnk"),
             (Join-Path ([Environment]::GetFolderPath("Desktop")) "SpecCosmo.lnk"))
try {
    $sh = New-Object -ComObject WScript.Shell
    foreach ($lnk in $targets) {
        try {
            if (Test-Path $lnk) { Remove-Item -Force $lnk }
            $s = $sh.CreateShortcut($lnk)
            $s.TargetPath       = Join-Path $env:WINDIR "System32\wscript.exe"
            $s.Arguments        = '"' + $vbs + '"'
            $s.Description      = "SpecCosmo GUI (runs inside WSL2)"
            $s.WorkingDirectory = $env:USERPROFILE
            $s.Save()
            Say "shortcut: $lnk"
        } catch { Warn "could not create $lnk ($($_.Exception.Message))" }
    }
} catch {
    Warn "could not create the shortcuts ($($_.Exception.Message)). Start the GUI by hand:  wsl -d $Distro -- speccosmo-gui"
}

Step "FINISHED: SpecCosmo is installed"
Say "GUI          :  the SpecCosmo shortcut (Start Menu or Desktop)"
Say "Command line :  wsl -d $Distro   then   cd ~/speccosmo-runs; mpirun -np 4 speccosmo run.par"
Say ""
Say "Keep runs in the Linux home (~/speccosmo-runs inside WSL), not on C:. Output through /mnt/c"
Say "is an order of magnitude slower. Windows Explorer reaches them at \\wsl.localhost\$Distro\home"
Say ""
Say "WSL2 gives Linux half of the PC's memory by default; a large grid may need more"
Say "(a [wsl2] memory=... line in %USERPROFILE%\.wslconfig, then 'wsl --shutdown')."
Say ""
Say "A full transcript of this run is at $LogPath"
try { Stop-Transcript | Out-Null } catch { }

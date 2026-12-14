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
    STATUS: DRAFT, NOT YET RUN ON WINDOWS. wsl_setup.sh (the Linux half) is tested in an Ubuntu
    24.04 container; the Windows half follows the Aufbau installer, which was verified end to end
    on Windows 11. Treat the first install on each kind of machine as a test and keep the log.
#>
[CmdletBinding()]
param(
    [string]$Archive = "",
    [string]$Distro  = "Ubuntu-24.04",
    [string]$Sums    = "",
    [switch]$NoVerify,
    [switch]$SkipWslInstall,
    [switch]$SkipCheck,
    [switch]$Diagnose
)

$ErrorActionPreference = "Stop"
$env:WSL_UTF8 = 1 # make wsl.exe emit UTF-8 rather than UTF-16 with embedded NULs
$Here = Split-Path -Parent $PSCommandPath

$LogPath = Join-Path $env:USERPROFILE "speccosmo-install-log.txt"
try { Start-Transcript -Path $LogPath -Force | Out-Null } catch { }

function Say($m)  { Write-Host "  $m" }
function Step($m) { Write-Host ""; Write-Host "== $m" -ForegroundColor Cyan }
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
function BashSingleQuote([string]$v) { return "'" + $v.Replace("'", "'\''") + "'" }

function ToWslPath([string]$winPath) {
    $p = @(& wsl.exe -d $Distro -- wslpath -a ("'" + $winPath.Replace("\", "/") + "'") 2>&1)
    # the LAST non-empty line: wsl.exe sometimes prints a notice before the answer
    $p = @($p | ForEach-Object { ($_ -replace "\0", "").Trim() } | Where-Object { $_ -ne "" })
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

# ---- Windows and WSL2 ----------------------------------------------------------------------------
Step "Checking Windows and WSL"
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
    Step "Checking the Windows optional components WSL2 needs"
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
        Say "Restart, then DOUBLE-CLICK Install-SpecCosmo.cmd again -- it picks up where it left off."
        Say ""
        Say "If it still fails after the restart, virtualization is off in the BIOS/UEFI:"
        Say "enable Intel VT-x / AMD-V (SVM, Virtualization Technology) there."
        try { Stop-Transcript | Out-Null } catch { }
        exit 0
    }
}
Ensure-WslFeatures

if ($null -eq (Get-Command wsl.exe -ErrorAction SilentlyContinue)) {
    if ($SkipWslInstall) { Die "wsl.exe not found and -SkipWslInstall was given." }
    Step "Installing WSL2 + $Distro (this reboots Windows)"
    Warn "Windows will restart. Double-click Install-SpecCosmo.cmd again afterwards."
    wsl.exe --install -d $Distro
    exit 0
}

$installed = (wsl.exe --list --quiet) -replace "\0", "" -split "\r?\n" | Where-Object { $_ -ne "" }
if ($installed -notcontains $Distro) {
    Step "Installing the $Distro distribution"
    wsl.exe --install -d $Distro
    Warn "Finish the $Distro first-run setup (a username and password), then double-click Install-SpecCosmo.cmd again."
    exit 0
}
Say "$Distro is present"

$prevEAP = $ErrorActionPreference; $ErrorActionPreference = "Continue"
$sv = & wsl.exe --set-version $Distro 2 2>&1
$ErrorActionPreference = $prevEAP
if ("$sv" -match "optional component|WSL1|not enabled|0x8007019e") {
    foreach ($l in $sv) { Write-Host "    $l" }
    Die ("WSL is still missing an optional component. Restart Windows and run this installer " +
         "again. If it persists, enable Intel VT-x / AMD-V in the BIOS/UEFI.")
}
$arch = (& wsl.exe -d $Distro -- uname -m 2>$null | Out-String).Trim()
Say "WSL runs $arch Linux (SpecCosmo is built from source, so x86_64 and arm64 both work)"

# ---- the source archive ------------------------------------------------------------------------
if (-not $Archive) {
    Step "Looking for the source archive"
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
$Archive = (Resolve-Path -LiteralPath $Archive).Path
if (-not (Test-SafePath $Archive)) {
    Die ("the archive path contains a quote, dollar sign, backtick, semicolon, ampersand, pipe or " +
         "angle bracket: $Archive. Move it to a plain path (for example C:\SpecCosmo\) and run again.")
}

Step "Verifying the archive and the setup script"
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
Step "Installing the Ubuntu packages (compilers, Open MPI, FFTW, HDF5, Tk)"
Install-SetupScript
# as ROOT, so sudo never asks for a password the user might not see. Root's $HOME is /root, so the
# user's copy of the script is named by its absolute path.
$userHome = ((& wsl.exe -d $Distro -- printenv HOME 2>$null | Out-String).Trim() -split "\r?\n")[-1].Trim()
if (-not $userHome) { Die "could not read the WSL user's home directory" }
$rc = RunInWsl ("bash " + (BashSingleQuote ($userHome + "/speccosmo/wsl_setup.sh")) + " deps") "deps" -AsRoot
if ($rc -ne 0) { Die "the package installation failed (exit $rc); the apt output is above" }

Step "Building SpecCosmo inside $Distro"
$wslArchive = ToWslPath $Archive
if (-not $wslArchive) { Die "could not translate $Archive into a WSL path" }
# The archive is read through /mnt/c once; the source, the build and the runs live in the Linux
# home, because I/O through /mnt/c is an order of magnitude slower.
$rc = RunInWsl ('bash "$HOME/speccosmo/wsl_setup.sh" build ' + (BashSingleQuote $wslArchive)) "build"
if ($rc -ne 0) { Die "the build failed (exit $rc); the compiler output is above" }

if (-not $SkipCheck) {
    Step "Test run (2 iterations on 2 processes)"
    $rc = RunInWsl 'bash "$HOME/speccosmo/wsl_setup.sh" check' "check"
    if ($rc -ne 0) { Die "the test run failed (exit $rc); its output is above" }
}

# ---- shortcuts -----------------------------------------------------------------------------------
Step "Creating Start Menu and Desktop shortcuts for the GUI"
# wscript.exe runs a tiny launcher with no console window; it starts the Tk GUI inside WSL, which
# WSLg shows as a Windows window. If that fails (no WSLg) it says so in a dialog.
$appDir = Join-Path $env:LOCALAPPDATA "SpecCosmo"
New-Item -ItemType Directory -Force -Path $appDir | Out-Null
$vbs = Join-Path $appDir "speccosmo-launch.vbs"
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

Step "Done"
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

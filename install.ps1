<#
.SYNOPSIS
    Installs (or updates) ek80-psd and ek80-scan on Windows.

.DESCRIPTION
    Run it from PowerShell with:

        irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/install.ps1 | iex

    It installs uv (https://docs.astral.sh/uv/) if it isn't already installed, then uses uv to install
    ek80-psd and ek80-scan, with their own copy of Python and the packages they need (echopype, NumPy,
    SciPy, Matplotlib), for the current user only: no administrator rights are needed. It puts the two
    commands on the PATH. Running it again updates them to the latest version.

    uninstall.ps1 removes them again.

.PARAMETER Source
    What to install: a URL of the code (the default, a zip archive of the main branch on GitHub, which
    needs no Git) or a local folder holding the code (for testing changes), such as "." when run from a
    copy of the repository.
#>
param(
    [string]$Source = 'https://github.com/valschmidt/ekPSD/archive/refs/heads/main.zip'
)

function Install-Ek80Psd {
    $ErrorActionPreference = 'Stop'

    # Pick up PATH changes made since this window was opened (by an earlier install, for instance).
    function Update-SessionPath {
        $env:Path = [Environment]::GetEnvironmentVariable('Path', 'Machine') + ';' +
                    [Environment]::GetEnvironmentVariable('Path', 'User')
    }

    function Invoke-Uv {
        & $uv @args
        if ($LASTEXITCODE -ne 0) { throw "uv $($args -join ' ') failed (exit code $LASTEXITCODE)" }
    }

    Write-Host "Installing ek80-psd" -ForegroundColor Cyan

    # 1. uv, which installs Python and the packages.
    Update-SessionPath
    $found = Get-Command uv -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($found) {
        $uv = $found.Source
        Write-Host "Using uv at $uv"
    } else {
        Write-Host "Installing uv..."
        Invoke-RestMethod https://astral.sh/uv/install.ps1 | Invoke-Expression
        Update-SessionPath
        $found = Get-Command uv -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($found) { $uv = $found.Source }
        elseif (Test-Path "$HOME\.local\bin\uv.exe") { $uv = "$HOME\.local\bin\uv.exe" }
        else { throw "uv was installed, but can't be found. Open a new PowerShell window and run this again." }
    }

    # 2. ek80-psd itself. A local folder is installed as it is; a URL is installed under the package
    #    name. --reinstall fetches the code again, so running this again updates it.
    if (Get-Process -Name ek80-psd, ek80-scan -ErrorAction SilentlyContinue) {
        throw "ek80-psd or ek80-scan is running. Close it (close its plot window, or press Ctrl-C), then run this again."
    }
    if (Test-Path -LiteralPath $Source -PathType Container) {
        $spec = (Resolve-Path -LiteralPath $Source).Path
    } else {
        $spec = "ek80-psd @ $Source"
    }
    Write-Host "Installing ek80-psd from $Source..."
    Invoke-Uv tool install --python 3.12 --reinstall --force $spec

    # 3. Put the folder uv installs commands into (usually ~\.local\bin) on the PATH, for new windows.
    Invoke-Uv tool update-shell
    $bin = (& $uv tool dir --bin).Trim()
    foreach ($exe in 'ek80-psd.exe', 'ek80-scan.exe') {
        if (-not (Test-Path (Join-Path $bin $exe))) { throw "the installation finished, but $exe isn't in $bin." }
    }

    Write-Host ""
    Write-Host "ek80-psd is installed." -ForegroundColor Green
    Write-Host "In a new PowerShell window, type:"
    Write-Host "    ek80-psd --help"
    Write-Host "    ek80-psd C:\path\to\file.raw"
    Write-Host "To remove it, run uninstall.ps1 (see README.md)."
}

try {
    Install-Ek80Psd
} catch {
    # Not exit: when run with "irm ... | iex", exit would close the user's PowerShell window.
    Write-Host "Installation failed: $($_.Exception.Message)" -ForegroundColor Red
}

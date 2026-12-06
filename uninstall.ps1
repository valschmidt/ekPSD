<#
.SYNOPSIS
    Removes ek80-psd and ek80-scan, as installed by install.ps1, from Windows.

.DESCRIPTION
    Run it from PowerShell with:

        irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/uninstall.ps1 | iex

    or, from a copy of the repository:

        powershell -ExecutionPolicy Bypass -File .\uninstall.ps1

    By default it removes only ek80-psd and ek80-scan, with the packages installed for them. uv, and the
    copy of Python that uv installed, are kept, because other programs may use them.

.PARAMETER All
    Also remove uv itself, the copies of Python it installed and its download cache, and take its folder
    off the PATH. This is done only if no other program is installed with uv (uv tool list), so that it
    can't break, for instance, Water Column Plotter. Run it with -All like this:

        & ([scriptblock]::Create((irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/uninstall.ps1))) -All
#>
param(
    [switch]$All
)

function Uninstall-Ek80Psd {
    $ErrorActionPreference = 'Stop'

    function Update-SessionPath {
        $env:Path = [Environment]::GetEnvironmentVariable('Path', 'Machine') + ';' +
                    [Environment]::GetEnvironmentVariable('Path', 'User')
    }

    Write-Host "Uninstalling ek80-psd" -ForegroundColor Cyan

    Update-SessionPath
    $found = Get-Command uv -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($found) { $uv = $found.Source }
    elseif (Test-Path "$HOME\.local\bin\uv.exe") { $uv = "$HOME\.local\bin\uv.exe" }
    else {
        Write-Host "uv isn't installed, so ek80-psd can't be either. Nothing to do."
        return
    }

    # 1. ek80-psd and ek80-scan, with their packages.
    if (Get-Process -Name ek80-psd, ek80-scan -ErrorAction SilentlyContinue) {
        throw "ek80-psd or ek80-scan is running. Close it (close its plot window, or press Ctrl-C), then run this again."
    }
    $tools = (& $uv tool list 2>$null) -join "`n"
    if ($tools -match '(?m)^ek80-psd\b') {
        & $uv tool uninstall ek80-psd
        if ($LASTEXITCODE -ne 0) { throw "uv tool uninstall ek80-psd failed (exit code $LASTEXITCODE)" }
        Write-Host "Removed ek80-psd and ek80-scan."
    } else {
        Write-Host "ek80-psd isn't installed with uv; nothing to remove."
    }

    if (-not $All) {
        Write-Host ""
        Write-Host "ek80-psd is uninstalled." -ForegroundColor Green
        Write-Host "uv and its copy of Python were kept. To remove them too, run this script with -All."
        return
    }

    # 2. With -All: uv, its Pythons and its cache, but only if nothing else is installed with it.
    $others = @((& $uv tool list 2>$null) | Where-Object { $_ -match '^[^\s-]' -and $_ -notmatch '^No tools installed' })
    if ($others.Count -gt 0) {
        Write-Host ""
        Write-Host "uv was kept, because these programs are also installed with it:" -ForegroundColor Yellow
        $others | ForEach-Object { Write-Host "    $_" }
        return
    }
    $uvBin = Split-Path -Parent $uv
    $localBin = Join-Path $HOME '.local\bin'
    if ((Resolve-Path $uvBin).Path -ne (Resolve-Path $localBin -ErrorAction SilentlyContinue).Path) {
        # Installed some other way (winget, pip, ...): remove it the same way.
        Write-Host ""
        Write-Host "uv at $uv wasn't installed by install.ps1, so it was kept; remove it the way it was installed." -ForegroundColor Yellow
        return
    }
    $pythonDir = (& $uv python dir).Trim()
    $toolDir = (& $uv tool dir).Trim()
    & $uv cache clean
    foreach ($dir in $pythonDir, $toolDir) {
        if ($dir -and (Test-Path $dir)) { Remove-Item -Recurse -Force $dir }
    }
    foreach ($exe in 'uv.exe', 'uvx.exe', 'uvw.exe') {
        Remove-Item (Join-Path $localBin $exe) -ErrorAction SilentlyContinue
    }
    Write-Host "Removed uv, its copies of Python and its cache."

    # Take ~\.local\bin off the user's PATH if nothing is left in it.
    if ((Test-Path $localBin) -and -not (Get-ChildItem $localBin -Force)) {
        Remove-Item $localBin
        $userPath = [Environment]::GetEnvironmentVariable('Path', 'User')
        if ($userPath) {
            $parts = @($userPath -split ';' | Where-Object { $_ })
            $kept = @($parts | Where-Object { $_.TrimEnd('\') -ne $localBin.TrimEnd('\') })
            if ($kept.Count -lt $parts.Count) {
                [Environment]::SetEnvironmentVariable('Path', ($kept -join ';'), 'User')
                Write-Host "Removed $localBin from the PATH."
            }
        }
    }

    Write-Host ""
    Write-Host "ek80-psd and uv are uninstalled." -ForegroundColor Green
}

try {
    Uninstall-Ek80Psd
} catch {
    # Not exit: when run with "irm ... | iex", exit would close the user's PowerShell window.
    Write-Host "Uninstalling failed: $($_.Exception.Message)" -ForegroundColor Red
}

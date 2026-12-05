<#
.SYNOPSIS  Configure / build / test dusk (Windows, clang-cl + VS environment). Logs go to build\<preset>\logs.
.EXAMPLE   tools\build.ps1 -Preset win-clang-release -Test
#>
param(
  [string]$Preset = 'win-clang-release',
  [switch]$Test,    # fast tests only
  [switch]$Slow,    # with -Test: the slow label as well (minutes)
  [switch]$Clean,
  [string]$CMakeArgs = ''   # e.g. '-DDUSK_WITH_LIBXC=OFF'
)
$ErrorActionPreference = 'Stop'
$Root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$BuildDir = Join-Path $Root "build\$Preset"
$LogDir = Join-Path $BuildDir 'logs'
if ($Clean -and (Test-Path $BuildDir)) { Remove-Item -Recurse -Force $BuildDir }
New-Item -ItemType Directory -Force $LogDir | Out-Null
# BITE: the submodule extern/bite-src, built by DUSK's configure (a clone without --recursive lacks it)
if (-not (Test-Path (Join-Path $Root 'extern\bite-src\CMakeLists.txt')) -and $CMakeArgs -notmatch 'DUSK_BITE_PREFIX|bite_DIR') {
  git -C $Root submodule update --init extern/bite-src
  if ($LASTEXITCODE -ne 0) { Write-Output "FAILED: git submodule update --init extern/bite-src"; exit 2 }
}

# VS x64 environment (MSVC STL + Windows SDK for clang-cl), found through vswhere
if (-not $env:VSCMD_VER -and -not $env:VCINSTALLDIR) {
  $vswhere = "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe"
  $vsRoot = & $vswhere -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
  $vcvars = "$vsRoot\VC\Auxiliary\Build\vcvars64.bat"
  if (-not (Test-Path $vcvars)) { Write-Output "FAILED: vcvars64.bat not found: $vcvars"; exit 2 }
  $dump = cmd.exe /d /c "set VSCMD_SKIP_SENDTELEMETRY=1&& `"$vcvars`" >nul 2>&1 && set"
  foreach ($line in $dump) {
    $i = $line.IndexOf('=')
    if ($i -gt 0) { Set-Item -Path ("env:" + $line.Substring(0, $i)) -Value $line.Substring($i + 1) }
  }
}
$cmakeBin = 'C:\Program Files\CMake\bin'
if (-not (Test-Path "$cmakeBin\cmake.exe")) {
  # no standalone CMake: the one on PATH (after vcvars that includes Visual Studio's own)
  $found = Get-Command cmake -ErrorAction SilentlyContinue
  if (-not $found) { Write-Output "FAILED: cmake.exe neither in $cmakeBin nor on PATH"; exit 2 }
  $cmakeBin = Split-Path $found.Source
}
$env:PATH = "$cmakeBin;$env:PATH"

function Step([string]$Name, [string]$Exe, [string]$ArgString) {
  $log = Join-Path $LogDir "$Name.log"
  # wait for the process only: vctip.exe (VS telemetry) can outlive it and hold the pipes
  $p = Start-Process -FilePath $Exe -ArgumentList $ArgString -WorkingDirectory $Root -NoNewWindow -PassThru `
        -RedirectStandardOutput $log -RedirectStandardError "$log.err"
  $null = $p.Handle; $p.WaitForExit()
  try { Get-Content "$log.err" | Add-Content $log; Remove-Item "$log.err" } catch { }
  if ($p.ExitCode -ne 0) {
    Write-Output "FAILED: $Name (see $log)"
    Select-String -Path $log -Pattern '\berror\b|FAILED' | Select-Object -First 20 | ForEach-Object { $_.Line.Trim() }
    if ($Name -eq 'ctest') { Get-Content $log -Tail 30 }
    exit 1
  }
  Write-Output "$Name OK (log: $log)"

}

Step 'configure' "$cmakeBin\cmake.exe" "--preset $Preset $CMakeArgs"
Step 'build' "$cmakeBin\cmake.exe" "--build --preset $Preset"
if ($Test) {
  $label = if ($Slow) { '' } else { '-L fast' }
  Step 'ctest' "$cmakeBin\ctest.exe" "--preset $Preset --no-tests=error $label"
  Select-String -Path (Join-Path $LogDir "ctest.log") -Pattern "tests passed" | ForEach-Object { Write-Output $_.Line.Trim() }
}

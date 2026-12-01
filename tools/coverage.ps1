<#
.SYNOPSIS  Line coverage of the whole test suite (fast and slow labels) with llvm-cov: builds build\win-clang-cov,
           runs ctest, writes docs\coverage.md (per file, and every source range no test reaches).
.EXAMPLE   tools\coverage.ps1
#>
$ErrorActionPreference = 'Stop'
$Root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$Dir = Join-Path $Root 'build\win-clang-cov'
$tc = $env:DUSK_TOOLCHAIN_PREFIX   # the toolchain directory of the presets (docs/building.md)
if (-not $tc) { Write-Output 'FAILED: DUSK_TOOLCHAIN_PREFIX is not set (see docs/building.md)'; exit 2 }
$llvm = Join-Path $tc 'llvm\Library\bin'
New-Item -ItemType Directory -Force "$Dir\prof" | Out-Null
Remove-Item "$Dir\prof\*.profraw" -ErrorAction SilentlyContinue
$env:LLVM_PROFILE_FILE = "$Dir\prof\dusk-%p.profraw"   # one file per ctest entry (process)
& "$PSScriptRoot\build.ps1" -Preset win-clang-cov -Test -Slow
Write-Output "build and ctest exit code $LASTEXITCODE (a failing test does not stop the report)"
$exe = (Get-ChildItem $Dir -Recurse -Filter dusk_tests.exe | Select-Object -First 1).FullName
$raw = (Get-ChildItem "$Dir\prof\*.profraw").FullName
& "$llvm\llvm-profdata.exe" merge -sparse -o "$Dir\dusk.profdata" $raw
& "$llvm\llvm-cov.exe" export $exe "-instr-profile=$Dir\dusk.profdata" -format=lcov | Set-Content -Encoding utf8 "$Dir\dusk.lcov"
python -I "$PSScriptRoot\coverage_summary.py" "$Dir\dusk.lcov" "$Root" "$Root\docs\coverage.md"

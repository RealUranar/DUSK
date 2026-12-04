param([string]$xyz, [string]$basis, [string]$ref, [int]$mult, [int]$nfc, [int]$n, [string]$out, [string]$mem = '')
$sp = Split-Path -Parent $MyInvocation.MyCommand.Path
$env:OMP_NUM_THREADS = '8'; $env:MKL_NUM_THREADS = '8'
if ($mem) { $env:BENCH_MEMORY_MB = $mem }
Set-Location D:\Claude_SCF\.claude\worktrees\wf_8ee3bd27-548-4
"" | Out-File $out
for ($r = 0; $r -lt $n; $r++) {
  $order = if ($r % 2 -eq 0) { @('dusk_post_old', 'dusk_post_new') } else { @('dusk_post_new', 'dusk_post_old') }
  foreach ($exe in $order) {
    $line = & "$sp\old\$exe.exe" $xyz $basis $ref $mult cc $nfc new T 2>&1
    $keep = ($line -split ' ' | Where-Object { $_ -match '^(e_t|dsum|dipole|wall|peak_mb|s_cc_\w+)=' }) -join ' '
    "$exe run=$r $keep" | Out-File $out -Append
  }
}
"DONE" | Out-File $out -Append

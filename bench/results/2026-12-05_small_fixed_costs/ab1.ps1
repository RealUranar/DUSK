param([string]$B = 'B1', [string]$Tag = 'ab1', [int]$Rounds = 5, [switch]$NoSucrose)
$s = $PSScriptRoot
Set-Location $s
$q = 'wall_total,t_guess,t_grid_build,t_xc_blocks,t_ri_k_dsyrk,t_ri_k_dgemm,t_ri_j,t_fock_diag'
$A = 'A=D:\Claude_SCF\build\win-clang-release\dusk_bench.exe'
$Bv = "B=$s\$B\dusk_bench.exe"
$al = @()
foreach ($t in 1, 4, 8, 16) { foreach ($b in 'def2-svp', 'def2-tzvp') { foreach ($m in 'hf', 'pbe', 'b3lyp') { $al += "alanine:${b}:${m}:$t" } } }
$sep = '--'
python -I ab_env.py $Rounds "${Tag}_alanine.csv" $q $A $Bv "$sep" @al *> "${Tag}_alanine.txt"
if (-not $NoSucrose) {
  python -I ab_env.py $Rounds "${Tag}_sucrose.csv" $q $A $Bv "$sep" sucrose:def2-svp:hf:1 sucrose:def2-svp:hf:4 sucrose:def2-svp:hf:8 sucrose:def2-svp:hf:16 *> "${Tag}_sucrose.txt"
}
'done' | Out-File "$Tag.done"

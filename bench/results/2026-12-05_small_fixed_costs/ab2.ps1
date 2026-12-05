$s = $PSScriptRoot
Set-Location $s
$sep = '--'
python -I ab_env.py 5 ab2_eig.csv 'wall_total,t_fock_diag' "A=$s\B1\dusk_bench.exe" "B=$s\B1\dusk_bench.exe@DUSK_SERIAL_DENSE=0" "$sep" alanine:def2-svp:hf:16 alanine:def2-tzvp:hf:8 alanine:def2-tzvp:hf:16 sucrose:def2-svp:hf:16 *> ab2_eig.txt
'done' | Out-File ab2.done

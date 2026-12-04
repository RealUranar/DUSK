#!/bin/bash
# runs every case of cases.json through ref_pyscf.py, 3 at a time, 4 threads each; writes pyscf/DONE at the end
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
P=~/source/dusk-pyscf/env/bin/python
$P -c "import json;[print(c['id']) for c in json.load(open('cases.json'))]" > pyscf/ids.txt
# largest cases first
grep -E "alanine|benzene|i2|xef2" pyscf/ids.txt > pyscf/order.txt; grep -vE "alanine|benzene|i2|xef2" pyscf/ids.txt >> pyscf/order.txt
xargs -P 3 -I{} sh -c "[ -f pyscf/{}.json ] || nice -n 10 $P ref_pyscf.py cases.json {} pyscf > pyscf/{}.log 2>&1" < pyscf/order.txt
ls pyscf/*.json | wc -l > pyscf/DONE

# Correlated-energy sweep: DUSK dusk_cli against pyscf 2.15.1 / ORCA 6.1.1

Comparisons with an external reference: 342, outside tolerance: 7. Memory-level checks (DUSK vs DUSK at memory_mb 200/50/5/0.5): 160, failing: 0. Internal sum checks failing: 0. Missing: 0.

Tolerances: `tolerances.md`. `worst over memory` = largest |DUSK - reference| over memory_mb 8000, 200, 50, 5, 0.5.

| case | setup | quantity | DUSK | reference | ref | difference | worst over memory | tolerance | pass |
|---|---|---|---|---|---|---|---|---|---|
| R1 | h2o RHF def2-svp fc0 | E_HF | -75.960969833601 | -75.960969833600 | pyscf | -1.48e-12 | 1.48e-12 | 1e-08 | yes |
| R1 | h2o RHF def2-svp fc0 | MP2 E_corr | -0.203643647857 | -0.203643647846 | pyscf | -1.09e-11 | 1.09e-11 | 1e-08 | yes |
| R1 | h2o RHF def2-svp fc0 | MP2 E_ss | -0.051282274289 | -0.051282274291 | pyscf | 1.81e-12 | 1.81e-12 | 1e-08 | yes |
| R1 | h2o RHF def2-svp fc0 | MP2 E_os | -0.152361373567 | -0.152361373554 | pyscf | -1.28e-11 | 1.28e-11 | 1e-08 | yes |
| R1 | h2o RHF def2-svp fc0 | CCSD E_corr | -0.212990840809 | -0.212990840816 | pyscf | 6.62e-12 | 6.62e-12 | 1e-08 | yes |
| R1 | h2o RHF def2-svp fc0 | (T) | -0.003009520694 | -0.003009520695 | pyscf | 3.47e-13 | 3.47e-13 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | E_HF | -75.960969833601 | -75.960969833600 | pyscf | -1.51e-12 | 1.51e-12 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | MP2 E_corr | -0.201183882786 | -0.201183882776 | pyscf | -1.08e-11 | 1.08e-11 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | MP2 E_ss | -0.050464680926 | -0.050464680928 | pyscf | 1.77e-12 | 1.77e-12 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | MP2 E_os | -0.150719201860 | -0.150719201848 | pyscf | -1.26e-11 | 1.26e-11 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | CCSD E_corr | -0.210786909996 | -0.210786910003 | pyscf | 6.89e-12 | 6.89e-12 | 1e-08 | yes |
| R2 | h2o RHF def2-svp fc1 | (T) | -0.002985858794 | -0.002985858794 | pyscf | 4.06e-13 | 4.06e-13 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | E_HF | -76.058966186079 | -76.058966186082 | pyscf | 2.56e-12 | 2.56e-12 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | MP2 E_corr | -0.254043983836 | -0.254043983837 | pyscf | 8.69e-13 | 8.69e-13 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | MP2 E_ss | -0.062238131634 | -0.062238131637 | pyscf | 2.97e-12 | 2.97e-12 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | MP2 E_os | -0.191805852202 | -0.191805852200 | pyscf | -2.10e-12 | 2.10e-12 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | CCSD E_corr | -0.260666090970 | -0.260666090974 | pyscf | 3.81e-12 | 3.81e-12 | 1e-08 | yes |
| R3 | h2o RHF def2-tzvp fc1 | (T) | -0.006939189665 | -0.006939189666 | pyscf | 1.36e-12 | 1.36e-12 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | E_HF | -76.026767997375 | -76.026767997376 | pyscf | 8.24e-13 | 8.24e-13 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | MP2 E_corr | -0.204048409125 | -0.204048409108 | pyscf | -1.76e-11 | 1.76e-11 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | MP2 E_ss | -0.051539106629 | -0.051539106630 | pyscf | 5.29e-13 | 5.29e-13 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | MP2 E_os | -0.152509302496 | -0.152509302478 | pyscf | -1.81e-11 | 1.81e-11 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | CCSD E_corr | -0.213368217607 | -0.213368217618 | pyscf | 1.09e-11 | 1.09e-11 | 1e-08 | yes |
| R4 | h2o RHF cc-pvdz fc0 | (T) | -0.003062958437 | -0.003062958438 | pyscf | 1.96e-13 | 1.96e-13 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | E_HF | -76.057098235658 | -76.057098235659 | pyscf | 1.01e-12 | 1.21e-12 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | MP2 E_corr | -0.261549434027 | -0.261549434050 | pyscf | 2.25e-11 | 2.25e-11 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | MP2 E_ss | -0.063524654141 | -0.063524654151 | pyscf | 9.53e-12 | 9.53e-12 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | MP2 E_os | -0.198024779886 | -0.198024779899 | pyscf | 1.30e-11 | 1.30e-11 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | CCSD E_corr | -0.267455444893 | -0.267455444918 | pyscf | 2.50e-11 | 2.50e-11 | 1e-08 | yes |
| R5 | h2o RHF cc-pvtz fc1 | (T) | -0.007652837256 | -0.007652837263 | pyscf | 7.29e-12 | 7.29e-12 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | E_HF | -56.148609807252 | -56.148609807253 | pyscf | 1.14e-12 | 1.16e-12 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | MP2 E_corr | -0.186675303227 | -0.186675303217 | pyscf | -1.04e-11 | 1.04e-11 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | MP2 E_ss | -0.042104138075 | -0.042104138070 | pyscf | -5.11e-12 | 5.11e-12 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | MP2 E_os | -0.144571165152 | -0.144571165146 | pyscf | -5.30e-12 | 5.30e-12 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | CCSD E_corr | -0.202664944236 | -0.202664944232 | pyscf | -4.31e-12 | 4.32e-12 | 1e-08 | yes |
| R6 | nh3 RHF def2-svp fc1 | (T) | -0.003861503773 | -0.003861503774 | pyscf | 8.69e-13 | 8.69e-13 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | E_HF | -100.019418703085 | -100.019418703086 | pyscf | 1.08e-12 | 1.08e-12 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | MP2 E_corr | -0.201618837031 | -0.201618837052 | pyscf | 2.07e-11 | 2.07e-11 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | MP2 E_ss | -0.053487942917 | -0.053487942922 | pyscf | 4.66e-12 | 4.66e-12 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | MP2 E_os | -0.148130894115 | -0.148130894131 | pyscf | 1.60e-11 | 1.60e-11 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | CCSD E_corr | -0.206806841990 | -0.206806841989 | pyscf | -1.03e-12 | 1.03e-12 | 1e-08 | yes |
| R7 | hf RHF cc-pvdz fc1 | (T) | -0.001920087461 | -0.001920087466 | pyscf | 5.28e-12 | 5.28e-12 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | E_HF | -108.988116593393 | -108.988116593391 | pyscf | -1.66e-12 | 1.83e-12 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | MP2 E_corr | -0.372282889042 | -0.372282888968 | pyscf | -7.38e-11 | 7.38e-11 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | MP2 E_ss | -0.095450659640 | -0.095450659614 | pyscf | -2.55e-11 | 2.55e-11 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | MP2 E_os | -0.276832229402 | -0.276832229354 | pyscf | -4.82e-11 | 4.82e-11 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | CCSD E_corr | -0.370885992945 | -0.370885992960 | pyscf | 1.44e-11 | 1.44e-11 | 1e-08 | yes |
| R8 | n2 RHF def2-tzvp fc2 | (T) | -0.018346974571 | -0.018346974566 | pyscf | -5.08e-12 | 5.08e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | E_HF | -113.778304639995 | -113.778304639987 | pyscf | -8.38e-12 | 8.48e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | MP2 E_corr | -0.316449934443 | -0.316449934447 | pyscf | 3.60e-12 | 3.61e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | MP2 E_ss | -0.078161663316 | -0.078161663326 | pyscf | 9.42e-12 | 9.42e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | MP2 E_os | -0.238288271127 | -0.238288271121 | pyscf | -5.81e-12 | 5.81e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | CCSD E_corr | -0.331972910388 | -0.331972910379 | pyscf | -9.08e-12 | 9.08e-12 | 1e-08 | yes |
| R9 | ch2o RHF def2-svp fc2 | (T) | -0.009871237198 | -0.009871237196 | pyscf | -2.34e-12 | 2.34e-12 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | E_HF | -138.929349243443 | -138.929349243460 | pyscf | 1.69e-11 | 1.73e-11 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | MP2 E_corr | -0.331812808205 | -0.331812808139 | pyscf | -6.55e-11 | 6.55e-11 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | MP2 E_ss | -0.079477151030 | -0.079477151017 | pyscf | -1.31e-11 | 1.31e-11 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | MP2 E_os | -0.252335657175 | -0.252335657122 | pyscf | -5.24e-11 | 5.24e-11 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | CCSD E_corr | -0.353366436910 | -0.353366436903 | pyscf | -7.58e-12 | 7.58e-12 | 1e-08 | yes |
| R10 | ch3f RHF def2-svp fc2 | (T) | -0.006177488742 | -0.006177488732 | pyscf | -9.56e-12 | 9.56e-12 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | E_HF | -108.983470305773 | -108.983470305779 | pyscf | 6.64e-12 | 6.88e-12 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | MP2 E_corr | -0.399431554881 | -0.399431555004 | pyscf | 1.23e-10 | 1.23e-10 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | MP2 E_ss | -0.100677492161 | -0.100677492204 | pyscf | 4.24e-11 | 4.24e-11 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | MP2 E_os | -0.298754062720 | -0.298754062800 | pyscf | 8.06e-11 | 8.06e-11 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | CCSD E_corr | -0.397539860434 | -0.397539860557 | pyscf | 1.23e-10 | 1.23e-10 | 1e-08 | yes |
| R11 | n2 RHF cc-pvtz fc0 | (T) | -0.018865936804 | -0.018865936813 | pyscf | 9.33e-12 | 9.33e-12 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | E_HF | -39.532955446930 | -39.532955446930 | pyscf | -2.34e-13 | 2.98e-13 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | MP2 E_corr | -0.129346927539 | -0.129346927609 | pyscf | 7.01e-11 | 7.01e-11 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | MP2 E_ss | -0.024771656785 | -0.024771656793 | pyscf | 7.75e-12 | 7.75e-12 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | MP2 E_os | -0.104575270754 | -0.104575270816 | pyscf | 6.23e-11 | 6.23e-11 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | CCSD E_corr | -0.151238488225 | -0.151238488236 | pyscf | 1.05e-11 | 1.05e-11 | 1e-08 | yes |
| U1 | ch3 UHF def2-svp fc0 | (T) | -0.002671364370 | -0.002671364371 | pyscf | 1.18e-12 | 1.18e-12 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | E_HF | -39.532955446930 | -39.532955446930 | pyscf | -2.13e-13 | 3.48e-13 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | MP2 E_corr | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | MP2 E_ss | -0.023933628445 | -0.023933628452 | pyscf | 7.28e-12 | 7.28e-12 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | MP2 E_os | -0.102414068282 | -0.102414068345 | pyscf | 6.30e-11 | 6.30e-11 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | CCSD E_corr | -0.148391631216 | -0.148391631227 | pyscf | 1.14e-11 | 1.14e-11 | 1e-08 | yes |
| U2 | ch3 UHF def2-svp fc1 | (T) | -0.002629035801 | -0.002629035803 | pyscf | 1.23e-12 | 1.23e-12 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | E_HF | -39.577695323687 | -39.577695323686 | pyscf | -1.02e-12 | 1.02e-12 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | MP2 E_corr | -0.149918030505 | -0.149918030432 | pyscf | -7.36e-11 | 7.36e-11 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | MP2 E_ss | -0.029189524484 | -0.029189524474 | pyscf | -1.02e-11 | 1.02e-11 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | MP2 E_os | -0.120728506021 | -0.120728505958 | pyscf | -6.33e-11 | 6.33e-11 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | CCSD E_corr | -0.171665171102 | -0.171665171048 | pyscf | -5.45e-11 | 5.45e-11 | 1e-08 | yes |
| U3 | ch3 UHF def2-tzvp fc1 | (T) | -0.004310688676 | -0.004310688674 | pyscf | -2.02e-12 | 2.02e-12 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | E_HF | -75.393846033475 | -75.393846033475 | pyscf | -1.14e-13 | 1.14e-13 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | MP2 E_corr | -0.148975930755 | -0.148975930764 | pyscf | 9.25e-12 | 9.25e-12 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | MP2 E_ss | -0.036159034483 | -0.036159034490 | pyscf | 7.11e-12 | 7.11e-12 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | MP2 E_os | -0.112816896272 | -0.112816896274 | pyscf | 2.13e-12 | 2.13e-12 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | CCSD E_corr | -0.163691088365 | -0.163691088369 | pyscf | 3.62e-12 | 3.62e-12 | 1e-08 | yes |
| U4 | oh UHF cc-pvdz fc1 | (T) | -0.001729876550 | -0.001729876551 | pyscf | 4.16e-13 | 4.16e-13 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | E_HF | -75.422232083023 | -75.422232083022 | pyscf | -8.38e-13 | 8.38e-13 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | MP2 E_corr | -0.213566642574 | -0.213566642630 | pyscf | 5.66e-11 | 5.66e-11 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | MP2 E_ss | -0.047894523992 | -0.047894524012 | pyscf | 2.07e-11 | 2.07e-11 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | MP2 E_os | -0.165672118582 | -0.165672118618 | pyscf | 3.59e-11 | 3.59e-11 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | CCSD E_corr | -0.228320138975 | -0.228320138987 | pyscf | 1.21e-11 | 1.21e-11 | 1e-08 | yes |
| U5 | oh UHF def2-tzvp fc0 | (T) | -0.004860026771 | -0.004860026777 | pyscf | 6.07e-12 | 6.07e-12 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | E_HF | -149.490400930757 | -149.490400930753 | pyscf | -3.92e-12 | 3.92e-12 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | MP2 E_corr | -0.343787549111 | -0.343787549212 | pyscf | 1.01e-10 | 1.01e-10 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | MP2 E_ss | -0.105681238282 | -0.105681238310 | pyscf | 2.81e-11 | 2.81e-11 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | MP2 E_os | -0.238106310829 | -0.238106310902 | pyscf | 7.24e-11 | 7.24e-11 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | CCSD E_corr | -0.347779957457 | -0.347779957421 | pyscf | -3.59e-11 | 3.59e-11 | 1e-08 | yes |
| U6 | o2 UHF def2-svp fc2 | (T) | -0.009720266762 | -0.009720266772 | pyscf | 9.75e-12 | 9.75e-12 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | E_HF | -149.627757503689 | -149.627757503689 | pyscf | -4.26e-13 | 4.26e-13 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | MP2 E_corr | -0.348676362006 | -0.348676362088 | pyscf | 8.18e-11 | 8.18e-11 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | MP2 E_ss | -0.106998334296 | -0.106998334326 | pyscf | 2.98e-11 | 2.98e-11 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | MP2 E_os | -0.241678027710 | -0.241678027762 | pyscf | 5.20e-11 | 5.20e-11 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | CCSD E_corr | -0.351799046619 | -0.351799046598 | pyscf | -2.00e-11 | 2.00e-11 | 1e-08 | yes |
| U7 | o2 UHF cc-pvdz fc0 | (T) | -0.009765615700 | -0.009765615708 | pyscf | 7.73e-12 | 7.73e-12 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | E_HF | -75.960969833601 | -75.960969833600 | pyscf | -1.53e-12 | 1.53e-12 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | MP2 E_corr | -0.203643647857 | -0.203643647846 | pyscf | -1.10e-11 | 1.10e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | MP2 E_ss | -0.051282274289 | -0.051282274291 | pyscf | 1.81e-12 | 1.81e-12 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | MP2 E_os | -0.152361373567 | -0.152361373554 | pyscf | -1.28e-11 | 1.28e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | E_HF | -75.960969833601 | -75.960969833497 | ORCA | -1.04e-10 | 1.04e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | MP2 E_corr | -0.203643647857 | -0.203643647094 | ORCA | -7.63e-10 | 7.63e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp3 E2 | -0.203643647857 | -0.203643647846 | pyscf | -1.10e-11 | 1.10e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp3 E3 | -0.006732776073 | -0.006732776387 | ORCA | 3.14e-10 | 3.14e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4sdq E2 | -0.203643647857 | -0.203643647846 | pyscf | -1.10e-11 | 1.10e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4sdq E3 | -0.006732776073 | -0.006732776387 | ORCA | 3.14e-10 | 3.14e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E2 | -0.203643647857 | -0.203643647846 | pyscf | -1.10e-11 | 1.10e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E3 | -0.006732776073 | -0.006732776387 | ORCA | 3.14e-10 | 3.14e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4sdq E4(SDQ) | -0.002307345764 | -0.002307345745 | ORCA | -1.90e-11 | 1.90e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E4(SDQ) | -0.002307345764 | -0.002307345745 | ORCA | -1.90e-11 | 1.90e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E4(T) | -0.002963788424 | -0.002963788395 | ORCA | -2.88e-11 | 2.88e-11 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E_corr | -0.215647558117 | -0.215647557621 | ORCA | -4.96e-10 | 4.96e-10 | 1e-08 | yes |
| M1 | h2o RHF def2-svp fc0 | mp4 E_total | -76.176617391718 | -76.176617391118 | ORCA | -6.00e-10 | 6.00e-10 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | E_HF | -76.026767997375 | -76.026767997375 | pyscf | 6.96e-13 | 6.96e-13 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | MP2 E_corr | -0.201711168151 | -0.201711168134 | pyscf | -1.74e-11 | 1.74e-11 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | MP2 E_ss | -0.050728686884 | -0.050728686885 | pyscf | 3.59e-13 | 3.59e-13 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | MP2 E_os | -0.150982481267 | -0.150982481249 | pyscf | -1.78e-11 | 1.78e-11 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | E_HF | -76.026767997375 | -76.026767997273 | ORCA | -1.02e-10 | 1.02e-10 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | MP2 E_corr | -0.201711168151 | -0.201711159011 | ORCA | -9.14e-09 | 9.14e-09 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp3 E2 | -0.201711168151 | -0.201711168134 | pyscf | -1.74e-11 | 1.74e-11 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp3 E3 | -0.006991953139 | -0.006991956201 | ORCA | 3.06e-09 | 3.06e-09 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4sdq E2 | -0.201711168151 | -0.201711168134 | pyscf | -1.74e-11 | 1.74e-11 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4sdq E3 | -0.006991953139 | -0.006991956201 | ORCA | 3.06e-09 | 3.06e-09 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E2 | -0.201711168151 | -0.201711168134 | pyscf | -1.74e-11 | 1.74e-11 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E3 | -0.006991953139 | -0.006991956201 | ORCA | 3.06e-09 | 3.06e-09 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4sdq E4(SDQ) | -0.002259715909 | -0.002259715572 | ORCA | -3.37e-10 | 3.37e-10 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E4(SDQ) | -0.002259715909 | -0.002259715572 | ORCA | -3.37e-10 | 3.37e-10 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E4(T) | -0.002983782917 | -0.002983782649 | ORCA | -2.68e-10 | 2.68e-10 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E_corr | -0.213946620116 | -0.213946613433 | ORCA | -6.68e-09 | 6.68e-09 | 1e-08 | yes |
| M2 | h2o RHF cc-pvdz fc1 | mp4 E_total | -76.240714617491 | -76.240714610705 | ORCA | -6.79e-09 | 6.79e-09 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | E_HF | -56.148609807252 | -56.148609807253 | pyscf | 1.17e-12 | 1.36e-12 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | MP2 E_corr | -0.186675303227 | -0.186675303217 | pyscf | -1.04e-11 | 1.04e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | MP2 E_ss | -0.042104138075 | -0.042104138070 | pyscf | -5.11e-12 | 5.11e-12 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | MP2 E_os | -0.144571165152 | -0.144571165146 | pyscf | -5.30e-12 | 5.30e-12 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | E_HF | -56.148609807252 | -56.148609807174 | ORCA | -7.83e-11 | 7.83e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | MP2 E_corr | -0.186675303227 | -0.186675303324 | ORCA | 9.70e-11 | 9.70e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp3 E2 | -0.186675303227 | -0.186675303217 | pyscf | -1.04e-11 | 1.04e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp3 E3 | -0.013290825796 | -0.013290825614 | ORCA | -1.82e-10 | 1.82e-10 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4sdq E2 | -0.186675303227 | -0.186675303217 | pyscf | -1.04e-11 | 1.04e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4sdq E3 | -0.013290825796 | -0.013290825614 | ORCA | -1.82e-10 | 1.82e-10 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E2 | -0.186675303227 | -0.186675303217 | pyscf | -1.04e-11 | 1.04e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E3 | -0.013290825796 | -0.013290825614 | ORCA | -1.82e-10 | 1.82e-10 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4sdq E4(SDQ) | -0.002305100066 | -0.002305099966 | ORCA | -9.99e-11 | 9.99e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E4(SDQ) | -0.002305100066 | -0.002305099966 | ORCA | -9.99e-11 | 9.99e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E4(T) | -0.003618562487 | -0.003618562602 | ORCA | 1.15e-10 | 1.15e-10 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E_corr | -0.205889791576 | -0.205889791506 | ORCA | -7.03e-11 | 7.03e-11 | 1e-08 | yes |
| M3 | nh3 RHF def2-svp fc1 | mp4 E_total | -56.354499598828 | -56.354499598681 | ORCA | -1.47e-10 | 1.47e-10 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | E_HF | -100.063324317111 | -100.063324317109 | pyscf | -1.46e-12 | 1.46e-12 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | MP2 E_corr | -0.285925935569 | -0.285925935557 | pyscf | -1.18e-11 | 1.18e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | MP2 E_ss | -0.070669201910 | -0.070669201907 | pyscf | -3.22e-12 | 3.22e-12 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | MP2 E_os | -0.215256733659 | -0.215256733651 | pyscf | -8.55e-12 | 8.55e-12 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | E_HF | -100.063324317111 | -100.063324316975 | ORCA | -1.36e-10 | 1.36e-10 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | MP2 E_corr | -0.285925935569 | -0.285925935554 | ORCA | -1.51e-11 | 1.51e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp3 E2 | -0.285925935569 | -0.285925935557 | pyscf | -1.18e-11 | 1.18e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp3 E3 | -0.000906258626 | -0.000906258581 | ORCA | -4.53e-11 | 4.53e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4sdq E2 | -0.285925935569 | -0.285925935557 | pyscf | -1.18e-11 | 1.18e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4sdq E3 | -0.000906258626 | -0.000906258581 | ORCA | -4.53e-11 | 4.53e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E2 | -0.285925935569 | -0.285925935557 | pyscf | -1.18e-11 | 1.18e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E3 | -0.000906258626 | -0.000906258581 | ORCA | -4.53e-11 | 4.53e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4sdq E4(SDQ) | -0.002629929932 | -0.002629929928 | ORCA | -4.30e-12 | 4.30e-12 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E4(SDQ) | -0.002629929932 | -0.002629929928 | ORCA | -4.30e-12 | 4.30e-12 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E4(T) | -0.006624582250 | -0.006624582265 | ORCA | 1.52e-11 | 1.52e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E_corr | -0.296086706378 | -0.296086706328 | ORCA | -4.96e-11 | 4.96e-11 | 1e-08 | yes |
| M4 | hf RHF def2-tzvp fc0 | mp4 E_total | -100.359411023489 | -100.359411023302 | ORCA | -1.87e-10 | 1.87e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | E_HF | -108.852176172864 | -108.852176172863 | pyscf | -1.24e-12 | 1.39e-12 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | MP2 E_corr | -0.309383377952 | -0.309383377992 | pyscf | 3.96e-11 | 3.96e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | MP2 E_ss | -0.082529787668 | -0.082529787678 | pyscf | 1.02e-11 | 1.02e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | MP2 E_os | -0.226853590284 | -0.226853590313 | pyscf | 2.94e-11 | 2.94e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | E_HF | -108.852176172864 | -108.852176172742 | ORCA | -1.22e-10 | 1.22e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | MP2 E_corr | -0.309383377952 | -0.309383378691 | ORCA | 7.39e-10 | 7.39e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp3 E2 | -0.309383377952 | -0.309383377992 | pyscf | 3.96e-11 | 3.96e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp3 E3 | 0.006120377572 | 0.006120377703 | ORCA | -1.31e-10 | 1.31e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4sdq E2 | -0.309383377952 | -0.309383377992 | pyscf | 3.96e-11 | 3.96e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4sdq E3 | 0.006120377572 | 0.006120377703 | ORCA | -1.31e-10 | 1.31e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E2 | -0.309383377952 | -0.309383377992 | pyscf | 3.96e-11 | 3.96e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E3 | 0.006120377572 | 0.006120377703 | ORCA | -1.31e-10 | 1.31e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4sdq E4(SDQ) | -0.009569284703 | -0.009569284729 | ORCA | 2.62e-11 | 2.62e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E4(SDQ) | -0.009569284703 | -0.009569284729 | ORCA | 2.62e-11 | 2.62e-11 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E4(T) | -0.014299454505 | -0.014299454511 | ORCA | 5.95e-12 | 5.95e-12 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E_corr | -0.327131739588 | -0.327131740228 | ORCA | 6.40e-10 | 6.40e-10 | 1e-08 | yes |
| M5 | n2 RHF def2-svp fc2 | mp4 E_total | -109.179307912452 | -109.179307912969 | ORCA | 5.17e-10 | 5.17e-10 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | E_HF | -75.325108417977 | -75.325108417977 | pyscf | -1.99e-13 | 1.99e-13 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | MP2 E_corr | -0.150605328139 | -0.150605328180 | pyscf | 4.08e-11 | 4.08e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | MP2 E_ss | -0.036629989581 | -0.036629989597 | pyscf | 1.58e-11 | 1.58e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | MP2 E_os | -0.113975338558 | -0.113975338583 | pyscf | 2.51e-11 | 2.51e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | E_HF | -75.325108417977 | -75.325108417872 | ORCA | -1.05e-10 | 1.05e-10 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | MP2 E_corr | -0.150605328139 | -0.150605333554 | ORCA | 5.41e-09 | 5.41e-09 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp3 E2 | -0.150605328139 | -0.150605328180 | pyscf | 4.08e-11 | 4.08e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp3 E3 | -0.012253441926 | -0.012253440734 | ORCA | -1.19e-09 | 1.19e-09 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4sdq E2 | -0.150605328139 | -0.150605328180 | pyscf | 4.08e-11 | 4.08e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4sdq E3 | -0.012253441926 | -0.012253440734 | ORCA | -1.19e-09 | 1.19e-09 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E2 | -0.150605328139 | -0.150605328180 | pyscf | 4.08e-11 | 4.08e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E3 | -0.012253441926 | -0.012253440734 | ORCA | -1.19e-09 | 1.19e-09 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4sdq E4(SDQ) | -0.001677996787 | -0.001677996652 | ORCA | -1.35e-10 | 1.35e-10 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E4(SDQ) | -0.001677996787 | -0.001677996652 | ORCA | -1.35e-10 | 1.35e-10 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E4(T) | -0.001529912839 | -0.001529912922 | ORCA | 8.32e-11 | 8.32e-11 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E_corr | -0.166066679691 | -0.166066683862 | ORCA | 4.17e-09 | 4.17e-09 | 1e-08 | yes |
| M6 | oh UHF def2-svp fc0 | mp4 E_total | -75.491175097668 | -75.491175101734 | ORCA | 4.07e-09 | 4.07e-09 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | E_HF | -39.532955446930 | -39.532955446929 | pyscf | -2.63e-13 | 3.27e-13 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | MP2 E_corr | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | MP2 E_ss | -0.023933628445 | -0.023933628452 | pyscf | 7.28e-12 | 7.28e-12 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | MP2 E_os | -0.102414068282 | -0.102414068345 | pyscf | 6.30e-11 | 6.30e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | E_HF | -39.532955446930 | -39.532955446875 | ORCA | -5.47e-11 | 5.48e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | MP2 E_corr | -0.126347696727 | -0.126347697944 | ORCA | 1.22e-09 | 1.22e-09 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp3 E2 | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp3 E3 | -0.018450965377 | -0.018450965360 | ORCA | -1.68e-11 | 1.68e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4sdq E2 | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4sdq E3 | -0.018450965377 | -0.018450965360 | ORCA | -1.68e-11 | 1.68e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E2 | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E3 | -0.018450965377 | -0.018450965360 | ORCA | -1.68e-11 | 1.68e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4sdq E4(SDQ) | -0.002715531453 | -0.002715531384 | ORCA | -6.89e-11 | 6.89e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E4(SDQ) | -0.002715531453 | -0.002715531384 | ORCA | -6.89e-11 | 6.89e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E4(T) | -0.002043984101 | -0.002043984129 | ORCA | 2.80e-11 | 2.80e-11 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E_corr | -0.149558177657 | -0.149558178817 | ORCA | 1.16e-09 | 1.16e-09 | 1e-08 | yes |
| M7 | ch3 UHF def2-svp fc1 | mp4 E_total | -39.682513624587 | -39.682513625692 | ORCA | 1.10e-09 | 1.10e-09 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | E_HF | -149.627757503689 | -149.627757503689 | pyscf | -3.69e-13 | 3.69e-13 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | MP2 E_corr | -0.344715452348 | -0.344715452430 | pyscf | 8.19e-11 | 8.19e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | MP2 E_ss | -0.105730946622 | -0.105730946652 | pyscf | 2.99e-11 | 2.99e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | MP2 E_os | -0.238984505726 | -0.238984505778 | pyscf | 5.20e-11 | 5.20e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | E_HF | -149.627757503689 | -149.627757503540 | ORCA | -1.49e-10 | 1.49e-10 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | MP2 E_corr | -0.344715452348 | -0.344715452908 | ORCA | 5.60e-10 | 5.60e-10 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp3 E2 | -0.344715452348 | -0.344715452430 | pyscf | 8.19e-11 | 8.19e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp3 E3 | 0.004224224517 | 0.004224223370 | ORCA | 1.15e-09 | 1.15e-09 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4sdq E2 | -0.344715452348 | -0.344715452430 | pyscf | 8.19e-11 | 8.19e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4sdq E3 | 0.004224224517 | 0.004224223370 | ORCA | 1.15e-09 | 1.15e-09 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E2 | -0.344715452348 | -0.344715452430 | pyscf | 8.19e-11 | 8.19e-11 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E3 | 0.004224224517 | 0.004224223370 | ORCA | 1.15e-09 | 1.15e-09 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4sdq E4(SDQ) | -0.008846502219 | -0.008846501762 | ORCA | -4.57e-10 | 4.57e-10 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E4(SDQ) | -0.008846502219 | -0.008846501762 | ORCA | -4.57e-10 | 4.57e-10 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E4(T) | -0.011246738414 | -0.011246738307 | ORCA | -1.07e-10 | 1.07e-10 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E_corr | -0.360584468464 | -0.360584469607 | ORCA | 1.14e-09 | 1.14e-09 | 1e-08 | yes |
| M8 | o2 UHF cc-pvdz fc2 | mp4 E_total | -149.988341972153 | -149.988341973147 | ORCA | 9.94e-10 | 9.94e-10 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | E_HF | -75.960969833601 | -75.960969833600 | pyscf | -1.49e-12 | 1.49e-12 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | naux | 76.000000000000 | 76.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_corr | -0.201099986089 | -0.201099986078 | pyscf | -1.07e-11 | 1.07e-11 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_os | -0.150566421684 | -0.150566421671 | pyscf | -1.26e-11 | 1.26e-11 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_ss | -0.050533564405 | -0.050533564407 | pyscf | 1.83e-12 | 1.83e-12 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-CCSD(T) e_mp2 | -0.201099986089 | -0.201099986078 | pyscf | -1.07e-11 | 1.07e-11 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-CCSD E_corr | -0.210858717424 | -0.210858717431 | pyscf | 7.07e-12 | 7.07e-12 | 1e-08 | yes |
| D1 | h2o RHF def2-svp fc1 aux=def2-svp-rifit | DF-(T) | -0.002988762050 | -0.002988762050 | pyscf | 4.07e-13 | 4.07e-13 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | E_HF | -56.217960410822 | -56.217960410812 | pyscf | -9.59e-12 | 9.59e-12 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | naux | 121.000000000000 | 121.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-MP2 E_corr | -0.225648775373 | -0.225648775295 | pyscf | -7.84e-11 | 7.84e-11 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-MP2 E_os | -0.174782287940 | -0.174782287892 | pyscf | -4.81e-11 | 4.81e-11 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-MP2 E_ss | -0.050866487434 | -0.050866487403 | pyscf | -3.03e-11 | 3.03e-11 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-CCSD(T) e_mp2 | -0.225648775373 | -0.225648775295 | pyscf | -7.84e-11 | 7.84e-11 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-CCSD E_corr | -0.239450277637 | -0.239450277626 | pyscf | -1.09e-11 | 1.09e-11 | 1e-08 | yes |
| D2 | nh3 RHF def2-tzvp fc1 aux=def2-tzvp-rifit | DF-(T) | -0.006939750975 | -0.006939750969 | pyscf | -6.42e-12 | 6.42e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | E_HF | -113.778304639995 | -113.778304639987 | pyscf | -8.47e-12 | 8.57e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | naux | 124.000000000000 | 124.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-MP2 E_corr | -0.316361403923 | -0.316361403927 | pyscf | 3.93e-12 | 3.93e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-MP2 E_os | -0.238064717658 | -0.238064717653 | pyscf | -5.65e-12 | 5.65e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-MP2 E_ss | -0.078296686265 | -0.078296686275 | pyscf | 9.57e-12 | 9.57e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-CCSD(T) e_mp2 | -0.316361403923 | -0.316361403927 | pyscf | 3.93e-12 | 3.93e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-CCSD E_corr | -0.332143014691 | -0.332143014682 | pyscf | -9.25e-12 | 9.25e-12 | 1e-08 | yes |
| D3 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit | DF-(T) | -0.009874302078 | -0.009874302076 | pyscf | -2.36e-12 | 2.36e-12 | 1e-08 | yes |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | E_HF | -76.026767997375 | -76.026767997375 | pyscf | 7.53e-13 | 7.53e-13 | 1e-08 | yes |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | naux | 160.000000000000 | 151.000000000000 | pyscf | 9.00e+00 | 9.00e+00 | 0 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-MP2 E_corr | -0.201708023722 | -0.201715449687 | pyscf | 7.43e-06 | 7.43e-06 | 1e-07 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-MP2 E_os | -0.150961205206 | -0.150939695792 | pyscf | -2.15e-05 | 2.15e-05 | 1e-07 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-MP2 E_ss | -0.050746818516 | -0.050775753896 | pyscf | 2.89e-05 | 2.89e-05 | 1e-07 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-CCSD(T) e_mp2 | -0.201708023722 | -0.201715449687 | pyscf | 7.43e-06 | 7.43e-06 | 1e-07 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-CCSD E_corr | -0.211284028618 | -0.211369420924 | pyscf | 8.54e-05 | 8.54e-05 | 1e-07 | **NO** |
| D4 | h2o RHF cc-pvdz fc1 aux=autoaux | DF-(T) | -0.003041488112 | -0.003042729334 | pyscf | 1.24e-06 | 1.24e-06 | 1e-07 | **NO** |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | E_HF | -39.532955446930 | -39.532955446929 | pyscf | -2.63e-13 | 3.27e-13 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | naux | 90.000000000000 | 90.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_corr | -0.126267066070 | -0.126267066140 | pyscf | 7.02e-11 | 7.02e-11 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_os | -0.102326059518 | -0.102326059581 | pyscf | 6.29e-11 | 6.29e-11 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-MP2 E_ss | -0.023941006551 | -0.023941006558 | pyscf | 7.29e-12 | 7.29e-12 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-CCSD(T) e_mp2 | -0.126267066070 | -0.126267066140 | pyscf | 7.02e-11 | 7.02e-11 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-CCSD E_corr | -0.148409486518 | -0.148409486531 | pyscf | 1.33e-11 | 1.33e-11 | 1e-08 | yes |
| D5 | ch3 UHF def2-svp fc1 aux=def2-svp-rifit | DF-(T) | -0.002632590869 | -0.002632590871 | pyscf | 1.32e-12 | 1.32e-12 | 1e-08 | yes |
| D6 | o2 UHF def2-tzvp fc0 aux=def2-tzvp-rifit | E_HF | -149.683244399425 | -149.683244399419 | pyscf | -6.74e-12 | 6.79e-12 | 1e-08 | yes |
| D6 | o2 UHF def2-tzvp fc0 aux=def2-tzvp-rifit | naux | 152.000000000000 | 152.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D6 | o2 UHF def2-tzvp fc0 aux=def2-tzvp-rifit | DF-MP2 E_corr | -0.468686972030 | -0.468686971886 | pyscf | -1.44e-10 | 1.44e-10 | 1e-08 | yes |
| D6 | o2 UHF def2-tzvp fc0 aux=def2-tzvp-rifit | DF-MP2 E_os | -0.339539496594 | -0.339539496508 | pyscf | -8.63e-11 | 8.63e-11 | 1e-08 | yes |
| D6 | o2 UHF def2-tzvp fc0 aux=def2-tzvp-rifit | DF-MP2 E_ss | -0.129147475435 | -0.129147475378 | pyscf | -5.77e-11 | 5.77e-11 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | E_HF | -75.393846033475 | -75.393846033475 | pyscf | -2.84e-14 | 2.84e-14 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | naux | 62.000000000000 | 62.000000000000 | pyscf | 0.00e+00 | 0.00e+00 | 0 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-MP2 E_corr | -0.148920860265 | -0.148920860274 | pyscf | 9.30e-12 | 9.30e-12 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-MP2 E_os | -0.112722793407 | -0.112722793409 | pyscf | 2.14e-12 | 2.14e-12 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-MP2 E_ss | -0.036198066857 | -0.036198066865 | pyscf | 7.16e-12 | 7.16e-12 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-CCSD(T) e_mp2 | -0.148920860265 | -0.148920860274 | pyscf | 9.30e-12 | 9.30e-12 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-CCSD E_corr | -0.163756120561 | -0.163756120563 | pyscf | 1.61e-12 | 1.61e-12 | 1e-08 | yes |
| D7 | oh UHF cc-pvdz fc1 aux=def2-svp-rifit | DF-(T) | -0.001731076246 | -0.001731076246 | pyscf | 3.65e-13 | 3.65e-13 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | E_HF | -75.960969833601 | -75.960969833599 | pyscf | -1.55e-12 | 1.55e-12 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lmp2 e_mp2_full | -0.201183882786 | -0.201183882776 | pyscf | -1.08e-11 | 1.08e-11 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lmp2 e_mp2 | -0.201183882786 | -0.201183882776 | pyscf | -1.08e-11 | 1.08e-11 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lccsd(t) e_mp2_full | -0.201183882786 | -0.201183882776 | pyscf | -1.08e-11 | 1.08e-11 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lccsd(t) e_ccsd | -0.210786909996 | -0.210786910003 | pyscf | 6.89e-12 | 6.89e-12 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lccsd(t) e_ccsd_corrected | -0.210786909996 | -0.210786910003 | pyscf | 6.89e-12 | 6.89e-12 | 1e-08 | yes |
| L1 | h2o RHF def2-svp fc1 lno=0 | lccsd(t) e_triples | -0.002985858794 | -0.002985858794 | pyscf | 4.06e-13 | 4.06e-13 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | E_HF | -113.778304639995 | -113.778304639987 | pyscf | -8.33e-12 | 8.33e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lmp2 e_mp2_full | -0.316361403923 | -0.316361403927 | pyscf | 3.96e-12 | 3.96e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lmp2 e_mp2 | -0.316361403923 | -0.316361403927 | pyscf | 3.96e-12 | 3.96e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lccsd(t) e_mp2_full | -0.316361403923 | -0.316361403927 | pyscf | 3.96e-12 | 3.96e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lccsd(t) e_ccsd | -0.332143014691 | -0.332143014682 | pyscf | -9.25e-12 | 9.25e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lccsd(t) e_ccsd_corrected | -0.332143014691 | -0.332143014682 | pyscf | -9.25e-12 | 9.25e-12 | 1e-08 | yes |
| L2 | ch2o RHF def2-svp fc2 aux=def2-svp-rifit lno=0 | lccsd(t) e_triples | -0.009874302078 | -0.009874302076 | pyscf | -2.36e-12 | 2.36e-12 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | E_HF | -39.532955446930 | -39.532955446930 | pyscf | -2.20e-13 | 2.98e-13 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lmp2 e_mp2_full | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lmp2 e_mp2 | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lccsd(t) e_mp2_full | -0.126347696727 | -0.126347696797 | pyscf | 7.03e-11 | 7.03e-11 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lccsd(t) e_ccsd | -0.148391631213 | -0.148391631227 | pyscf | 1.36e-11 | 1.36e-11 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lccsd(t) e_ccsd_corrected | -0.148391631213 | -0.148391631227 | pyscf | 1.36e-11 | 1.36e-11 | 1e-08 | yes |
| L3 | ch3 UHF def2-svp fc1 lno=0 | lccsd(t) e_triples | -0.002629035801 | -0.002629035803 | pyscf | 1.35e-12 | 1.35e-12 | 1e-08 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | E_HF | -113.778304639995 | -113.778304639987 | pyscf | -8.44e-12 | 8.44e-12 | 1e-08 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | lmp2 e_mp2_full | -0.316449934443 | -0.316449934447 | pyscf | 3.61e-12 | 3.61e-12 | 1e-08 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | lmp2 e_mp2 | -0.316436497224 | -0.316449934447 | pyscf | 1.34e-05 | 1.34e-05 | 0.001 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | lccsd(t) e_mp2_full | -0.316449934443 | -0.316449934447 | pyscf | 3.61e-12 | 3.61e-12 | 1e-08 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | lccsd(t) e_ccsd_corrected | -0.331970328443 | -0.331972910379 | pyscf | 2.58e-06 | 2.58e-06 | 0.001 | yes |
| L4 | ch2o RHF def2-svp fc2 lno=1e-06 | lccsd(t) e_triples | -0.009851843703 | -0.009871237196 | pyscf | 1.94e-05 | 1.94e-05 | 0.001 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | E_HF | -56.217960410822 | -56.217960410812 | pyscf | -9.66e-12 | 9.66e-12 | 1e-08 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | lmp2 e_mp2_full | -0.225709849288 | -0.225709849210 | pyscf | -7.85e-11 | 7.85e-11 | 1e-08 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | lmp2 e_mp2 | -0.225618403343 | -0.225709849210 | pyscf | 9.14e-05 | 9.14e-05 | 0.001 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | lccsd(t) e_mp2_full | -0.225709849288 | -0.225709849210 | pyscf | -7.85e-11 | 7.85e-11 | 1e-08 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | lccsd(t) e_ccsd_corrected | -0.239295672247 | -0.239268110473 | pyscf | -2.76e-05 | 2.76e-05 | 0.001 | yes |
| L5 | nh3 RHF def2-tzvp fc1 lno=1e-06 boys | lccsd(t) e_triples | -0.006909609795 | -0.006934025544 | pyscf | 2.44e-05 | 2.44e-05 | 0.001 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | E_HF | -39.577695323687 | -39.577695323686 | pyscf | -1.02e-12 | 1.02e-12 | 1e-08 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | lmp2 e_mp2_full | -0.149918030505 | -0.149918030432 | pyscf | -7.36e-11 | 7.36e-11 | 1e-08 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | lmp2 e_mp2 | -0.149689257823 | -0.149918030432 | pyscf | 2.29e-04 | 2.29e-04 | 0.001 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | lccsd(t) e_mp2_full | -0.149918030505 | -0.149918030432 | pyscf | -7.36e-11 | 7.36e-11 | 1e-08 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | lccsd(t) e_ccsd_corrected | -0.171800458275 | -0.171665171048 | pyscf | -1.35e-04 | 1.35e-04 | 0.001 | yes |
| L6 | ch3 UHF def2-tzvp fc1 lno=1e-06 | lccsd(t) e_triples | -0.004203624619 | -0.004310688674 | pyscf | 1.07e-04 | 1.07e-04 | 0.001 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | E_HF | -138.929349243443 | -138.929349243461 | pyscf | 1.72e-11 | 1.72e-11 | 1e-08 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | lmp2 e_mp2_full | -0.331812808205 | -0.331812808140 | pyscf | -6.50e-11 | 6.50e-11 | 1e-08 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | lmp2 e_mp2 | -0.331812029757 | -0.331812808140 | pyscf | 7.78e-07 | 7.78e-07 | 0.001 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | lccsd(t) e_mp2_full | -0.331812808205 | -0.331812808140 | pyscf | -6.50e-11 | 6.50e-11 | 1e-08 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | lccsd(t) e_ccsd_corrected | -0.353365400742 | -0.353366436903 | pyscf | 1.04e-06 | 1.04e-06 | 0.001 | yes |
| L7 | ch3f RHF def2-svp fc2 lno=1e-07 | lccsd(t) e_triples | -0.006176623870 | -0.006177488732 | pyscf | 8.65e-07 | 8.65e-07 | 0.001 | yes |

## Memory levels (largest difference of any energy field against memory_mb 8000)

| case | memory_mb | max diff | field | pass |
|---|---|---|---|---|
| R1 | 200 | 0.0e+00 | scf.energy | yes |
| R1 | 50 | 0.0e+00 | scf.energy | yes |
| R1 | 5 | 8.3e-17 | post.ccsd(t).e_ccsd_corr | yes |
| R1 | 0.5 | 2.8e-17 | post.mp2.e_opposite_spin | yes |
| R2 | 200 | 0.0e+00 | scf.energy | yes |
| R2 | 50 | 0.0e+00 | scf.energy | yes |
| R2 | 5 | 5.6e-17 | post.mp2.e_opposite_spin | yes |
| R2 | 0.5 | 2.8e-17 | post.mp2.e_opposite_spin | yes |
| R3 | 200 | 0.0e+00 | scf.energy | yes |
| R3 | 50 | 1.9e-16 | post.mp2.e_opposite_spin | yes |
| R3 | 5 | 1.4e-16 | post.mp2.e_opposite_spin | yes |
| R3 | 0.5 | 1.9e-16 | post.mp2.e_opposite_spin | yes |
| R4 | 200 | 0.0e+00 | scf.energy | yes |
| R4 | 50 | 0.0e+00 | scf.energy | yes |
| R4 | 5 | 3.3e-16 | post.mp2.e_opposite_spin | yes |
| R4 | 0.5 | 3.3e-16 | post.mp2.e_opposite_spin | yes |
| R5 | 200 | 2.2e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R5 | 50 | 3.5e-16 | post.mp2.e_same_spin | yes |
| R5 | 5 | 4.0e-13 | scf.components.one_electron | yes |
| R5 | 0.5 | 4.0e-13 | scf.components.one_electron | yes |
| R6 | 200 | 0.0e+00 | scf.energy | yes |
| R6 | 50 | 0.0e+00 | scf.energy | yes |
| R6 | 5 | 1.7e-16 | post.mp2.e_opposite_spin | yes |
| R6 | 0.5 | 1.2e-13 | scf.components.coulomb | yes |
| R7 | 200 | 0.0e+00 | scf.energy | yes |
| R7 | 50 | 0.0e+00 | scf.energy | yes |
| R7 | 5 | 2.2e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R7 | 0.5 | 1.9e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R8 | 200 | 8.9e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R8 | 50 | 8.3e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R8 | 5 | 2.6e-13 | scf.components.coulomb | yes |
| R8 | 0.5 | 2.6e-13 | scf.components.coulomb | yes |
| R9 | 200 | 0.0e+00 | scf.energy | yes |
| R9 | 50 | 1.1e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R9 | 5 | 2.2e-16 | post.mp2.e_corr | yes |
| R9 | 0.5 | 3.7e-13 | scf.components.one_electron | yes |
| R10 | 200 | 0.0e+00 | scf.energy | yes |
| R10 | 50 | 5.6e-17 | post.ccsd(t).e_ccsd_corr | yes |
| R10 | 5 | 1.1e-16 | post.mp2.e_opposite_spin | yes |
| R10 | 0.5 | 4.0e-13 | scf.components.one_electron | yes |
| R11 | 200 | 4.4e-16 | post.ccsd(t).e_ccsd_corr | yes |
| R11 | 50 | 2.4e-13 | scf.energy | yes |
| R11 | 5 | 2.4e-13 | scf.energy | yes |
| R11 | 0.5 | 2.4e-13 | scf.energy | yes |
| U1 | 200 | 0.0e+00 | scf.energy | yes |
| U1 | 50 | 2.8e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U1 | 5 | 1.1e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U1 | 0.5 | 9.9e-14 | scf.components.one_electron | yes |
| U2 | 200 | 0.0e+00 | scf.energy | yes |
| U2 | 50 | 1.1e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U2 | 5 | 5.6e-17 | post.mp2.e_corr | yes |
| U2 | 0.5 | 1.4e-13 | scf.components.one_electron | yes |
| U3 | 200 | 8.7e-19 | post.ccsd(t).e_triples | yes |
| U3 | 50 | 1.1e-16 | post.mp2.e_same_spin | yes |
| U3 | 5 | 1.1e-16 | post.mp2.e_same_spin | yes |
| U3 | 0.5 | 1.1e-16 | post.mp2.e_same_spin | yes |
| U4 | 200 | 0.0e+00 | scf.energy | yes |
| U4 | 50 | 2.8e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U4 | 5 | 8.3e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U4 | 0.5 | 8.3e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U5 | 200 | 2.8e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U5 | 50 | 2.8e-17 | post.ccsd(t).e_ccsd_corr | yes |
| U5 | 5 | 5.6e-17 | post.mp2.e_corr | yes |
| U5 | 0.5 | 1.3e-13 | scf.energy | yes |
| U6 | 200 | 0.0e+00 | scf.energy | yes |
| U6 | 50 | 1.7e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U6 | 5 | 1.7e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U6 | 0.5 | 5.7e-14 | scf.components.one_electron | yes |
| U7 | 200 | 0.0e+00 | scf.energy | yes |
| U7 | 50 | 1.1e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U7 | 5 | 1.7e-16 | post.ccsd(t).e_ccsd_corr | yes |
| U7 | 0.5 | 1.7e-16 | post.ccsd(t).e_ccsd_corr | yes |
| M1 | 200 | 0.0e+00 | scf.energy | yes |
| M1 | 50 | 3.5e-17 | post.mp2.e_same_spin | yes |
| M1 | 5 | 5.6e-17 | post.mp2.e_opposite_spin | yes |
| M1 | 0.5 | 2.8e-17 | post.mp4sdq.e2 | yes |
| M2 | 200 | 0.0e+00 | scf.energy | yes |
| M2 | 50 | 5.6e-17 | post.mp4.e_corr | yes |
| M2 | 5 | 3.9e-16 | post.mp2.e_opposite_spin | yes |
| M2 | 0.5 | 3.9e-16 | post.mp2.e_opposite_spin | yes |
| M3 | 200 | 0.0e+00 | scf.energy | yes |
| M3 | 50 | 2.8e-17 | post.mp4sdq.e_corr | yes |
| M3 | 5 | 1.7e-16 | post.mp2.e_opposite_spin | yes |
| M3 | 0.5 | 1.9e-13 | scf.energy | yes |
| M4 | 200 | 0.0e+00 | scf.energy | yes |
| M4 | 50 | 1.1e-16 | post.mp4sdq.e_corr | yes |
| M4 | 5 | 1.1e-16 | post.mp2.e_corr | yes |
| M4 | 0.5 | 1.7e-16 | post.mp2.e_corr | yes |
| M5 | 200 | 0.0e+00 | scf.energy | yes |
| M5 | 50 | 3.5e-18 | post.mp4sdq.e4_sdq | yes |
| M5 | 5 | 5.6e-17 | post.mp4sdq.e_corr | yes |
| M5 | 0.5 | 2.6e-13 | scf.components.one_electron | yes |
| M6 | 200 | 0.0e+00 | scf.energy | yes |
| M6 | 50 | 2.8e-17 | post.mp2.e_opposite_spin | yes |
| M6 | 5 | 2.8e-17 | post.mp4sdq.e_corr | yes |
| M6 | 0.5 | 2.8e-17 | post.mp4sdq.e_corr | yes |
| M7 | 200 | 0.0e+00 | scf.energy | yes |
| M7 | 50 | 5.6e-17 | post.mp4sdq.e_corr | yes |
| M7 | 5 | 5.6e-17 | post.mp2.e_corr | yes |
| M7 | 0.5 | 9.9e-14 | scf.components.one_electron | yes |
| M8 | 200 | 0.0e+00 | scf.energy | yes |
| M8 | 50 | 5.6e-17 | post.mp4sdq.e_corr | yes |
| M8 | 5 | 1.1e-16 | post.mp3.e_corr | yes |
| M8 | 0.5 | 1.1e-16 | post.mp3.e_corr | yes |
| D1 | 200 | 0.0e+00 | scf.energy | yes |
| D1 | 50 | 3.3e-16 | post.df-ccsd(t).e_ccsd | yes |
| D1 | 5 | 3.3e-16 | post.df-ccsd(t).e_ccsd | yes |
| D1 | 0.5 | 3.3e-16 | post.df-ccsd(t).e_ccsd | yes |
| D2 | 200 | 0.0e+00 | scf.energy | yes |
| D2 | 50 | 6.4e-16 | post.df-ccsd(t).e_ccsd | yes |
| D2 | 5 | 6.4e-16 | post.df-ccsd(t).e_ccsd | yes |
| D2 | 0.5 | 7.8e-14 | scf.components.coulomb | yes |
| D3 | 200 | 0.0e+00 | scf.energy | yes |
| D3 | 50 | 2.2e-16 | post.df-ccsd(t).e_ccsd | yes |
| D3 | 5 | 2.2e-16 | post.df-ccsd(t).e_ccsd | yes |
| D3 | 0.5 | 3.1e-13 | scf.components.one_electron | yes |
| D4 | 200 | 0.0e+00 | scf.energy | yes |
| D4 | 50 | 1.4e-14 | post.df-mp2.e_total | yes |
| D4 | 5 | 1.4e-14 | post.df-mp2.e_total | yes |
| D4 | 0.5 | 1.4e-14 | post.df-mp2.e_total | yes |
| D5 | 200 | 0.0e+00 | scf.energy | yes |
| D5 | 50 | 1.7e-16 | post.df-ccsd(t).e_ccsd | yes |
| D5 | 5 | 1.7e-16 | post.df-ccsd(t).e_ccsd | yes |
| D5 | 0.5 | 9.9e-14 | scf.components.one_electron | yes |
| D6 | 200 | 0.0e+00 | scf.energy | yes |
| D6 | 50 | 1.7e-13 | scf.components.one_electron | yes |
| D6 | 5 | 1.7e-13 | scf.components.one_electron | yes |
| D6 | 0.5 | 1.7e-13 | scf.components.one_electron | yes |
| D7 | 200 | 0.0e+00 | scf.energy | yes |
| D7 | 50 | 2.8e-17 | post.df-ccsd(t).e_ccsd | yes |
| D7 | 5 | 2.8e-17 | post.df-ccsd(t).e_ccsd | yes |
| D7 | 0.5 | 2.8e-17 | post.df-ccsd(t).e_ccsd | yes |
| L1 | 200 | 0.0e+00 | scf.energy | yes |
| L1 | 50 | 3.6e-16 | post.lmp2.e_mp2 | yes |
| L1 | 5 | 3.6e-16 | post.lmp2.e_mp2 | yes |
| L1 | 0.5 | 3.6e-16 | post.lmp2.e_mp2 | yes |
| L2 | 200 | 0.0e+00 | scf.energy | yes |
| L2 | 50 | 3.9e-16 | post.lmp2.e_mp2 | yes |
| L2 | 5 | 3.9e-16 | post.lmp2.e_mp2 | yes |
| L2 | 0.5 | 2.0e-13 | scf.components.coulomb | yes |
| L3 | 200 | 0.0e+00 | scf.energy | yes |
| L3 | 50 | 1.9e-16 | post.lmp2.e_mp2 | yes |
| L3 | 5 | 1.9e-16 | post.lmp2.e_mp2 | yes |
| L3 | 0.5 | 1.1e-13 | scf.components.one_electron | yes |
| L4 | 200 | 0.0e+00 | scf.energy | yes |
| L4 | 50 | 3.9e-16 | post.lccsd(t).e_mp2 | yes |
| L4 | 5 | 3.9e-16 | post.lccsd(t).e_mp2 | yes |
| L4 | 0.5 | 3.9e-16 | post.lccsd(t).e_mp2 | yes |
| L5 | 200 | 0.0e+00 | scf.energy | yes |
| L5 | 50 | 2.8e-16 | post.lccsd(t).e_mp2 | yes |
| L5 | 5 | 2.8e-16 | post.lccsd(t).e_mp2 | yes |
| L5 | 0.5 | 5.7e-14 | scf.components.one_electron | yes |
| L6 | 200 | 0.0e+00 | scf.energy | yes |
| L6 | 50 | 5.6e-17 | post.lmp2.e_mp2 | yes |
| L6 | 5 | 5.6e-17 | post.lmp2.e_mp2 | yes |
| L6 | 0.5 | 7.5e-14 | scf.components.coulomb | yes |
| L7 | 200 | 0.0e+00 | scf.energy | yes |
| L7 | 50 | 4.4e-16 | post.lccsd(t).e_ccsd | yes |
| L7 | 5 | 4.4e-16 | post.lccsd(t).e_ccsd | yes |
| L7 | 0.5 | 4.4e-16 | post.lccsd(t).e_ccsd | yes |

## Notes (written after the comparison)

- D4 (corr_aux=autoaux) is the only failure. DUSK's AutoAux has naux 160, pyscf 151 and ORCA 6.1.1's own AutoAux (`! RI-MP2 AutoAux PrintBasis`, AuxC for O 14s11p10d2f, H 9s2p1d; ref/orca/D4_autoaux) also 151. DUSK adds one g shell on O: src/integrals/autoaux.cpp line 49 uses l_max_aux = min(max(2 l_occ, l_occ + l_max + l_inc), 2 l_max), pyscf/ORCA min(max(2 l_val, l_max + l_inc), 2 l_max). pyscf with its AutoAux plus that g shell (exponent 2.37, ref/autoaux_g.py) gives naux 160 and DF-MP2 -0.201708023704, DF-CCSD -0.211284028629, (T) -0.003041488113: DUSK's D4 numbers within 2e-11. So the DF code is right and the auxiliary basis is not ORCA's AutoAux. A second difference in the same function: l_occ = 1 only up to Z = 18 (pyscf: Z <= 20, i.e. K and Ca get l_val 1; likewise 54 vs 56 for l_val 2); not exercised here.
- Memory routes: verbosity=1 reruns at memory_mb=0.5 (probe/) print 'MO block ... on disk' for conventional MP2/CC/MPn and 'stored integrals ... kept in ...tmp' for the SCF; the df-* and l* runs only spill the SCF integrals (no memory-limited correlation path printed). Largest difference of any energy field against memory_mb 8000: 4e-13 Eh.
- ORCA MP2 differs from pyscf MP2 by up to 9e-9 (DUSK-vs-pyscf 1.2e-10), inside the 1e-8 tolerance; ORCA E_HF within 1.5e-10.
- LNO-truncated local runs (lno 1e-6 / 1e-7) are within 2.3e-4 Eh of the canonical values (largest: L6 CH3 UHF def2-TZVP lmp2).
- ROHF references: `post=mp2` with reference=rohf is refused ('mp2: restricted open-shell references are not supported').

## Internal sum checks failing


## Missing


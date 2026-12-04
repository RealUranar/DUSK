# HF sweep: DUSK vs pyscf 2.15.1 / ORCA 6.1.1

Tolerances: tolerances.md (fixed before the runs). 67 cases, 1198 counted comparisons, 104 outside tolerance. Rows marked (not counted) are diagnostics or DUSK-vs-DUSK.

Classification of each failure is in its note column; follow-up rows ('pyscf follow-up', 'pyscf probe') are the checks.

| case | quantity | DUSK | reference | difference | tolerance | ref | pass | note |
|---|---|---|---|---|---|---|---|---|
| r_h2o_sto-3g | energy | -74.9631468 | -74.9631467756 | 2.44e-08 | 1e-08 | pyscf | **NO** | DUSK sto-3g.gbs digits; pyscf with DUSK file agrees |
| r_h2o_sto-3g | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_sto-3g | E one-electron | -122.358280936 | -122.358280641 | 2.95e-07 | 1e-07 | pyscf | **NO** | DUSK sto-3g.gbs digits; pyscf with DUSK file agrees |
| r_h2o_sto-3g | E two-electron (coulomb+exchange) | 38.2059409072 | 38.2059406361 | 2.71e-07 | 1e-07 | pyscf | **NO** | DUSK sto-3g.gbs digits; pyscf with DUSK file agrees |
| r_h2o_sto-3g | nbf | 7 | 7 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_sto-3g | nmo | 7 | 7 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_sto-3g | smallest overlap eigenvalue | 0.342632657177 | 0.342632679229 | 6.44e-08 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_h2o_sto-3g | occupied orbital energies alpha (max over 5, worst #0) | -20.2423769654 | -20.2423771609 | 1.96e-07 | 1e-06 | pyscf | yes |  |
| r_h2o_sto-3g | LUMO alpha | 0.605693790576 | 0.605693790483 | 9.30e-11 | 1e-06 | pyscf | yes |  |
| r_h2o_sto-3g | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_sto-3g | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_sto-3g | dipole component (au) (max over 3, worst #2) | -0.679642465257 | -0.679642437531 | 2.77e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_sto-3g | Mulliken charge (max over 3, worst #0) | -0.365058179261 | -0.365058121363 | 5.79e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_sto-3g | basis data: pyscf built-in vs DUSK .gbs (not counted) |  |  |  | 1e-08 | pyscf/pyscf | **NO** | RuntimeError('Array shape not consistent: DM (7, 7), eri (55,)') |
| r_h2o_sto-3g | energy at convergence=normal | -74.9631468 | -74.9631467756 | 2.44e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_sto-3g | dipole at convergence=normal (max over 3, worst #2) | -0.679642465086 | -0.679642437531 | 2.76e-08 | 1e-04 | pyscf | yes |  |
| r_h2o_6-31gs | energy | -76.009082907 | -76.009082907 | 1.22e-12 | 1e-08 | pyscf | yes |  |
| r_h2o_6-31gs | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_6-31gs | E one-electron | -123.053513981 | -123.053513992 | 1.10e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_6-31gs | E two-electron (coulomb+exchange) | 37.855237845 | 37.8552378557 | 1.07e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_6-31gs | nbf | 18 | 18 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_6-31gs | nmo | 18 | 18 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_6-31gs | smallest overlap eigenvalue | 0.062461090107 | 0.0624610901021 | 7.86e-11 | 1e-08 | pyscf | yes |  |
| r_h2o_6-31gs | occupied orbital energies alpha (max over 5, worst #0) | -20.5551909555 | -20.55519096 | 4.50e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_6-31gs | LUMO alpha | 0.214484853928 | 0.214484853747 | 1.81e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_6-31gs | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_6-31gs | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_6-31gs | dipole component (au) (max over 3, worst #2) | -0.875822674663 | -0.87582267158 | 3.08e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_6-31gs | Mulliken charge (max over 3, worst #0) | -0.896672991333 | -0.896672992009 | 6.77e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_6-31gs | energy at convergence=normal | -76.009082907 | -76.009082907 | 6.78e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_6-31gs | dipole at convergence=normal (max over 3, worst #2) | -0.875819414203 | -0.87582267158 | 3.26e-06 | 1e-04 | pyscf | yes |  |
| r_h2o_def2-svp | energy | -75.9609698336 | -75.9609698336 | 2.93e-12 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-svp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_def2-svp | E one-electron | -123.031130381 | -123.031130393 | 1.22e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-svp | E two-electron (coulomb+exchange) | 37.880967318 | 37.88096733 | 1.19e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-svp | nbf | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-svp | nmo | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-svp | smallest overlap eigenvalue | 0.03749635341 | 0.0374963534076 | 6.16e-11 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-svp | occupied orbital energies alpha (max over 5, worst #0) | -20.5460607662 | -20.5460607715 | 5.29e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-svp | LUMO alpha | 0.176054036768 | 0.176054036145 | 6.23e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_def2-svp | dipole component (au) (max over 3, worst #2) | -0.841582918363 | -0.841582917005 | 1.36e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-svp | Mulliken charge (max over 3, worst #0) | -0.346620157517 | -0.346620157937 | 4.19e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -75.9609698336 | -75.9609698336 | 1.19e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_h2o_def2-svp | energy at convergence=normal | -75.9609698336 | -75.9609698336 | 3.41e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -0.841582293506 | -0.841582917005 | 6.23e-07 | 1e-04 | pyscf | yes |  |
| r_h2o_def2-tzvp | energy | -76.0589661861 | -76.0589661861 | 2.30e-12 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-tzvp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_def2-tzvp | E one-electron | -123.069408841 | -123.069408905 | 6.48e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-tzvp | E two-electron (coulomb+exchange) | 37.8212494255 | 37.82124949 | 6.45e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-tzvp | nbf | 43 | 43 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-tzvp | nmo | 43 | 43 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-tzvp | smallest overlap eigenvalue | 0.00831801082146 | 0.00831801082036 | 1.32e-10 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-tzvp | occupied orbital energies alpha (max over 5, worst #0) | -20.5600078215 | -20.5600078439 | 2.24e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-tzvp | LUMO alpha | 0.127532878368 | 0.12753287611 | 2.26e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.851770935097 | -0.851770964703 | 2.96e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-tzvp | Mulliken charge (max over 3, worst #0) | -0.686516936728 | -0.686516934545 | 2.18e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -76.0589661861 | -76.0589661861 | 5.40e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_h2o_def2-tzvp | energy at convergence=normal | -76.0589661861 | -76.0589661861 | 6.41e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -0.851768742638 | -0.851770964703 | 2.22e-06 | 1e-04 | pyscf | yes |  |
| r_h2o_def2-tzvp | energy | -76.0589661861 | -76.0589661857 | 4.06e-10 | 1e-06 | ORCA | yes |  |
| r_h2o_def2-tzvp | HOMO alpha | -0.508121340872 | -0.508121 | 3.41e-07 | 1e-05 | ORCA | yes |  |
| r_h2o_def2-tzvp | LUMO alpha | 0.127532878368 | 0.127533 | 1.22e-07 | 1e-05 | ORCA | yes |  |
| r_h2o_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.851770935097 | -0.851771382 | 4.47e-07 | 1e-04 | ORCA | yes |  |
| r_h2o_def2-tzvp | Mulliken charge (max over 3, worst #1) | 0.343258468364 | 0.343259 | 5.32e-07 | 1e-05 | ORCA | yes |  |
| r_h2o_def2-qzvp | energy | -76.0667027334 | -76.0667027334 | 1.00e-11 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-qzvp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_def2-qzvp | E one-electron | -123.060576771 | -123.060576798 | 2.63e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-qzvp | E two-electron (coulomb+exchange) | 37.804680809 | 37.804680835 | 2.60e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_def2-qzvp | nbf | 117 | 117 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-qzvp | nmo | 117 | 117 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_def2-qzvp | smallest overlap eigenvalue | 0.000309556484529 | 0.000309556484463 | 2.12e-10 | 1e-08 | pyscf | yes |  |
| r_h2o_def2-qzvp | occupied orbital energies alpha (max over 5, worst #0) | -20.5634550551 | -20.5634550637 | 8.58e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-qzvp | LUMO alpha | 0.104282127196 | 0.104282126201 | 9.95e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-qzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_def2-qzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_def2-qzvp | dipole component (au) (max over 3, worst #2) | -0.7958476511 | -0.795847683384 | 3.23e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-qzvp | Mulliken charge (max over 3, worst #0) | -0.500670352708 | -0.500670363331 | 1.06e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-qzvp | energy at convergence=normal | -76.0667027334 | -76.0667027334 | 1.99e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_def2-qzvp | dipole at convergence=normal (max over 3, worst #2) | -0.795847328773 | -0.795847683384 | 3.55e-07 | 1e-04 | pyscf | yes |  |
| r_h2o_cc-pvdz | energy | -76.0267679974 | -76.0267679974 | 1.59e-12 | 1e-08 | pyscf | yes |  |
| r_h2o_cc-pvdz | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_cc-pvdz | E one-electron | -123.139657233 | -123.139657247 | 1.31e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_cc-pvdz | E two-electron (coulomb+exchange) | 37.9236960071 | 37.9236960199 | 1.28e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_cc-pvdz | nbf | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_cc-pvdz | nmo | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_cc-pvdz | smallest overlap eigenvalue | 0.0175878796234 | 0.0341729660752 | 4.85e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_h2o_cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -20.5507578839 | -20.55075789 | 6.17e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvdz | LUMO alpha | 0.185379743482 | 0.185379742751 | 7.31e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.811625078464 | -0.811625076734 | 1.73e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvdz | Mulliken charge (max over 3, worst #0) | -0.305386619593 | -0.305386620429 | 8.36e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -76.0267679974 | -76.0267679974 | 3.55e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_h2o_cc-pvdz | energy at convergence=normal | -76.0267679974 | -76.0267679974 | 2.13e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | -0.81162441974 | -0.811625076734 | 6.57e-07 | 1e-04 | pyscf | yes |  |
| r_h2o_cc-pvtz | energy | -76.0570982357 | -76.0570982357 | 1.96e-12 | 1e-08 | pyscf | yes |  |
| r_h2o_cc-pvtz | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_cc-pvtz | E one-electron | -123.108060167 | -123.108060164 | 3.14e-09 | 1e-07 | pyscf | yes |  |
| r_h2o_cc-pvtz | E two-electron (coulomb+exchange) | 37.8617687028 | 37.8617686993 | 3.43e-09 | 1e-07 | pyscf | yes |  |
| r_h2o_cc-pvtz | nbf | 58 | 58 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_cc-pvtz | nmo | 58 | 58 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_cc-pvtz | smallest overlap eigenvalue | 0.00257759312124 | 0.00250466485981 | 2.91e-02 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_h2o_cc-pvtz | occupied orbital energies alpha (max over 5, worst #4) | -0.50455155876 | -0.50455155735 | 1.41e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvtz | LUMO alpha | 0.142125003436 | 0.142125003215 | 2.22e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvtz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_cc-pvtz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_cc-pvtz | dipole component (au) (max over 3, worst #2) | -0.799378304756 | -0.799378300992 | 3.76e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvtz | Mulliken charge (max over 3, worst #0) | -0.482068127019 | -0.482068123077 | 3.94e-09 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvtz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -76.0570982357 | -76.0570982357 | 2.16e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_h2o_cc-pvtz | energy at convergence=normal | -76.0570982357 | -76.0570982357 | 1.92e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_cc-pvtz | dipole at convergence=normal (max over 3, worst #2) | -0.799377151905 | -0.799378300992 | 1.15e-06 | 1e-04 | pyscf | yes |  |
| r_h2o_cc-pvtz | energy | -76.0570982357 | -76.0570982352 | 4.33e-10 | 1e-06 | ORCA | yes |  |
| r_h2o_cc-pvtz | HOMO alpha | -0.50455155876 | -0.504551 | 5.59e-07 | 1e-05 | ORCA | yes |  |
| r_h2o_cc-pvtz | LUMO alpha | 0.142125003436 | 0.142125 | 3.44e-09 | 1e-05 | ORCA | yes |  |
| r_h2o_cc-pvtz | dipole component (au) (max over 3, worst #2) | -0.799378304756 | -0.79937855 | 2.45e-07 | 1e-04 | ORCA | yes |  |
| r_h2o_cc-pvtz | Mulliken charge (max over 3, worst #0) | -0.482068127019 | -0.482067 | 1.13e-06 | 1e-05 | ORCA | yes |  |
| r_h2o_aug-cc-pvdz | energy | -76.0413646377 | -76.0413646377 | 4.83e-13 | 1e-08 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | E one-electron | -122.964961045 | -122.964961023 | 2.16e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | E two-electron (coulomb+exchange) | 37.7344031778 | 37.7344031559 | 2.19e-08 | 1e-07 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | nbf | 41 | 41 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | nmo | 41 | 41 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | smallest overlap eigenvalue | 0.00265239783221 | 0.00265239783186 | 1.31e-10 | 1e-08 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | occupied orbital energies alpha (max over 5, worst #3) | -0.586292343709 | -0.586292318239 | 2.55e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | LUMO alpha | 0.0353935188954 | 0.0353935194511 | 5.56e-10 | 1e-06 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_h2o_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.789047798751 | -0.78904778535 | 1.34e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | Mulliken charge (max over 3, worst #0) | -0.298365525483 | -0.298365509556 | 1.59e-08 | 1e-06 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | energy at convergence=normal | -76.0413646377 | -76.0413646377 | 5.91e-12 | 1e-06 | pyscf | yes |  |
| r_h2o_aug-cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | -0.789050137155 | -0.78904778535 | 2.35e-06 | 1e-04 | pyscf | yes |  |
| r_nh3_def2-svp | energy | -56.1486090269 | -56.1486090269 | 1.24e-12 | 1e-08 | pyscf | yes |  |
| r_nh3_def2-svp | E nuclear | 11.9154945039 | 11.9154945043 | 3.83e-10 | 1e-09 | pyscf | yes |  |
| r_nh3_def2-svp | E one-electron | -99.4992318403 | -99.4992318387 | 1.56e-09 | 1e-07 | pyscf | yes |  |
| r_nh3_def2-svp | E two-electron (coulomb+exchange) | 31.4351283095 | 31.4351283076 | 1.94e-09 | 1e-07 | pyscf | yes |  |
| r_nh3_def2-svp | nbf | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh3_def2-svp | nmo | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh3_def2-svp | smallest overlap eigenvalue | 0.0288511016484 | 0.0288511016468 | 5.74e-11 | 1e-08 | pyscf | yes |  |
| r_nh3_def2-svp | occupied orbital energies alpha (max over 5, worst #0) | -15.536928685 | -15.5369286827 | 2.27e-09 | 1e-06 | pyscf | yes |  |
| r_nh3_def2-svp | LUMO alpha | 0.176593585641 | 0.176593585151 | 4.90e-10 | 1e-06 | pyscf | yes |  |
| r_nh3_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_nh3_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_nh3_def2-svp | dipole component (au) (max over 3, worst #2) | -0.716489314417 | -0.716489319859 | 5.44e-09 | 1e-06 | pyscf | yes |  |
| r_nh3_def2-svp | Mulliken charge (max over 4, worst #0) | -0.308181692941 | -0.308181699858 | 6.92e-09 | 1e-06 | pyscf | yes |  |
| r_nh3_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -56.1486090269 | -56.1486090269 | 5.68e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_nh3_def2-svp | energy at convergence=normal | -56.1486090269 | -56.1486090269 | 1.78e-12 | 1e-06 | pyscf | yes |  |
| r_nh3_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -0.716488562101 | -0.716489319859 | 7.58e-07 | 1e-04 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | energy | -56.2051715375 | -56.2051715375 | 1.98e-12 | 1e-08 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | E nuclear | 11.9154945039 | 11.9154945043 | 3.83e-10 | 1e-09 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | E one-electron | -99.4821326611 | -99.4821326771 | 1.59e-08 | 1e-07 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | E two-electron (coulomb+exchange) | 31.3614666197 | 31.3614666353 | 1.55e-08 | 1e-07 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | nbf | 50 | 50 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | nmo | 50 | 50 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | smallest overlap eigenvalue | 0.00214678128841 | 0.00214678128811 | 1.37e-10 | 1e-08 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -15.5533217587 | -15.5533217644 | 5.71e-09 | 1e-06 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | LUMO alpha | 0.0357285388284 | 0.0357285387651 | 6.33e-11 | 1e-06 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_nh3_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.649527492141 | -0.649527485047 | 7.09e-09 | 1e-06 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | Mulliken charge (max over 4, worst #0) | -0.109477958297 | -0.109477972742 | 1.44e-08 | 1e-06 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | energy at convergence=normal | -56.2051715375 | -56.2051715375 | 1.25e-12 | 1e-06 | pyscf | yes |  |
| r_nh3_aug-cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | -0.649528213152 | -0.649527485047 | 7.28e-07 | 1e-04 | pyscf | yes |  |
| r_ch4_cc-pvdz | energy | -40.1971894632 | -40.1971894632 | 3.49e-12 | 1e-08 | pyscf | yes |  |
| r_ch4_cc-pvdz | E nuclear | 13.4718786381 | 13.4718786386 | 4.33e-10 | 1e-09 | pyscf | yes |  |
| r_ch4_cc-pvdz | E one-electron | -79.7611769095 | -79.7611769147 | 5.18e-09 | 1e-07 | pyscf | yes |  |
| r_ch4_cc-pvdz | E two-electron (coulomb+exchange) | 26.0921088082 | 26.092108813 | 4.75e-09 | 1e-07 | pyscf | yes |  |
| r_ch4_cc-pvdz | nbf | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ch4_cc-pvdz | nmo | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ch4_cc-pvdz | smallest overlap eigenvalue | 0.0121385354837 | 0.0229706478495 | 4.72e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_ch4_cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -11.215147527 | -11.215147535 | 7.98e-09 | 1e-06 | pyscf | yes |  |
| r_ch4_cc-pvdz | LUMO alpha | 0.193251602205 | 0.19325160047 | 1.74e-09 | 1e-06 | pyscf | yes |  |
| r_ch4_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_ch4_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_ch4_cc-pvdz | dipole component (au) (max over 3, worst #2) | 0.0034988647111 | 0.00349887358698 | 8.88e-09 | 1e-06 | pyscf | yes |  |
| r_ch4_cc-pvdz | Mulliken charge (max over 5, worst #0) | -0.137862892221 | -0.137862872624 | 1.96e-08 | 1e-06 | pyscf | yes |  |
| r_ch4_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -40.1971894632 | -40.1971894632 | 1.99e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_ch4_cc-pvdz | energy at convergence=normal | -40.1971894632 | -40.1971894632 | 2.91e-13 | 1e-06 | pyscf | yes |  |
| r_ch4_cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | 0.00349760629046 | 0.00349887358698 | 1.27e-06 | 1e-04 | pyscf | yes |  |
| r_ch4_sto-3g | energy | -39.7247952584 | -39.7247952609 | 2.50e-09 | 1e-08 | pyscf | yes |  |
| r_ch4_sto-3g | E nuclear | 13.4718786381 | 13.4718786386 | 4.33e-10 | 1e-09 | pyscf | yes |  |
| r_ch4_sto-3g | E one-electron | -79.4006662833 | -79.4006662073 | 7.60e-08 | 1e-07 | pyscf | yes |  |
| r_ch4_sto-3g | E two-electron (coulomb+exchange) | 26.2039923868 | 26.2039923078 | 7.90e-08 | 1e-07 | pyscf | yes |  |
| r_ch4_sto-3g | nbf | 9 | 9 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ch4_sto-3g | nmo | 9 | 9 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ch4_sto-3g | smallest overlap eigenvalue | 0.218670224983 | 0.218670213692 | 5.16e-08 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_ch4_sto-3g | occupied orbital energies alpha (max over 5, worst #1) | -0.910095489594 | -0.910095513908 | 2.43e-08 | 1e-06 | pyscf | yes |  |
| r_ch4_sto-3g | LUMO alpha | 0.678377096049 | 0.678377109032 | 1.30e-08 | 1e-06 | pyscf | yes |  |
| r_ch4_sto-3g | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_ch4_sto-3g | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_ch4_sto-3g | dipole component (au) (max over 3, worst #2) | -0.00440319273667 | -0.0044031880603 | 4.68e-09 | 1e-06 | pyscf | yes |  |
| r_ch4_sto-3g | Mulliken charge (max over 5, worst #0) | -0.258443918426 | -0.258443997023 | 7.86e-08 | 1e-06 | pyscf | yes |  |
| r_ch4_sto-3g | basis data: pyscf built-in vs DUSK .gbs (not counted) |  |  |  | 1e-08 | pyscf/pyscf | **NO** | RuntimeError('Array shape not consistent: DM (9, 9), eri (231,)') |
| r_ch4_sto-3g | energy at convergence=normal | -39.7247952584 | -39.7247952609 | 2.50e-09 | 1e-06 | pyscf | yes |  |
| r_ch4_sto-3g | dipole at convergence=normal (max over 3, worst #2) | -0.00440306423178 | -0.0044031880603 | 1.24e-07 | 1e-04 | pyscf | yes |  |
| r_n2_cc-pvtz | energy | -108.983411524 | -108.983411524 | 7.06e-12 | 1e-08 | pyscf | yes |  |
| r_n2_cc-pvtz | E nuclear | 23.6153764428 | 23.6153764436 | 7.59e-10 | 1e-09 | pyscf | yes |  |
| r_n2_cc-pvtz | E one-electron | -194.271597615 | -194.271597636 | 2.07e-08 | 1e-07 | pyscf | yes |  |
| r_n2_cc-pvtz | E two-electron (coulomb+exchange) | 61.6728096489 | 61.6728096688 | 1.99e-08 | 1e-07 | pyscf | yes |  |
| r_n2_cc-pvtz | nbf | 60 | 60 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_n2_cc-pvtz | nmo | 60 | 60 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_n2_cc-pvtz | smallest overlap eigenvalue | 0.00124307416214 | 0.00115394169347 | 7.72e-02 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_n2_cc-pvtz | occupied orbital energies alpha (max over 7, worst #0) | -15.6817498991 | -15.6817499135 | 1.45e-08 | 1e-06 | pyscf | yes |  |
| r_n2_cc-pvtz | LUMO alpha | 0.161779785334 | 0.161779777048 | 8.29e-09 | 1e-06 | pyscf | yes |  |
| r_n2_cc-pvtz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_n2_cc-pvtz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_n2_cc-pvtz | dipole component (au) (max over 3, worst #2) | -8.881784197e-16 | 1.24092657807e-13 | 1.25e-13 | 1e-06 | pyscf | yes |  |
| r_n2_cc-pvtz | Mulliken charge (max over 2, worst #0) | 1.57371685128e-12 | -1.03028696685e-13 | 1.68e-12 | 1e-06 | pyscf | yes |  |
| r_n2_cc-pvtz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -108.983411524 | -108.983411524 | 8.53e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_n2_cc-pvtz | energy at convergence=normal | -108.983411524 | -108.983411524 | 1.01e-11 | 1e-06 | pyscf | yes |  |
| r_n2_cc-pvtz | dipole at convergence=normal (max over 3, worst #2) | -5.50670620214e-14 | 1.24092657807e-13 | 1.79e-13 | 1e-04 | pyscf | yes |  |
| r_co_def2-tzvp | energy | -112.785511996 | -112.785511996 | 5.34e-12 | 1e-08 | pyscf | yes |  |
| r_co_def2-tzvp | E nuclear | 22.5141873102 | 22.5141873109 | 7.23e-10 | 1e-09 | pyscf | yes |  |
| r_co_def2-tzvp | E one-electron | -198.225811745 | -198.225811764 | 1.85e-08 | 1e-07 | pyscf | yes |  |
| r_co_def2-tzvp | E two-electron (coulomb+exchange) | 62.926112439 | 62.9261124567 | 1.77e-08 | 1e-07 | pyscf | yes |  |
| r_co_def2-tzvp | nbf | 62 | 62 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_co_def2-tzvp | nmo | 62 | 62 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_co_def2-tzvp | smallest overlap eigenvalue | 0.00119499808768 | 0.00119499808754 | 1.11e-10 | 1e-08 | pyscf | yes |  |
| r_co_def2-tzvp | occupied orbital energies alpha (max over 7, worst #0) | -20.6651090853 | -20.6651090944 | 9.09e-09 | 1e-06 | pyscf | yes |  |
| r_co_def2-tzvp | LUMO alpha | 0.128703922124 | 0.128703922236 | 1.12e-10 | 1e-06 | pyscf | yes |  |
| r_co_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_co_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_co_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.103080227696 | -0.103080246798 | 1.91e-08 | 1e-06 | pyscf | yes |  |
| r_co_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.157127000765 | -0.157126995675 | 5.09e-09 | 1e-06 | pyscf | yes |  |
| r_co_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -112.785511996 | -112.785511996 | 5.68e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_co_def2-tzvp | energy at convergence=normal | -112.785511996 | -112.785511996 | 6.81e-12 | 1e-06 | pyscf | yes |  |
| r_co_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -0.103084505276 | -0.103080246798 | 4.26e-06 | 1e-04 | pyscf | yes |  |
| r_co_def2-tzvp | energy | -112.785511996 | -112.785511995 | 8.64e-10 | 1e-06 | ORCA | yes |  |
| r_co_def2-tzvp | HOMO alpha | -0.554524993544 | -0.554525 | 6.46e-09 | 1e-05 | ORCA | yes |  |
| r_co_def2-tzvp | LUMO alpha | 0.128703922124 | 0.128704 | 7.79e-08 | 1e-05 | ORCA | yes |  |
| r_co_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.103080227696 | -0.10308068 | 4.52e-07 | 1e-04 | ORCA | yes |  |
| r_co_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.157127000765 | -0.157127 | 7.65e-10 | 1e-05 | ORCA | yes |  |
| r_hf_aug-cc-pvdz | energy | -100.033466082 | -100.033466082 | 1.45e-12 | 1e-08 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | E nuclear | 5.19366946361 | 5.19366946377 | 1.67e-10 | 1e-09 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | E one-electron | -150.471594917 | -150.471594912 | 4.60e-09 | 1e-07 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | E two-electron (coulomb+exchange) | 45.2444593712 | 45.2444593665 | 4.76e-09 | 1e-07 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | nbf | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | nmo | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | smallest overlap eigenvalue | 0.00212371848947 | 0.00212371848929 | 8.44e-11 | 1e-08 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | occupied orbital energies alpha (max over 5, worst #1) | -1.60756064256 | -1.60756063989 | 2.67e-09 | 1e-06 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | LUMO alpha | 0.0358057908392 | 0.0358057916448 | 8.06e-10 | 1e-06 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_hf_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.759762611704 | -0.759762595646 | 1.61e-08 | 1e-06 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | Mulliken charge (max over 2, worst #1) | 0.323887886483 | 0.323887868789 | 1.77e-08 | 1e-06 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | energy at convergence=normal | -100.033466082 | -100.033466082 | 2.80e-12 | 1e-06 | pyscf | yes |  |
| r_hf_aug-cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | -0.759764133033 | -0.759762595646 | 1.54e-06 | 1e-04 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | energy | -75.3956535662 | -75.3956535662 | 2.46e-12 | 1e-08 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | E nuclear | 4.36434813116 | 4.3643481313 | 1.40e-10 | 1e-09 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | E one-electron | -116.380421066 | -116.380421095 | 2.86e-08 | 1e-07 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | E two-electron (coulomb+exchange) | 36.6204193687 | 36.6204193971 | 2.84e-08 | 1e-07 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | nbf | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | nmo | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | smallest overlap eigenvalue | 0.00341611199534 | 0.00341611199512 | 6.15e-11 | 1e-08 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -20.1985380993 | -20.1985381104 | 1.11e-08 | 1e-06 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | LUMO alpha | 0.198157403989 | 0.198157404779 | 7.90e-10 | 1e-06 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_ohm_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | 0.398095593977 | 0.398095530374 | 6.36e-08 | 1e-06 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | Mulliken charge (max over 2, worst #0) | -0.988704729699 | -0.988704747912 | 1.82e-08 | 1e-06 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | energy at convergence=normal | -75.3956535662 | -75.3956535662 | 5.88e-12 | 1e-06 | pyscf | yes |  |
| r_ohm_aug-cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | 0.398100936533 | 0.398095530374 | 5.41e-06 | 1e-04 | pyscf | yes |  |
| r_nh4p_def2-svp | energy | -56.4980028982 | -56.4980028982 | 2.25e-12 | 1e-08 | pyscf | yes |  |
| r_nh4p_def2-svp | E nuclear | 16.2259076583 | 16.2259076588 | 5.21e-10 | 1e-09 | pyscf | yes |  |
| r_nh4p_def2-svp | E one-electron | -104.516065128 | -104.516065317 | 1.89e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| r_nh4p_def2-svp | E two-electron (coulomb+exchange) | 31.7921545715 | 31.7921547604 | 1.89e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| r_nh4p_def2-svp | nbf | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh4p_def2-svp | nmo | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh4p_def2-svp | smallest overlap eigenvalue | 0.0275320979406 | 0.0275320979391 | 5.54e-11 | 1e-08 | pyscf | yes |  |
| r_nh4p_def2-svp | occupied orbital energies alpha (max over 5, worst #0) | -15.9504885875 | -15.9504885964 | 8.88e-09 | 1e-06 | pyscf | yes |  |
| r_nh4p_def2-svp | LUMO alpha | -0.0935428779437 | -0.0935428841564 | 6.21e-09 | 1e-06 | pyscf | yes |  |
| r_nh4p_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_nh4p_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_nh4p_def2-svp | dipole component (au) (max over 3, worst #0) | 0.188972612463 | 0.188972612457 | 6.06e-12 | 1e-06 | pyscf | yes |  |
| r_nh4p_def2-svp | Mulliken charge (max over 5, worst #0) | -0.00643899787399 | -0.00643907055874 | 7.27e-08 | 1e-06 | pyscf | yes |  |
| r_nh4p_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -56.4980028982 | -56.4980028982 | 3.69e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_nh4p_def2-svp | energy at convergence=normal | -56.4980028982 | -56.4980028982 | 3.99e-12 | 1e-06 | pyscf | yes |  |
| r_nh4p_def2-svp | dipole at convergence=normal (max over 3, worst #0) | 0.188972612463 | 0.188972612457 | 6.07e-12 | 1e-04 | pyscf | yes |  |
| r_nh4p_cc-pvtz | energy | -56.562956501 | -56.562956501 | 2.19e-11 | 1e-08 | pyscf | yes |  |
| r_nh4p_cc-pvtz | E nuclear | 16.2259076583 | 16.2259076588 | 5.21e-10 | 1e-09 | pyscf | yes |  |
| r_nh4p_cc-pvtz | E one-electron | -104.656666951 | -104.656666961 | 1.00e-08 | 1e-07 | pyscf | yes |  |
| r_nh4p_cc-pvtz | E two-electron (coulomb+exchange) | 31.8678027916 | 31.8678028012 | 9.51e-09 | 1e-07 | pyscf | yes |  |
| r_nh4p_cc-pvtz | nbf | 86 | 86 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh4p_cc-pvtz | nmo | 86 | 86 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_nh4p_cc-pvtz | smallest overlap eigenvalue | 0.00136722011659 | 0.00145602002573 | 6.10e-02 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_nh4p_cc-pvtz | occupied orbital energies alpha (max over 5, worst #0) | -15.9412874003 | -15.9412874024 | 2.10e-09 | 1e-06 | pyscf | yes |  |
| r_nh4p_cc-pvtz | LUMO alpha | -0.11536617629 | -0.115366176207 | 8.30e-11 | 1e-06 | pyscf | yes |  |
| r_nh4p_cc-pvtz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_nh4p_cc-pvtz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_nh4p_cc-pvtz | dipole component (au) (max over 3, worst #0) | 0.188972612463 | 0.188972612456 | 6.09e-12 | 1e-06 | pyscf | yes |  |
| r_nh4p_cc-pvtz | Mulliken charge (max over 5, worst #0) | 0.0390987806885 | 0.0390987355802 | 4.51e-08 | 1e-06 | pyscf | yes |  |
| r_nh4p_cc-pvtz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -56.562956501 | -56.562956501 | 2.42e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_nh4p_cc-pvtz | energy at convergence=normal | -56.562956501 | -56.562956501 | 2.03e-12 | 1e-06 | pyscf | yes |  |
| r_nh4p_cc-pvtz | dipole at convergence=normal (max over 3, worst #0) | 0.188972612463 | 0.188972612456 | 6.09e-12 | 1e-04 | pyscf | yes |  |
| r_c2h4_6-31gs | energy | -78.0304052037 | -78.0304052037 | 1.30e-11 | 1e-08 | pyscf | yes |  |
| r_c2h4_6-31gs | E nuclear | 33.2650904801 | 33.2650904812 | 1.07e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_c2h4_6-31gs | E one-electron | -169.880917666 | -169.880917667 | 1.22e-09 | 1e-07 | pyscf | yes |  |
| r_c2h4_6-31gs | E two-electron (coulomb+exchange) | 58.585421982 | 58.5854219822 | 1.43e-10 | 1e-07 | pyscf | yes |  |
| r_c2h4_6-31gs | nbf | 36 | 36 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_c2h4_6-31gs | nmo | 36 | 36 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_c2h4_6-31gs | smallest overlap eigenvalue | 0.00830385533269 | 0.00830385533139 | 1.56e-10 | 1e-08 | pyscf | yes |  |
| r_c2h4_6-31gs | occupied orbital energies alpha (max over 8, worst #2) | -1.02563814959 | -1.02563814832 | 1.26e-09 | 1e-06 | pyscf | yes |  |
| r_c2h4_6-31gs | LUMO alpha | 0.178582788079 | 0.178582788345 | 2.66e-10 | 1e-06 | pyscf | yes |  |
| r_c2h4_6-31gs | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_c2h4_6-31gs | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_c2h4_6-31gs | dipole component (au) (max over 3, worst #2) | -7.9936057773e-15 | -8.51573585953e-14 | 7.72e-14 | 1e-06 | pyscf | yes |  |
| r_c2h4_6-31gs | Mulliken charge (max over 6, worst #0) | -0.360200038867 | -0.360200042066 | 3.20e-09 | 1e-06 | pyscf | yes |  |
| r_c2h4_6-31gs | energy at convergence=normal | -78.0304052037 | -78.0304052037 | 2.19e-12 | 1e-06 | pyscf | yes |  |
| r_c2h4_6-31gs | dipole at convergence=normal (max over 3, worst #2) | -7.9936057773e-15 | -8.51573585953e-14 | 7.72e-14 | 1e-04 | pyscf | yes |  |
| r_c2h4_6-31gs | energy | -78.0304052037 | -78.030405203 | 7.64e-10 | 1e-06 | ORCA | yes |  |
| r_c2h4_6-31gs | HOMO alpha | -0.369351826513 | -0.369352 | 1.73e-07 | 1e-05 | ORCA | yes |  |
| r_c2h4_6-31gs | LUMO alpha | 0.178582788079 | 0.178583 | 2.12e-07 | 1e-05 | ORCA | yes |  |
| r_c2h4_6-31gs | dipole component (au) (max over 3, worst #1) | -2.04281036531e-14 | -0 | 2.04e-14 | 1e-04 | ORCA | yes |  |
| r_c2h4_6-31gs | Mulliken charge (max over 6, worst #1) | -0.360200038867 | -0.3602 | 3.89e-08 | 1e-05 | ORCA | yes |  |
| r_benzene_def2-svp | energy | -230.535626059 | -230.535626059 | 5.22e-11 | 1e-08 | pyscf | yes |  |
| r_benzene_def2-svp | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_benzene_def2-svp | E one-electron | -712.479922828 | -712.479922833 | 5.66e-09 | 1e-07 | pyscf | yes |  |
| r_benzene_def2-svp | E two-electron (coulomb+exchange) | 278.719936682 | 278.719936681 | 8.19e-10 | 1e-07 | pyscf | yes |  |
| r_benzene_def2-svp | nbf | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_benzene_def2-svp | nmo | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_benzene_def2-svp | smallest overlap eigenvalue | 0.000320605501701 | 0.000320605501606 | 2.97e-10 | 1e-08 | pyscf | yes |  |
| r_benzene_def2-svp | occupied orbital energies alpha (max over 21, worst #6) | -1.13826594113 | -1.13826593798 | 3.14e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_def2-svp | LUMO alpha | 0.132930953787 | 0.132930955447 | 1.66e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_benzene_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_benzene_def2-svp | dipole component (au) (max over 3, worst #0) | 8.52651282912e-14 | -1.48506207331e-13 | 2.34e-13 | 1e-06 | pyscf | yes |  |
| r_benzene_def2-svp | Mulliken charge (max over 12, worst #6) | 0.0402763890665 | 0.0402763917423 | 2.68e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -230.535626059 | -230.535626059 | 4.66e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_benzene_def2-svp | energy at convergence=normal | -230.535626059 | -230.535626059 | 2.56e-11 | 1e-06 | pyscf | yes |  |
| r_benzene_def2-svp | dipole at convergence=normal (max over 3, worst #0) | 2.09610107049e-13 | -1.48506207331e-13 | 3.58e-13 | 1e-04 | pyscf | yes |  |
| r_benzene_def2-svp | energy | -230.535626059 | -230.535626058 | 1.13e-09 | 1e-06 | ORCA | yes |  |
| r_benzene_def2-svp | HOMO alpha | -0.337061160787 | -0.337061 | 1.61e-07 | 1e-05 | ORCA | yes |  |
| r_benzene_def2-svp | LUMO alpha | 0.132930953787 | 0.132931 | 4.62e-08 | 1e-05 | ORCA | yes |  |
| r_benzene_def2-svp | dipole component (au) (max over 3, worst #0) | 8.52651282912e-14 | -0 | 8.53e-14 | 1e-04 | ORCA | yes |  |
| r_benzene_def2-svp | Mulliken charge (max over 12, worst #6) | 0.0402763890665 | 0.040277 | 6.11e-07 | 1e-05 | ORCA | yes |  |
| r_benzene_cc-pvdz | energy | -230.721903099 | -230.721903099 | 2.17e-10 | 1e-08 | pyscf | yes |  |
| r_benzene_cc-pvdz | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_benzene_cc-pvdz | E one-electron | -712.852098127 | -712.852098141 | 1.48e-08 | 1e-07 | pyscf | yes |  |
| r_benzene_cc-pvdz | E two-electron (coulomb+exchange) | 278.905834941 | 278.905834949 | 8.48e-09 | 1e-07 | pyscf | yes |  |
| r_benzene_cc-pvdz | nbf | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_benzene_cc-pvdz | nmo | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_benzene_cc-pvdz | smallest overlap eigenvalue | 0.000329648610028 | 0.000367391324982 | 1.03e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_benzene_cc-pvdz | occupied orbital energies alpha (max over 21, worst #6) | -1.14677163589 | -1.14677163291 | 2.99e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_cc-pvdz | LUMO alpha | 0.136694926837 | 0.136694929198 | 2.36e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_benzene_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_benzene_cc-pvdz | dipole component (au) (max over 3, worst #0) | 1.70530256582e-13 | 3.82929798981e-13 | 2.12e-13 | 1e-06 | pyscf | yes |  |
| r_benzene_cc-pvdz | Mulliken charge (max over 12, worst #5) | -0.0246504594501 | -0.0246504648034 | 5.35e-09 | 1e-06 | pyscf | yes |  |
| r_benzene_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -230.721903099 | -230.721903099 | 1.59e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_benzene_cc-pvdz | energy at convergence=normal | -230.721903099 | -230.721903099 | 2.42e-12 | 1e-06 | pyscf | yes |  |
| r_benzene_cc-pvdz | dipole at convergence=normal (max over 3, worst #0) | -1.70530256582e-13 | 3.82929798981e-13 | 5.53e-13 | 1e-04 | pyscf | yes |  |
| r_alanine_cc-pvdz | energy | -321.83644302 | -321.83644302 | 4.55e-13 | 1e-08 | pyscf | yes |  |
| r_alanine_cc-pvdz | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_alanine_cc-pvdz | E one-electron | -935.40145541 | -935.401455373 | 3.72e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_cc-pvdz | E two-electron (coulomb+exchange) | 363.877005633 | 363.877005588 | 4.52e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_cc-pvdz | nbf | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_cc-pvdz | nmo | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_cc-pvdz | smallest overlap eigenvalue | 0.00231102052409 | 0.00319609118976 | 2.77e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_alanine_cc-pvdz | occupied orbital energies alpha (max over 24, worst #1) | -20.4345908181 | -20.4345907671 | 5.10e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_cc-pvdz | LUMO alpha | 0.0953652477649 | 0.0953652497541 | 1.99e-09 | 1e-06 | pyscf | yes |  |
| r_alanine_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_alanine_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_alanine_cc-pvdz | dipole component (au) (max over 3, worst #1) | 0.124974526581 | 0.124974451506 | 7.51e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_cc-pvdz | Mulliken charge (max over 13, worst #2) | 0.374132710544 | 0.374132759089 | 4.85e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -321.83644302 | -321.83644302 | 1.48e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_alanine_cc-pvdz | energy at convergence=normal | -321.836443019 | -321.83644302 | 4.72e-11 | 1e-06 | pyscf | yes |  |
| r_alanine_cc-pvdz | dipole at convergence=normal (max over 3, worst #1) | 0.124976361453 | 0.124974451506 | 1.91e-06 | 1e-04 | pyscf | yes |  |
| r_alanine_cc-pvdz | energy | -321.83644302 | -321.836443018 | 1.75e-09 | 1e-06 | ORCA | yes |  |
| r_alanine_cc-pvdz | HOMO alpha | -0.334171993585 | -0.334172 | 6.42e-09 | 1e-05 | ORCA | yes |  |
| r_alanine_cc-pvdz | LUMO alpha | 0.0953652477649 | 0.095365 | 2.48e-07 | 1e-05 | ORCA | yes |  |
| r_alanine_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.156407744586 | -0.156403719 | 4.03e-06 | 1e-04 | ORCA | yes |  |
| r_alanine_cc-pvdz | Mulliken charge (max over 13, worst #2) | 0.374132710544 | 0.374135 | 2.29e-06 | 1e-05 | ORCA | yes |  |
| r_alanine_6-31gs | energy | -321.803743526 | -321.803743526 | 4.96e-11 | 1e-08 | pyscf | yes |  |
| r_alanine_6-31gs | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_alanine_6-31gs | E one-electron | -935.325999239 | -935.325999306 | 6.73e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_6-31gs | E two-electron (coulomb+exchange) | 363.834248955 | 363.834249014 | 5.92e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_6-31gs | nbf | 98 | 98 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_6-31gs | nmo | 98 | 98 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_6-31gs | smallest overlap eigenvalue | 0.00404073757021 | 0.00404073756936 | 2.09e-10 | 1e-08 | pyscf | yes |  |
| r_alanine_6-31gs | occupied orbital energies alpha (max over 24, worst #0) | -20.4565490296 | -20.4565489203 | 1.09e-07 | 1e-06 | pyscf | yes |  |
| r_alanine_6-31gs | LUMO alpha | 0.125373632435 | 0.125373635435 | 3.00e-09 | 1e-06 | pyscf | yes |  |
| r_alanine_6-31gs | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_alanine_6-31gs | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_alanine_6-31gs | dipole component (au) (max over 3, worst #0) | 4.83549291279 | 4.83549296904 | 5.63e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_6-31gs | Mulliken charge (max over 13, worst #2) | 0.806347315948 | 0.80634737349 | 5.75e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_6-31gs | energy at convergence=normal | -321.803743526 | -321.803743526 | 2.32e-11 | 1e-06 | pyscf | yes |  |
| r_alanine_6-31gs | dipole at convergence=normal (max over 3, worst #1) | 0.112257578785 | 0.112254923305 | 2.66e-06 | 1e-04 | pyscf | yes |  |
| r_alanine_def2-tzvp | energy | -321.947602902 | -321.947602902 | 5.68e-11 | 1e-08 | pyscf | yes |  |
| r_alanine_def2-tzvp | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| r_alanine_def2-tzvp | E one-electron | -935.324308148 | -935.324308127 | 2.12e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_def2-tzvp | E two-electron (coulomb+exchange) | 363.688698488 | 363.688698459 | 2.92e-08 | 1e-07 | pyscf | yes |  |
| r_alanine_def2-tzvp | nbf | 228 | 228 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_def2-tzvp | nmo | 228 | 228 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_alanine_def2-tzvp | smallest overlap eigenvalue | 0.000275885658505 | 0.000275885658421 | 3.05e-10 | 1e-08 | pyscf | yes |  |
| r_alanine_def2-tzvp | occupied orbital energies alpha (max over 24, worst #1) | -20.4448171574 | -20.4448170815 | 7.59e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_def2-tzvp | LUMO alpha | 0.0583909569913 | 0.0583909585579 | 1.57e-09 | 1e-06 | pyscf | yes |  |
| r_alanine_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_alanine_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_alanine_def2-tzvp | dipole component (au) (max over 3, worst #1) | 0.0947886384109 | 0.0947885183147 | 1.20e-07 | 1e-06 | pyscf | yes |  |
| r_alanine_def2-tzvp | Mulliken charge (max over 13, worst #6) | -0.365658384641 | -0.365658450286 | 6.56e-08 | 1e-06 | pyscf | yes |  |
| r_alanine_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -321.947602902 | -321.947602902 | 1.14e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_alanine_def2-tzvp | energy at convergence=normal | -321.947602902 | -321.947602902 | 1.90e-10 | 1e-06 | pyscf | yes |  |
| r_alanine_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -0.15624154386 | -0.156250178871 | 8.64e-06 | 1e-04 | pyscf | yes |  |
| e_hi_def2-svp | energy | -297.231531663 | -297.231531663 | 2.27e-13 | 1e-07 | pyscf | yes |  |
| e_hi_def2-svp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| e_hi_def2-svp | E one-electron | -534.511707787 | -534.511707775 | 1.14e-08 | 1e-07 | pyscf | yes |  |
| e_hi_def2-svp | E two-electron (coulomb+exchange) | 229.058031765 | 229.058031753 | 1.17e-08 | 1e-07 | pyscf | yes |  |
| e_hi_def2-svp | nbf | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_hi_def2-svp | nmo | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_hi_def2-svp | smallest overlap eigenvalue | 0.042917981831 | 0.0429179818286 | 5.48e-11 | 1e-08 | pyscf | yes |  |
| e_hi_def2-svp | occupied orbital energies alpha (max over 13, worst #10) | -0.531145864634 | -0.531145866546 | 1.91e-09 | 1e-06 | pyscf | yes |  |
| e_hi_def2-svp | LUMO alpha | 0.0992031979007 | 0.0992031962988 | 1.60e-09 | 1e-06 | pyscf | yes |  |
| e_hi_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_hi_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_hi_def2-svp | dipole component (au) (max over 3, worst #2) | -0.263082913734 | -0.263082872844 | 4.09e-08 | 1e-06 | pyscf | yes |  |
| e_hi_def2-svp | Mulliken charge (max over 2, worst #1) | -0.0664563400094 | -0.0664563309709 | 9.04e-09 | 1e-06 | pyscf | yes |  |
| e_hi_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -297.231531663 | -297.231531663 | 2.27e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_hi_def2-svp | energy at convergence=normal | -297.231531663 | -297.231531663 | 7.96e-13 | 1e-06 | pyscf | yes |  |
| e_hi_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -0.263085918058 | -0.263082872844 | 3.05e-06 | 1e-04 | pyscf | yes |  |
| e_hi_def2-svp | energy | -297.231531663 | -297.231531663 | 9.66e-11 | 1e-06 | ORCA | yes |  |
| e_hi_def2-svp | HOMO alpha | -0.38422217984 | -0.384222 | 1.80e-07 | 1e-05 | ORCA | yes |  |
| e_hi_def2-svp | LUMO alpha | 0.0992031979007 | 0.099203 | 1.98e-07 | 1e-05 | ORCA | yes |  |
| e_hi_def2-svp | dipole component (au) (max over 3, worst #2) | -0.263082913734 | -0.263083203 | 2.89e-07 | 1e-04 | ORCA | yes |  |
| e_hi_def2-svp | Mulliken charge (max over 2, worst #1) | -0.0664563400094 | -0.066457 | 6.60e-07 | 1e-05 | ORCA | yes |  |
| e_hi_def2-tzvp | energy | -297.242009246 | -297.242009246 | 1.36e-12 | 1e-07 | pyscf | yes |  |
| e_hi_def2-tzvp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| e_hi_def2-tzvp | E one-electron | -534.509645845 | -534.50964583 | 1.53e-08 | 1e-07 | pyscf | yes |  |
| e_hi_def2-tzvp | E two-electron (coulomb+exchange) | 229.045492241 | 229.045492225 | 1.55e-08 | 1e-07 | pyscf | yes |  |
| e_hi_def2-tzvp | nbf | 56 | 56 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_hi_def2-tzvp | nmo | 56 | 56 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_hi_def2-tzvp | smallest overlap eigenvalue | 0.00543213527835 | 0.00543213527831 | 7.50e-12 | 1e-08 | pyscf | yes |  |
| e_hi_def2-tzvp | occupied orbital energies alpha (max over 13, worst #0) | -7.7479464685 | -7.74794646532 | 3.18e-09 | 1e-06 | pyscf | yes |  |
| e_hi_def2-tzvp | LUMO alpha | 0.0876233039915 | 0.087623306043 | 2.05e-09 | 1e-06 | pyscf | yes |  |
| e_hi_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_hi_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_hi_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.221140495071 | -0.221140447569 | 4.75e-08 | 1e-06 | pyscf | yes |  |
| e_hi_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.133477782917 | -0.133477768187 | 1.47e-08 | 1e-06 | pyscf | yes |  |
| e_hi_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -297.242009246 | -297.242009246 | 5.68e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_hi_def2-tzvp | energy at convergence=normal | -297.242009246 | -297.242009246 | 5.68e-13 | 1e-06 | pyscf | yes |  |
| e_hi_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -0.221142673614 | -0.221140447569 | 2.23e-06 | 1e-04 | pyscf | yes |  |
| e_hi_def2-tzvp | energy | -297.242009246 | -297.242009246 | 1.51e-10 | 1e-06 | ORCA | yes |  |
| e_hi_def2-tzvp | HOMO alpha | -0.386635608343 | -0.386636 | 3.92e-07 | 1e-05 | ORCA | yes |  |
| e_hi_def2-tzvp | LUMO alpha | 0.0876233039915 | 0.087623 | 3.04e-07 | 1e-05 | ORCA | yes |  |
| e_hi_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.221140495071 | -0.221141211 | 7.16e-07 | 1e-04 | ORCA | yes |  |
| e_hi_def2-tzvp | Mulliken charge (max over 2, worst #0) | 0.133477782917 | 0.133478 | 2.17e-07 | 1e-05 | ORCA | yes |  |
| e_agh_def2-svp | energy | -146.62434258 | -146.62434258 | 1.02e-12 | 1e-07 | pyscf | yes |  |
| e_agh_def2-svp | E nuclear | 6.21407107983 | 6.21407108002 | 2.00e-10 | 1e-09 | pyscf | yes |  |
| e_agh_def2-svp | E one-electron | -274.251257708 | -274.251257663 | 4.49e-08 | 1e-07 | pyscf | yes |  |
| e_agh_def2-svp | E two-electron (coulomb+exchange) | 121.412844049 | 121.412844003 | 4.51e-08 | 1e-07 | pyscf | yes |  |
| e_agh_def2-svp | nbf | 36 | 36 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_agh_def2-svp | nmo | 36 | 36 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_agh_def2-svp | smallest overlap eigenvalue | 0.0289968565415 | 0.0289968565413 | 5.29e-12 | 1e-08 | pyscf | yes |  |
| e_agh_def2-svp | occupied orbital energies alpha (max over 10, worst #5) | -0.52616210871 | -0.526162121502 | 1.28e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-svp | LUMO alpha | 0.0100169018222 | 0.0100168978268 | 4.00e-09 | 1e-06 | pyscf | yes |  |
| e_agh_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_agh_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_agh_def2-svp | dipole component (au) (max over 3, worst #2) | -1.68183938412 | -1.68183941292 | 2.88e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-svp | Mulliken charge (max over 2, worst #0) | 0.233176001125 | 0.233175987858 | 1.33e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -146.62434258 | -146.62434258 | 1.42e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_agh_def2-svp | energy at convergence=normal | -146.62434258 | -146.62434258 | 1.96e-12 | 1e-06 | pyscf | yes |  |
| e_agh_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -1.68184018681 | -1.68183941292 | 7.74e-07 | 1e-04 | pyscf | yes |  |
| e_agh_def2-svp | energy | -146.62434258 | -146.624342584 | 4.80e-09 | 1e-06 | ORCA | yes |  |
| e_agh_def2-svp | HOMO alpha | -0.325173161982 | -0.325173 | 1.62e-07 | 1e-05 | ORCA | yes |  |
| e_agh_def2-svp | LUMO alpha | 0.0100169018222 | 0.010017 | 9.82e-08 | 1e-05 | ORCA | yes |  |
| e_agh_def2-svp | dipole component (au) (max over 3, worst #2) | -1.68183938412 | -1.681838463 | 9.21e-07 | 1e-04 | ORCA | yes |  |
| e_agh_def2-svp | Mulliken charge (max over 2, worst #1) | -0.233176001125 | -0.233177 | 9.99e-07 | 1e-05 | ORCA | yes |  |
| e_agh_def2-tzvp | energy | -146.658263117 | -146.658263117 | 8.53e-14 | 1e-07 | pyscf | yes |  |
| e_agh_def2-tzvp | E nuclear | 6.21407107983 | 6.21407108002 | 2.00e-10 | 1e-09 | pyscf | yes |  |
| e_agh_def2-tzvp | E one-electron | -274.305876523 | -274.305876361 | 1.62e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| e_agh_def2-tzvp | E two-electron (coulomb+exchange) | 121.433542326 | 121.433542163 | 1.63e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| e_agh_def2-tzvp | nbf | 46 | 46 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_agh_def2-tzvp | nmo | 46 | 46 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_agh_def2-tzvp | smallest overlap eigenvalue | 0.0213793943259 | 0.0213793943257 | 6.02e-12 | 1e-08 | pyscf | yes |  |
| e_agh_def2-tzvp | occupied orbital energies alpha (max over 10, worst #5) | -0.525457081288 | -0.525457099493 | 1.82e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-tzvp | LUMO alpha | 0.0103727089752 | 0.0103727021464 | 6.83e-09 | 1e-06 | pyscf | yes |  |
| e_agh_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_agh_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_agh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.66680983195 | -1.66680988968 | 5.77e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.208057137269 | -0.208057172626 | 3.54e-08 | 1e-06 | pyscf | yes |  |
| e_agh_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -146.658263117 | -146.658263117 | 2.84e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_agh_def2-tzvp | energy at convergence=normal | -146.658263117 | -146.658263117 | 1.36e-12 | 1e-06 | pyscf | yes |  |
| e_agh_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -1.6668131029 | -1.66680988968 | 3.21e-06 | 1e-04 | pyscf | yes |  |
| e_agh_def2-tzvp | energy | -146.658263117 | -146.658263122 | 4.79e-09 | 1e-06 | ORCA | yes |  |
| e_agh_def2-tzvp | HOMO alpha | -0.32584177524 | -0.325842 | 2.25e-07 | 1e-05 | ORCA | yes |  |
| e_agh_def2-tzvp | LUMO alpha | 0.0103727089752 | 0.010373 | 2.91e-07 | 1e-05 | ORCA | yes |  |
| e_agh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.66680983195 | -1.666807995 | 1.84e-06 | 1e-04 | ORCA | yes |  |
| e_agh_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.208057137269 | -0.208058 | 8.63e-07 | 1e-05 | ORCA | yes |  |
| e_i2_def2-svp | energy | -593.316181879 | -593.316181879 | 3.15e-11 | 1e-07 | pyscf | yes |  |
| e_i2_def2-svp | E nuclear | 124.056923036 | 124.05692304 | 3.99e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| e_i2_def2-svp | E one-electron | -1282.26121715 | -1282.26121719 | 3.71e-08 | 1e-07 | pyscf | yes |  |
| e_i2_def2-svp | E two-electron (coulomb+exchange) | 564.888112238 | 564.888112271 | 3.31e-08 | 1e-07 | pyscf | yes |  |
| e_i2_def2-svp | nbf | 52 | 52 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_i2_def2-svp | nmo | 52 | 52 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_i2_def2-svp | smallest overlap eigenvalue | 0.0279518527942 | 0.0279518527912 | 1.08e-10 | 1e-08 | pyscf | yes |  |
| e_i2_def2-svp | occupied orbital energies alpha (max over 25, worst #9) | -2.3211541176 | -2.32115412102 | 3.42e-09 | 1e-06 | pyscf | yes |  |
| e_i2_def2-svp | LUMO alpha | -0.0183457691415 | -0.0183457709444 | 1.80e-09 | 1e-06 | pyscf | yes |  |
| e_i2_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_i2_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_i2_def2-svp | dipole component (au) (max over 3, worst #2) | 2.27373675443e-13 | -1.27897692437e-13 | 3.55e-13 | 1e-06 | pyscf | yes |  |
| e_i2_def2-svp | Mulliken charge (max over 2, worst #1) | 4.45476988631e-14 | -6.39488462184e-14 | 1.08e-13 | 1e-06 | pyscf | yes |  |
| e_i2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -593.316181879 | -593.316181879 | 7.96e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_i2_def2-svp | energy at convergence=normal | -593.316181879 | -593.316181879 | 1.47e-11 | 1e-06 | pyscf | yes |  |
| e_i2_def2-svp | dipole at convergence=normal (max over 3, worst #2) | 1.13686837722e-13 | -1.27897692437e-13 | 2.42e-13 | 1e-04 | pyscf | yes |  |
| e_i2_def2-svp | energy | -593.316181879 | -593.316181879 | 6.19e-10 | 1e-06 | ORCA | yes |  |
| e_i2_def2-svp | HOMO alpha | -0.360972623965 | -0.360973 | 3.76e-07 | 1e-05 | ORCA | yes |  |
| e_i2_def2-svp | LUMO alpha | -0.0183457691415 | -0.018346 | 2.31e-07 | 1e-05 | ORCA | yes |  |
| e_i2_def2-svp | dipole component (au) (max over 3, worst #2) | 2.27373675443e-13 | -0 | 2.27e-13 | 1e-04 | ORCA | yes |  |
| e_i2_def2-svp | Mulliken charge (max over 2, worst #1) | 4.45476988631e-14 | -0 | 4.45e-14 | 1e-05 | ORCA | yes |  |
| e_i2_def2-tzvp | energy | -593.339302989 | -593.339302989 | 3.29e-11 | 1e-07 | pyscf | yes |  |
| e_i2_def2-tzvp | E nuclear | 124.056923036 | 124.05692304 | 3.99e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| e_i2_def2-tzvp | E one-electron | -1282.41705812 | -1282.41705815 | 2.50e-08 | 1e-07 | pyscf | yes |  |
| e_i2_def2-tzvp | E two-electron (coulomb+exchange) | 565.020832096 | 565.020832117 | 2.10e-08 | 1e-07 | pyscf | yes |  |
| e_i2_def2-tzvp | nbf | 100 | 100 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_i2_def2-tzvp | nmo | 100 | 100 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_i2_def2-tzvp | smallest overlap eigenvalue | 0.00445960919761 | 0.00445960919736 | 5.62e-11 | 1e-08 | pyscf | yes |  |
| e_i2_def2-tzvp | occupied orbital energies alpha (max over 25, worst #20) | -0.469000598576 | -0.469000596331 | 2.24e-09 | 1e-06 | pyscf | yes |  |
| e_i2_def2-tzvp | LUMO alpha | -0.0165008443846 | -0.016500844653 | 2.68e-10 | 1e-06 | pyscf | yes |  |
| e_i2_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_i2_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_i2_def2-tzvp | dipole component (au) (max over 3, worst #2) | 2.13162820728e-13 | 9.94759830064e-14 | 1.14e-13 | 1e-06 | pyscf | yes |  |
| e_i2_def2-tzvp | Mulliken charge (max over 2, worst #1) | -6.04786191491e-14 | -7.81597009336e-14 | 1.77e-14 | 1e-06 | pyscf | yes |  |
| e_i2_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -593.339302989 | -593.339302989 | 3.41e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_i2_def2-tzvp | energy at convergence=normal | -593.339302989 | -593.339302989 | 7.84e-12 | 1e-06 | pyscf | yes |  |
| e_i2_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | 1.84741111298e-13 | 9.94759830064e-14 | 8.53e-14 | 1e-04 | pyscf | yes |  |
| e_i2_def2-tzvp | energy | -593.339302989 | -593.339302988 | 1.27e-09 | 1e-06 | ORCA | yes |  |
| e_i2_def2-tzvp | HOMO alpha | -0.360262327159 | -0.360262 | 3.27e-07 | 1e-05 | ORCA | yes |  |
| e_i2_def2-tzvp | LUMO alpha | -0.0165008443846 | -0.016501 | 1.56e-07 | 1e-05 | ORCA | yes |  |
| e_i2_def2-tzvp | dipole component (au) (max over 3, worst #2) | 2.13162820728e-13 | 0 | 2.13e-13 | 1e-04 | ORCA | yes |  |
| e_i2_def2-tzvp | Mulliken charge (max over 2, worst #0) | 8.37510264048e-14 | -0 | 8.38e-14 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-svp | energy | -526.816359505 | -526.816359502 | 2.70e-09 | 1e-07 | pyscf | yes |  |
| e_xef2_def2-svp | E nuclear | 136.108554246 | 136.10855425 | 4.37e-09 | 1e-09 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-svp | E one-electron | -1120.22747609 | -1120.22747664 | 5.57e-07 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-svp | E two-electron (coulomb+exchange) | 457.302562334 | 457.30256289 | 5.55e-07 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-svp | nbf | 78 | 78 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_xef2_def2-svp | nmo | 78 | 78 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_xef2_def2-svp | smallest overlap eigenvalue | 0.00578689875125 | 0.00578689875125 | 1.32e-12 | 1e-08 | pyscf | yes |  |
| e_xef2_def2-svp | occupied orbital energies alpha (max over 22, worst #1) | -26.2587116775 | -26.258711358 | 3.20e-07 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-svp | LUMO alpha | 0.0469931899326 | 0.0469931622032 | 2.77e-08 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_xef2_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_xef2_def2-svp | dipole component (au) (max over 3, worst #2) | -1.42108547152e-14 | 2.79396953765e-14 | 4.22e-14 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-svp | Mulliken charge (max over 3, worst #0) | 1.02407827406 | 1.02407852334 | 2.49e-07 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -526.816359502 | -526.816359502 | 1.59e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_xef2_def2-svp | energy at convergence=normal | -526.816359505 | -526.816359502 | 2.69e-09 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -6.39488462184e-14 | 2.79396953765e-14 | 9.19e-14 | 1e-04 | pyscf | yes |  |
| e_xef2_def2-svp | energy | -526.816359505 | -526.816359526 | 2.11e-08 | 1e-06 | ORCA | yes |  |
| e_xef2_def2-svp | HOMO alpha | -0.503275893465 | -0.503276 | 1.07e-07 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-svp | LUMO alpha | 0.0469931899326 | 0.046993 | 1.90e-07 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-svp | dipole component (au) (max over 3, worst #0) | 2.58581025499e-14 | 0 | 2.59e-14 | 1e-04 | ORCA | yes |  |
| e_xef2_def2-svp | Mulliken charge (max over 3, worst #0) | 1.02407827406 | 1.024077 | 1.27e-06 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-tzvp | energy | -527.072438845 | -527.072440495 | 1.65e-06 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | E nuclear | 136.108554246 | 136.10855425 | 4.37e-09 | 1e-09 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | E one-electron | -1120.38714858 | -1120.38715832 | 9.73e-06 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | E two-electron (coulomb+exchange) | 457.206155493 | 457.20616357 | 8.08e-06 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | nbf | 112 | 112 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_xef2_def2-tzvp | nmo | 112 | 112 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_xef2_def2-tzvp | smallest overlap eigenvalue | 0.0037106028287 | 0.0037106028282 | 1.34e-10 | 1e-08 | pyscf | yes |  |
| e_xef2_def2-tzvp | occupied orbital energies alpha (max over 22, worst #19) | -0.545771352524 | -0.545772958805 | 1.61e-06 | 1e-06 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | LUMO alpha | 0.037372518773 | 0.0373738655424 | 1.35e-06 | 1e-06 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_xef2_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_xef2_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.42108547152e-13 | 4.58300064565e-13 | 6.00e-13 | 1e-06 | pyscf | yes |  |
| e_xef2_def2-tzvp | Mulliken charge (max over 3, worst #0) | 1.02540645408 | 1.02540518 | 1.27e-06 | 1e-06 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -527.072440495 | -527.072440495 | 1.93e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_xef2_def2-tzvp | energy at convergence=normal | -527.072438845 | -527.072440495 | 1.65e-06 | 1e-06 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | 1.4921397451e-13 | 4.58300064565e-13 | 3.09e-13 | 1e-04 | pyscf | yes |  |
| e_xef2_def2-tzvp | energy | -527.072438845 | -527.07243887 | 2.42e-08 | 1e-06 | ORCA | yes |  |
| e_xef2_def2-tzvp | HOMO alpha | -0.507403124679 | -0.507403 | 1.25e-07 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-tzvp | LUMO alpha | 0.037372518773 | 0.037373 | 4.81e-07 | 1e-05 | ORCA | yes |  |
| e_xef2_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.42108547152e-13 | -0 | 1.42e-13 | 1e-04 | ORCA | yes |  |
| e_xef2_def2-tzvp | Mulliken charge (max over 3, worst #2) | -0.512703227039 | -0.512704 | 7.73e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-svp | energy | -24.3266722389 | -24.3266722389 | 1.20e-12 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-svp | E nuclear | 2.01208064982 | 2.01208064989 | 6.46e-11 | 1e-09 | pyscf | yes |  |
| e_rbh_def2-svp | E one-electron | -44.3166468155 | -44.3166468438 | 2.83e-08 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-svp | E two-electron (coulomb+exchange) | 17.9778939267 | 17.977893955 | 2.82e-08 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-svp | nbf | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_rbh_def2-svp | nmo | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_rbh_def2-svp | smallest overlap eigenvalue | 0.0402126924236 | 0.0402126924236 | 6.16e-13 | 1e-08 | pyscf | yes |  |
| e_rbh_def2-svp | occupied orbital energies alpha (max over 5, worst #4) | -0.23103911164 | -0.231039094084 | 1.76e-08 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-svp | LUMO alpha | -0.00313468475129 | -0.00313468337069 | 1.38e-09 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_rbh_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_rbh_def2-svp | dipole component (au) (max over 3, worst #2) | -3.63314330586 | -3.63314326844 | 3.74e-08 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-svp | Mulliken charge (max over 2, worst #1) | -0.495170315095 | -0.495170378444 | 6.33e-08 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -24.3266722389 | -24.3266722389 | 1.07e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_rbh_def2-svp | energy at convergence=normal | -24.3266722389 | -24.3266722389 | 1.31e-12 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-svp | dipole at convergence=normal (max over 3, worst #2) | -3.63314327435 | -3.63314326844 | 5.90e-09 | 1e-04 | pyscf | yes |  |
| e_rbh_def2-svp | energy | -24.3266722389 | -24.3266722391 | 1.65e-10 | 1e-06 | ORCA | yes |  |
| e_rbh_def2-svp | HOMO alpha | -0.23103911164 | -0.231039 | 1.12e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-svp | LUMO alpha | -0.00313468475129 | -0.003135 | 3.15e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-svp | dipole component (au) (max over 3, worst #2) | -3.63314330586 | -3.633143957 | 6.51e-07 | 1e-04 | ORCA | yes |  |
| e_rbh_def2-svp | Mulliken charge (max over 2, worst #1) | -0.495170315095 | -0.495171 | 6.85e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-tzvp | energy | -24.3283374288 | -24.3283374288 | 5.08e-13 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-tzvp | E nuclear | 2.01208064982 | 2.01208064989 | 6.46e-11 | 1e-09 | pyscf | yes |  |
| e_rbh_def2-tzvp | E one-electron | -44.3184341406 | -44.3184341843 | 4.36e-08 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-tzvp | E two-electron (coulomb+exchange) | 17.9780160621 | 17.9780161056 | 4.35e-08 | 1e-07 | pyscf | yes |  |
| e_rbh_def2-tzvp | nbf | 39 | 39 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_rbh_def2-tzvp | nmo | 39 | 39 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| e_rbh_def2-tzvp | smallest overlap eigenvalue | 0.0233592890911 | 0.0233592890899 | 5.26e-11 | 1e-08 | pyscf | yes |  |
| e_rbh_def2-tzvp | occupied orbital energies alpha (max over 5, worst #4) | -0.232069486452 | -0.232069465935 | 2.05e-08 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-tzvp | LUMO alpha | -0.0043042401592 | -0.00430423776296 | 2.40e-09 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| e_rbh_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| e_rbh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -3.63998984442 | -3.63998980546 | 3.90e-08 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.486187201828 | -0.486187312628 | 1.11e-07 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -24.3283374288 | -24.3283374288 | 1.78e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| e_rbh_def2-tzvp | energy at convergence=normal | -24.3283374288 | -24.3283374288 | 1.26e-12 | 1e-06 | pyscf | yes |  |
| e_rbh_def2-tzvp | dipole at convergence=normal (max over 3, worst #2) | -3.63998976918 | -3.63998980546 | 3.63e-08 | 1e-04 | pyscf | yes |  |
| e_rbh_def2-tzvp | energy | -24.3283374288 | -24.3283374289 | 1.74e-10 | 1e-06 | ORCA | yes |  |
| e_rbh_def2-tzvp | HOMO alpha | -0.232069486452 | -0.232069 | 4.86e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-tzvp | LUMO alpha | -0.0043042401592 | -0.004304 | 2.40e-07 | 1e-05 | ORCA | yes |  |
| e_rbh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -3.63998984442 | -3.639990654 | 8.10e-07 | 1e-04 | ORCA | yes |  |
| e_rbh_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.486187201828 | -0.486188 | 7.98e-07 | 1e-05 | ORCA | yes |  |
| u_o2_def2-svp | energy | -149.490421191 | -149.490421191 | 7.47e-12 | 1e-08 | pyscf | yes |  |
| u_o2_def2-svp | energy [stability_check=true] | -149.490421191 | -149.490421191 | 7.47e-12 | 1e-08 | pyscf | yes |  |
| u_o2_def2-svp | E nuclear | 28.0498107485 | 28.0498107494 | 9.01e-10 | 1e-09 | pyscf | yes |  |
| u_o2_def2-svp | E one-electron | -261.32902698 | -261.329026991 | 1.12e-08 | 1e-07 | pyscf | yes |  |
| u_o2_def2-svp | E two-electron (coulomb+exchange) | 83.7887950404 | 83.7887950507 | 1.02e-08 | 1e-07 | pyscf | yes |  |
| u_o2_def2-svp | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_o2_def2-svp | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_o2_def2-svp | smallest overlap eigenvalue | 0.0150383066196 | 0.0150383066173 | 1.54e-10 | 1e-08 | pyscf | yes |  |
| u_o2_def2-svp | occupied orbital energies alpha (max over 9, worst #4) | -0.846285050895 | -0.846285052947 | 2.05e-09 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | LUMO alpha | 0.443109256866 | 0.443109256756 | 1.11e-10 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | occupied orbital energies beta (max over 7, worst #2) | -1.57491303923 | -1.57491304225 | 3.02e-09 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | LUMO beta | 0.10827959336 | 0.108279594233 | 8.73e-10 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | <S^2> | 2.03383705262 | 2.03383705301 | 3.90e-10 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | dipole component (au) (max over 3, worst #2) | -4.4408920985e-14 | -9.15474293595e-14 | 4.71e-14 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | Mulliken charge (max over 2, worst #0) | -1.97775823496e-14 | -7.81597009336e-14 | 5.84e-14 | 1e-06 | pyscf | yes |  |
| u_o2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -149.490421191 | -149.490421191 | 8.53e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_o2_def2-svp | energy | -149.490421191 | -149.490421189 | 1.38e-09 | 1e-06 | ORCA | yes |  |
| u_o2_def2-svp | <S^2> | 2.03383705262 | 2.033837 | 5.26e-08 | 1e-04 | ORCA | yes |  |
| u_o2_def2-svp | HOMO alpha | -0.558279385152 | -0.558279 | 3.85e-07 | 1e-05 | ORCA | yes |  |
| u_o2_def2-svp | LUMO alpha | 0.443109256866 | 0.443109 | 2.57e-07 | 1e-05 | ORCA | yes |  |
| u_o2_def2-svp | HOMO beta | -0.579806952492 | -0.579807 | 4.75e-08 | 1e-05 | ORCA | yes |  |
| u_o2_def2-svp | LUMO beta | 0.10827959336 | 0.10828 | 4.07e-07 | 1e-05 | ORCA | yes |  |
| u_o2_def2-svp | dipole component (au) (max over 3, worst #2) | -4.4408920985e-14 | 0 | 4.44e-14 | 1e-04 | ORCA | yes |  |
| u_o2_def2-svp | Mulliken charge (max over 2, worst #0) | -1.97775823496e-14 | -0 | 1.98e-14 | 1e-05 | ORCA | yes |  |
| u_o2_cc-pvtz | energy | -149.675186262 | -149.675186262 | 5.94e-12 | 1e-08 | pyscf | yes |  |
| u_o2_cc-pvtz | energy [stability_check=true] | -149.675186262 | -149.675186262 | 5.94e-12 | 1e-08 | pyscf | yes |  |
| u_o2_cc-pvtz | E nuclear | 28.0498107485 | 28.0498107494 | 9.01e-10 | 1e-09 | pyscf | yes |  |
| u_o2_cc-pvtz | E one-electron | -261.651130977 | -261.651131009 | 3.14e-08 | 1e-07 | pyscf | yes |  |
| u_o2_cc-pvtz | E two-electron (coulomb+exchange) | 83.9261339671 | 83.9261339975 | 3.05e-08 | 1e-07 | pyscf | yes |  |
| u_o2_cc-pvtz | nbf | 60 | 60 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_o2_cc-pvtz | nmo | 60 | 60 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_o2_cc-pvtz | smallest overlap eigenvalue | 0.0038794473237 | 0.00442594978298 | 1.23e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| u_o2_cc-pvtz | occupied orbital energies alpha (max over 9, worst #4) | -0.840686300989 | -0.840686311135 | 1.01e-08 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | LUMO alpha | 0.376539222201 | 0.376539219239 | 2.96e-09 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | occupied orbital energies beta (max over 7, worst #2) | -1.58353464493 | -1.58353465474 | 9.80e-09 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | LUMO beta | 0.109525063686 | 0.109525061713 | 1.97e-09 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | <S^2> | 2.04259952304 | 2.04259952741 | 4.37e-09 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | dipole component (au) (max over 3, worst #2) | -3.10862446895e-13 | 1.11743921001e-12 | 1.43e-12 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | Mulliken charge (max over 2, worst #0) | -1.6557328425e-13 | 3.46389583683e-13 | 5.12e-13 | 1e-06 | pyscf | yes |  |
| u_o2_cc-pvtz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -149.675186262 | -149.675186262 | 1.99e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_ch3_def2-tzvp | energy | -39.5776953237 | -39.5776953237 | 8.60e-13 | 1e-08 | pyscf | yes |  |
| u_ch3_def2-tzvp | energy [stability_check=true] | -39.5776953237 | -39.5776953237 | 8.60e-13 | 1e-08 | pyscf | yes |  |
| u_ch3_def2-tzvp | E nuclear | 9.67725107164 | 9.67725107195 | 3.11e-10 | 1e-09 | pyscf | yes |  |
| u_ch3_def2-tzvp | E one-electron | -71.5820905798 | -71.5820905815 | 1.74e-09 | 1e-07 | pyscf | yes |  |
| u_ch3_def2-tzvp | E two-electron (coulomb+exchange) | 22.3271441844 | 22.3271441859 | 1.43e-09 | 1e-07 | pyscf | yes |  |
| u_ch3_def2-tzvp | nbf | 49 | 49 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_ch3_def2-tzvp | nmo | 49 | 49 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_ch3_def2-tzvp | smallest overlap eigenvalue | 0.00344717293961 | 0.00344717293932 | 8.35e-11 | 1e-08 | pyscf | yes |  |
| u_ch3_def2-tzvp | occupied orbital energies alpha (max over 5, worst #4) | -0.384702220323 | -0.384702224173 | 3.85e-09 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | LUMO alpha | 0.16712531762 | 0.167125317961 | 3.41e-10 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | occupied orbital energies beta (max over 4, worst #1) | -0.85679093592 | -0.856790932872 | 3.05e-09 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | LUMO beta | 0.109720977484 | 0.109720978746 | 1.26e-09 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | <S^2> | 0.761721595164 | 0.76172159836 | 3.20e-09 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | dipole component (au) (max over 3, worst #0) | -7.19539436922e-08 | -7.19549240981e-08 | 9.80e-13 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | Mulliken charge (max over 4, worst #0) | -0.389475718556 | -0.389475710307 | 8.25e-09 | 1e-06 | pyscf | yes |  |
| u_ch3_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -39.5776953237 | -39.5776953237 | 1.71e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_ch3_def2-tzvp | energy | -39.5776953237 | -39.5776953235 | 2.27e-10 | 1e-06 | ORCA | yes |  |
| u_ch3_def2-tzvp | <S^2> | 0.761721595164 | 0.761722 | 4.05e-07 | 1e-04 | ORCA | yes |  |
| u_ch3_def2-tzvp | HOMO alpha | -0.384702220323 | -0.384702 | 2.20e-07 | 1e-05 | ORCA | yes |  |
| u_ch3_def2-tzvp | LUMO alpha | 0.16712531762 | 0.167125 | 3.18e-07 | 1e-05 | ORCA | yes |  |
| u_ch3_def2-tzvp | HOMO beta | -0.566705119516 | -0.566705 | 1.20e-07 | 1e-05 | ORCA | yes |  |
| u_ch3_def2-tzvp | LUMO beta | 0.109720977484 | 0.109721 | 2.25e-08 | 1e-05 | ORCA | yes |  |
| u_ch3_def2-tzvp | dipole component (au) (max over 3, worst #0) | -7.19539436922e-08 | -7.5e-08 | 3.05e-09 | 1e-04 | ORCA | yes |  |
| u_ch3_def2-tzvp | Mulliken charge (max over 4, worst #0) | -0.389475718556 | -0.389477 | 1.28e-06 | 1e-05 | ORCA | yes |  |
| u_no_cc-pvdz | pyscf converged (not counted) |  |  |  | 0e+00 | pyscf | **NO** | pyscf not converged |
| u_no_cc-pvdz | energy | -129.260391626 | -129.260391626 | 2.05e-12 | 1e-08 | pyscf | yes |  |
| u_no_cc-pvdz | energy [stability_check=true] | -129.260391626 | -129.260391626 | 2.05e-12 | 1e-08 | pyscf | yes |  |
| u_no_cc-pvdz | E nuclear | 25.750715859 | 25.7507158599 | 8.27e-10 | 1e-09 | pyscf | yes |  |
| u_no_cc-pvdz | E one-electron | -227.719418945 | -227.719418947 | 2.64e-09 | 1e-07 | pyscf | yes |  |
| u_no_cc-pvdz | E two-electron (coulomb+exchange) | 72.7083114602 | 72.708311462 | 1.81e-09 | 1e-07 | pyscf | yes |  |
| u_no_cc-pvdz | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_no_cc-pvdz | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_no_cc-pvdz | smallest overlap eigenvalue | 0.00973361089976 | 0.0143842091154 | 3.23e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| u_no_cc-pvdz | occupied orbital energies alpha (max over 8, worst #6) | -0.640105832075 | -0.640105841072 | 9.00e-09 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | LUMO alpha | 0.0986706710194 | 0.0986706674585 | 3.56e-09 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | occupied orbital energies beta (max over 7, worst #4) | -0.655577186546 | -0.655577165305 | 2.12e-08 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | LUMO beta | 0.127451552198 | 0.127451543505 | 8.69e-09 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | <S^2> | 0.795234792458 | 0.795234723889 | 6.86e-08 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.120816702895 | -0.120816727742 | 2.48e-08 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | Mulliken charge (max over 2, worst #0) | 0.129569889758 | 0.129569898391 | 8.63e-09 | 1e-06 | pyscf | yes |  |
| u_no_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -129.260391626 | -129.260391626 | 8.53e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_no_cc-pvdz | energy | -129.260391626 | -129.260391625 | 9.08e-10 | 1e-06 | ORCA | yes |  |
| u_no_cc-pvdz | <S^2> | 0.795234792458 | 0.795236 | 1.21e-06 | 1e-04 | ORCA | yes |  |
| u_no_cc-pvdz | HOMO alpha | -0.419001757996 | -0.419002 | 2.42e-07 | 1e-05 | ORCA | yes |  |
| u_no_cc-pvdz | LUMO alpha | 0.0986706710194 | 0.098671 | 3.29e-07 | 1e-05 | ORCA | yes |  |
| u_no_cc-pvdz | HOMO beta | -0.607520560659 | -0.60752 | 5.61e-07 | 1e-05 | ORCA | yes |  |
| u_no_cc-pvdz | LUMO beta | 0.127451552198 | 0.127452 | 4.48e-07 | 1e-05 | ORCA | yes |  |
| u_no_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.120816702895 | -0.120816699 | 3.90e-09 | 1e-04 | ORCA | yes |  |
| u_no_cc-pvdz | Mulliken charge (max over 2, worst #0) | 0.129569889758 | 0.12957 | 1.10e-07 | 1e-05 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | energy | -75.403648014 | -75.403648014 | 2.84e-14 | 1e-08 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | energy [stability_check=true] | -75.403648014 | -75.403648014 | 2.84e-14 | 1e-08 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | E nuclear | 4.36434813116 | 4.3643481313 | 1.40e-10 | 1e-09 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | E one-electron | -112.591121127 | -112.591121171 | 4.38e-08 | 1e-07 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | E two-electron (coulomb+exchange) | 32.8231249815 | 32.8231250252 | 4.37e-08 | 1e-07 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | nbf | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | nmo | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | smallest overlap eigenvalue | 0.00341611199534 | 0.00341611199512 | 6.15e-11 | 1e-08 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -20.6514133968 | -20.651413418 | 2.12e-08 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | LUMO alpha | 0.0357111507278 | 0.035711150758 | 3.02e-11 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | occupied orbital energies beta (max over 4, worst #0) | -20.6105357738 | -20.6105357943 | 2.05e-08 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | LUMO beta | 0.0371698361766 | 0.0371698359133 | 2.63e-10 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | <S^2> | 0.75655883233 | 0.756558831298 | 1.03e-09 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | 0.696703151034 | 0.696703164032 | 1.30e-08 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | Mulliken charge (max over 2, worst #0) | -0.20728122993 | -0.207281241923 | 1.20e-08 | 1e-06 | pyscf | yes |  |
| u_oh_aug-cc-pvdz | energy | -75.403648014 | -75.4036480138 | 2.51e-10 | 1e-06 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | <S^2> | 0.75655883233 | 0.756559 | 1.68e-07 | 1e-04 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | HOMO alpha | -0.561594888571 | -0.561595 | 1.11e-07 | 1e-05 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | LUMO alpha | 0.0357111507278 | 0.035711 | 1.51e-07 | 1e-05 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | HOMO beta | -0.511943084451 | -0.511943 | 8.45e-08 | 1e-05 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | LUMO beta | 0.0371698361766 | 0.03717 | 1.64e-07 | 1e-05 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | 0.696703151034 | 0.696703476 | 3.25e-07 | 1e-04 | ORCA | yes |  |
| u_oh_aug-cc-pvdz | Mulliken charge (max over 2, worst #1) | 0.20728122993 | 0.207282 | 7.70e-07 | 1e-05 | ORCA | yes |  |
| u_h2op_def2-svp | energy | -75.5621656659 | -75.5621656659 | 3.17e-12 | 1e-08 | pyscf | yes |  |
| u_h2op_def2-svp | energy [stability_check=true] | -75.5621656659 | -75.5621656659 | 3.17e-12 | 1e-08 | pyscf | yes |  |
| u_h2op_def2-svp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| u_h2op_def2-svp | E one-electron | -117.960489348 | -117.960489361 | 1.34e-08 | 1e-07 | pyscf | yes |  |
| u_h2op_def2-svp | E two-electron (coulomb+exchange) | 33.2091304527 | 33.2091304659 | 1.31e-08 | 1e-07 | pyscf | yes |  |
| u_h2op_def2-svp | nbf | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_h2op_def2-svp | nmo | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_h2op_def2-svp | smallest overlap eigenvalue | 0.03749635341 | 0.0374963534076 | 6.16e-11 | 1e-08 | pyscf | yes |  |
| u_h2op_def2-svp | occupied orbital energies alpha (max over 5, worst #0) | -21.1328131523 | -21.1328131597 | 7.41e-09 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | LUMO alpha | -0.144147616695 | -0.144147617342 | 6.47e-10 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | occupied orbital energies beta (max over 4, worst #0) | -21.0866865261 | -21.0866865314 | 5.35e-09 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | LUMO beta | -0.316525116946 | -0.316525118204 | 1.26e-09 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | <S^2> | 0.75624652335 | 0.756246523536 | 1.85e-10 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | dipole component (au) (max over 3, worst #2) | -0.915071750134 | -0.915071752867 | 2.73e-09 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | Mulliken charge (max over 3, worst #0) | 0.382334226896 | 0.382334225888 | 1.01e-09 | 1e-06 | pyscf | yes |  |
| u_h2op_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -75.5621656659 | -75.5621656659 | 2.27e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_hip_def2-svp | energy | -296.876070271 | -296.876070271 | 1.76e-12 | 1e-07 | pyscf | yes |  |
| u_hip_def2-svp | energy [stability_check=true] | -296.876070271 | -296.876070271 | 1.76e-12 | 1e-07 | pyscf | yes |  |
| u_hip_def2-svp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| u_hip_def2-svp | E one-electron | -525.883011394 | -525.883011393 | 6.98e-10 | 1e-07 | pyscf | yes |  |
| u_hip_def2-svp | E two-electron (coulomb+exchange) | 220.784796765 | 220.784796764 | 9.61e-10 | 1e-07 | pyscf | yes |  |
| u_hip_def2-svp | nbf | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_hip_def2-svp | nmo | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_hip_def2-svp | smallest overlap eigenvalue | 0.042917981831 | 0.0429179818286 | 5.48e-11 | 1e-08 | pyscf | yes |  |
| u_hip_def2-svp | occupied orbital energies alpha (max over 13, worst #11) | -0.751787234305 | -0.751787235367 | 1.06e-09 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | LUMO alpha | -0.159780894146 | -0.159780893787 | 3.59e-10 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | occupied orbital energies beta (max over 12, worst #9) | -1.17712575774 | -1.17712575632 | 1.43e-09 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | LUMO beta | -0.328987026616 | -0.32898702613 | 4.86e-10 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | <S^2> | 0.75821883838 | 0.758218838781 | 4.01e-10 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | dipole component (au) (max over 3, worst #2) | 2.51190476665 | 2.51190476218 | 4.47e-09 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | Mulliken charge (max over 2, worst #0) | 0.195340616989 | 0.195340618122 | 1.13e-09 | 1e-06 | pyscf | yes |  |
| u_hip_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -296.876070271 | -296.876070271 | 2.84e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| u_hip_def2-svp | energy | -296.876070271 | -296.876070271 | 1.59e-12 | 1e-06 | ORCA | yes |  |
| u_hip_def2-svp | <S^2> | 0.75821883838 | 0.758219 | 1.62e-07 | 1e-04 | ORCA | yes |  |
| u_hip_def2-svp | HOMO alpha | -0.692152942269 | -0.692153 | 5.77e-08 | 1e-05 | ORCA | yes |  |
| u_hip_def2-svp | LUMO alpha | -0.159780894146 | -0.159781 | 1.06e-07 | 1e-05 | ORCA | yes |  |
| u_hip_def2-svp | HOMO beta | -0.669764723834 | -0.669765 | 2.76e-07 | 1e-05 | ORCA | yes |  |
| u_hip_def2-svp | LUMO beta | -0.328987026616 | -0.328987 | 2.66e-08 | 1e-05 | ORCA | yes |  |
| u_hip_def2-svp | Mulliken charge (max over 2, worst #1) | 0.804659383011 | 0.804658 | 1.38e-06 | 1e-05 | ORCA | yes |  |
| u_n2str_cc-pvdz | energy [default] | -108.330582754 | -108.769405741 | 4.39e-01 | 1e-08 | pyscf lowest | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| u_n2str_cc-pvdz | energy [__stab] (not counted) | -108.769405741 | -108.769405741 | 1.83e-12 | 1e-08 | pyscf lowest | yes |  |
| u_n2str_cc-pvdz | energy [__bs45] (not counted) | -108.659688487 | -108.769405741 | 1.10e-01 | 1e-08 | pyscf lowest | **NO** |  |
| u_n2str_cc-pvdz | energy [__bs45nostab] (not counted) | -108.659688487 | -108.769405741 | 1.10e-01 | 1e-08 | pyscf lowest | **NO** |  |
| u_n2str_cc-pvdz | lowest UHF energy found by DUSK | -108.769405741 | -108.769405741 | 1.83e-12 | 1e-08 | pyscf lowest | yes | pyscf: plain -108.3305827537 -> -108.7694057411, mixed guess -108.7694057411 -> -108.7694057411 |
| u_n2str_cc-pvdz | E nuclear | 12.9648416671 | 12.9648416675 | 4.17e-10 | 1e-09 | pyscf | yes |  |
| u_n2str_cc-pvdz | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_n2str_cc-pvdz | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| u_n2str_cc-pvdz | smallest overlap eigenvalue | 0.0259527321942 | 0.0760484909106 | 6.59e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| u_n2str_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -108.769405741 | -108.769405741 | 5.68e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_n2str_cc-pvdz | energy | -108.330582754 | -108.46862142 | 1.38e-01 | 1e-08 | pyscf | **NO** | pyscf followed an instability: -108.3305827537 -> -108.4686214203; saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | E nuclear | 12.9648416671 | 12.9648416675 | 4.17e-10 | 1e-09 | pyscf | yes |  |
| r_n2str_cc-pvdz | E one-electron | -172.608451203 | -173.116717752 | 5.08e-01 | 1e-07 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | E two-electron (coulomb+exchange) | 51.3130267822 | 51.6832546639 | 3.70e-01 | 1e-07 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_n2str_cc-pvdz | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| r_n2str_cc-pvdz | smallest overlap eigenvalue | 0.0259527321942 | 0.0760484909106 | 6.59e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| r_n2str_cc-pvdz | occupied orbital energies alpha (max over 7, worst #0) | -15.8254037248 | -15.7401006774 | 8.53e-02 | 1e-06 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | LUMO alpha | -0.0833323106469 | 0.0271049279508 | 1.10e-01 | 1e-06 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| r_n2str_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| r_n2str_cc-pvdz | dipole component (au) (max over 3, worst #2) | -2.78573608625e-09 | -1.80411241502e-14 | 2.79e-09 | 1e-06 | pyscf | yes |  |
| r_n2str_cc-pvdz | Mulliken charge (max over 2, worst #0) | -7.47233131924e-10 | -8.881784197e-16 | 7.47e-10 | 1e-06 | pyscf | yes |  |
| r_n2str_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -108.46862142 | -108.46862142 | 1.14e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| r_n2str_cc-pvdz | energy at convergence=normal | -108.330582754 | -108.46862142 | 1.38e-01 | 1e-06 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| r_n2str_cc-pvdz | dipole at convergence=normal (max over 3, worst #2) | 1.356408319e-09 | -1.80411241502e-14 | 1.36e-09 | 1e-04 | pyscf | yes |  |
| o_o2_def2-svp | energy | -149.470463383 | -149.47070666 | 2.43e-04 | 1e-08 | pyscf | **NO** | pyscf followed an instability: -149.4704633833 -> -149.4707066605; saddle point on both sides at default; stability_check follow-up agrees |
| o_o2_def2-svp | energy [stability_check=true] | -149.47070666 | -149.47070666 | 6.91e-12 | 1e-08 | pyscf | yes |  |
| o_o2_def2-svp | E nuclear | 28.0498107485 | 28.0498107494 | 9.01e-10 | 1e-09 | pyscf | yes |  |
| o_o2_def2-svp | E one-electron | -261.323073988 | -261.334734942 | 1.17e-02 | 1e-07 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| o_o2_def2-svp | E two-electron (coulomb+exchange) | 83.8027998567 | 83.8142175324 | 1.14e-02 | 1e-07 | pyscf | **NO** | saddle point on both sides at default; stability_check follow-up agrees |
| o_o2_def2-svp | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_o2_def2-svp | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_o2_def2-svp | smallest overlap eigenvalue | 0.0150383066196 | 0.0150383066173 | 1.54e-10 | 1e-08 | pyscf | yes |  |
| o_o2_def2-svp | <S^2> | 2 | 2 | 7.11e-15 | 1e-10 | pyscf | yes |  |
| o_o2_def2-svp | <S^2> exact S(S+1) | 2 | 2 | 7.11e-15 | 1e-10 | exact | yes |  |
| o_o2_def2-svp | dipole component (au) (max over 3, worst #2) | 1.7763568394e-15 | -9.39402236555e-11 | 9.39e-11 | 1e-06 | pyscf | yes |  |
| o_o2_def2-svp | Mulliken charge (max over 2, worst #0) | 4.31061436545e-14 | -4.35154134948e-11 | 4.36e-11 | 1e-06 | pyscf | yes |  |
| o_o2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -149.47070666 | -149.47070666 | 5.68e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| o_o2_def2-svp | energy | -149.470463383 | -149.470463382 | 1.50e-09 | 1e-06 | ORCA | yes |  |
| o_o2_def2-svp | dipole component (au) (max over 3, worst #2) | 1.7763568394e-15 | 0 | 1.78e-15 | 1e-04 | ORCA | yes |  |
| o_o2_def2-svp | Mulliken charge (max over 2, worst #1) | -5.28656979304e-14 | -0 | 5.29e-14 | 1e-05 | ORCA | yes |  |
| o_ch3_def2-tzvp | energy | -39.573185526 | -39.573185526 | 1.49e-13 | 1e-08 | pyscf | yes |  |
| o_ch3_def2-tzvp | energy [stability_check=true] | -39.573185526 | -39.573185526 | 1.49e-13 | 1e-08 | pyscf | yes |  |
| o_ch3_def2-tzvp | E nuclear | 9.67725107164 | 9.67725107195 | 3.11e-10 | 1e-09 | pyscf | yes |  |
| o_ch3_def2-tzvp | E one-electron | -71.5783706671 | -71.5783706522 | 1.49e-08 | 1e-07 | pyscf | yes |  |
| o_ch3_def2-tzvp | E two-electron (coulomb+exchange) | 22.3279340694 | 22.3279340542 | 1.52e-08 | 1e-07 | pyscf | yes |  |
| o_ch3_def2-tzvp | nbf | 49 | 49 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_ch3_def2-tzvp | nmo | 49 | 49 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_ch3_def2-tzvp | smallest overlap eigenvalue | 0.00344717293961 | 0.00344717293932 | 8.35e-11 | 1e-08 | pyscf | yes |  |
| o_ch3_def2-tzvp | <S^2> | 0.75 | 0.75 | 8.88e-16 | 1e-10 | pyscf | yes |  |
| o_ch3_def2-tzvp | <S^2> exact S(S+1) | 0.75 | 0.75 | 8.88e-16 | 1e-10 | exact | yes |  |
| o_ch3_def2-tzvp | dipole component (au) (max over 3, worst #0) | -7.00253415253e-08 | -7.0025734919e-08 | 3.93e-13 | 1e-06 | pyscf | yes |  |
| o_ch3_def2-tzvp | Mulliken charge (max over 4, worst #0) | -0.39993483297 | -0.399934832501 | 4.69e-10 | 1e-06 | pyscf | yes |  |
| o_ch3_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -39.573185526 | -39.573185526 | 1.85e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| o_ch3_def2-tzvp | energy | -39.573185526 | -39.5731855258 | 2.57e-10 | 1e-06 | ORCA | yes |  |
| o_ch3_def2-tzvp | dipole component (au) (max over 3, worst #0) | -7.00253415253e-08 | -5.9e-08 | 1.10e-08 | 1e-04 | ORCA | yes |  |
| o_ch3_def2-tzvp | Mulliken charge (max over 4, worst #0) | -0.39993483297 | -0.399937 | 2.17e-06 | 1e-05 | ORCA | yes |  |
| o_no_cc-pvdz | energy | -129.253641192 | -129.253641192 | 1.53e-12 | 1e-08 | pyscf | yes |  |
| o_no_cc-pvdz | energy [stability_check=true] | -129.253641192 | -129.253641192 | 1.53e-12 | 1e-08 | pyscf | yes |  |
| o_no_cc-pvdz | E nuclear | 25.750715859 | 25.7507158599 | 8.27e-10 | 1e-09 | pyscf | yes |  |
| o_no_cc-pvdz | E one-electron | -227.714551363 | -227.714551383 | 1.95e-08 | 1e-07 | pyscf | yes |  |
| o_no_cc-pvdz | E two-electron (coulomb+exchange) | 72.7101943117 | 72.7101943304 | 1.87e-08 | 1e-07 | pyscf | yes |  |
| o_no_cc-pvdz | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_no_cc-pvdz | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_no_cc-pvdz | smallest overlap eigenvalue | 0.00973361089976 | 0.0143842091154 | 3.23e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| o_no_cc-pvdz | <S^2> | 0.75 | 0.75 | 2.66e-15 | 1e-10 | pyscf | yes |  |
| o_no_cc-pvdz | <S^2> exact S(S+1) | 0.75 | 0.75 | 2.66e-15 | 1e-10 | exact | yes |  |
| o_no_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.137676245225 | -0.13767626941 | 2.42e-08 | 1e-06 | pyscf | yes |  |
| o_no_cc-pvdz | Mulliken charge (max over 2, worst #0) | 0.135104598055 | 0.135104609127 | 1.11e-08 | 1e-06 | pyscf | yes |  |
| o_no_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -129.253641192 | -129.253641192 | 1.71e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| o_no_cc-pvdz | energy | -129.253641192 | -129.2518894 | 1.75e-03 | 1e-06 | ORCA | **NO** | ORCA on a higher ROHF solution; DUSK = pyscf, lower |
| o_no_cc-pvdz | dipole component (au) (max over 3, worst #2) | -0.137676245225 | -0.131651134 | 6.03e-03 | 1e-04 | ORCA | **NO** | ORCA on a higher ROHF solution; DUSK = pyscf, lower |
| o_no_cc-pvdz | Mulliken charge (max over 2, worst #1) | -0.135104598055 | -0.131993 | 3.11e-03 | 1e-05 | ORCA | **NO** | ORCA on a higher ROHF solution; DUSK = pyscf, lower |
| o_h2op_def2-svp | energy | -75.5575874875 | -75.5575874875 | 3.15e-12 | 1e-08 | pyscf | yes |  |
| o_h2op_def2-svp | energy [stability_check=true] | -75.5575874875 | -75.5575874875 | 3.15e-12 | 1e-08 | pyscf | yes |  |
| o_h2op_def2-svp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| o_h2op_def2-svp | E one-electron | -117.962995057 | -117.96299506 | 3.20e-09 | 1e-07 | pyscf | yes |  |
| o_h2op_def2-svp | E two-electron (coulomb+exchange) | 33.2162143401 | 33.216214343 | 2.91e-09 | 1e-07 | pyscf | yes |  |
| o_h2op_def2-svp | nbf | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_h2op_def2-svp | nmo | 24 | 24 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_h2op_def2-svp | smallest overlap eigenvalue | 0.03749635341 | 0.0374963534076 | 6.16e-11 | 1e-08 | pyscf | yes |  |
| o_h2op_def2-svp | <S^2> | 0.75 | 0.75 | 7.55e-15 | 1e-10 | pyscf | yes |  |
| o_h2op_def2-svp | <S^2> exact S(S+1) | 0.75 | 0.75 | 7.55e-15 | 1e-10 | exact | yes |  |
| o_h2op_def2-svp | dipole component (au) (max over 3, worst #2) | -0.916378348804 | -0.916378370689 | 2.19e-08 | 1e-06 | pyscf | yes |  |
| o_h2op_def2-svp | Mulliken charge (max over 3, worst #0) | 0.379135691864 | 0.379135691249 | 6.14e-10 | 1e-06 | pyscf | yes |  |
| o_h2op_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -75.5575874875 | -75.5575874875 | 7.11e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| o_hip_def2-svp | energy | -296.872470773 | -296.872470773 | 1.19e-12 | 1e-07 | pyscf | yes |  |
| o_hip_def2-svp | energy [stability_check=true] | -296.872470773 | -296.872470773 | 1.19e-12 | 1e-07 | pyscf | yes |  |
| o_hip_def2-svp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| o_hip_def2-svp | E one-electron | -525.881150482 | -525.881150482 | 1.06e-10 | 1e-07 | pyscf | yes |  |
| o_hip_def2-svp | E two-electron (coulomb+exchange) | 220.786535351 | 220.786535351 | 1.57e-10 | 1e-07 | pyscf | yes |  |
| o_hip_def2-svp | nbf | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_hip_def2-svp | nmo | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_hip_def2-svp | smallest overlap eigenvalue | 0.042917981831 | 0.0429179818286 | 5.48e-11 | 1e-08 | pyscf | yes |  |
| o_hip_def2-svp | <S^2> | 0.75 | 0.75 | 1.78e-14 | 1e-10 | pyscf | yes |  |
| o_hip_def2-svp | <S^2> exact S(S+1) | 0.75 | 0.75 | 1.78e-14 | 1e-10 | exact | yes |  |
| o_hip_def2-svp | dipole component (au) (max over 3, worst #2) | 2.51083633521 | 2.51083634144 | 6.23e-09 | 1e-06 | pyscf | yes |  |
| o_hip_def2-svp | Mulliken charge (max over 2, worst #0) | 0.196058774136 | 0.196058776687 | 2.55e-09 | 1e-06 | pyscf | yes |  |
| o_hip_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -296.872470773 | -296.872470773 | 1.14e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| o_hip_def2-svp | energy | -296.872470773 | -296.872209577 | 2.61e-04 | 1e-06 | ORCA | **NO** | ORCA on a higher ROHF solution; DUSK = pyscf, lower |
| o_hip_def2-svp | Mulliken charge (max over 2, worst #1) | 0.803941225864 | 0.803922 | 1.92e-05 | 1e-05 | ORCA | **NO** | ORCA on a higher ROHF solution; DUSK = pyscf, lower |
| o_oh_aug-cc-pvdz | energy | -75.3993273942 | -75.3993273942 | 1.55e-12 | 1e-08 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | energy [stability_check=true] | -75.3993273942 | -75.3993273942 | 1.55e-12 | 1e-08 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | E nuclear | 4.36434813116 | 4.3643481313 | 1.40e-10 | 1e-09 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | E one-electron | -112.594224893 | -112.594224925 | 3.26e-08 | 1e-07 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | E two-electron (coulomb+exchange) | 32.8305493673 | 32.8305493998 | 3.24e-08 | 1e-07 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | nbf | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | nmo | 32 | 32 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | smallest overlap eigenvalue | 0.00341611199534 | 0.00341611199512 | 6.15e-11 | 1e-08 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | <S^2> | 0.75 | 0.75 | 4.44e-16 | 1e-10 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | <S^2> exact S(S+1) | 0.75 | 0.75 | 4.44e-16 | 1e-10 | exact | yes |  |
| o_oh_aug-cc-pvdz | dipole component (au) (max over 3, worst #2) | 0.696947064737 | 0.696947071901 | 7.16e-09 | 1e-06 | pyscf | yes |  |
| o_oh_aug-cc-pvdz | Mulliken charge (max over 2, worst #1) | 0.208872233229 | 0.20887222717 | 6.06e-09 | 1e-06 | pyscf | yes |  |
| d_alanine_def2-svp | energy | -321.566884417 | -321.566884417 | 2.88e-11 | 1e-08 | pyscf | yes |  |
| d_alanine_def2-svp | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| d_alanine_def2-svp | E one-electron | -934.862532176 | -934.862532156 | 2.06e-08 | 1e-07 | pyscf | yes |  |
| d_alanine_def2-svp | E two-electron (coulomb+exchange) | 363.607641002 | 363.607640973 | 2.86e-08 | 1e-07 | pyscf | yes |  |
| d_alanine_def2-svp | nbf | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_alanine_def2-svp | nmo | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_alanine_def2-svp | smallest overlap eigenvalue | 0.0019351315581 | 0.00193513155765 | 2.30e-10 | 1e-08 | pyscf | yes |  |
| d_alanine_def2-svp | occupied orbital energies alpha (max over 24, worst #0) | -20.4475572644 | -20.4475573126 | 4.82e-08 | 1e-06 | pyscf | yes |  |
| d_alanine_def2-svp | LUMO alpha | 0.0894877288004 | 0.0894877302485 | 1.45e-09 | 1e-06 | pyscf | yes |  |
| d_alanine_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| d_alanine_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| d_alanine_def2-svp | dipole component (au) (max over 3, worst #1) | 0.107179166776 | 0.10717909965 | 6.71e-08 | 1e-06 | pyscf | yes |  |
| d_alanine_def2-svp | Mulliken charge (max over 13, worst #2) | 0.457957598471 | 0.457957647486 | 4.90e-08 | 1e-06 | pyscf | yes |  |
| d_alanine_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -321.566884417 | -321.566884417 | 1.71e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| s_alanine_def2-svp | energy | -321.566884417 | -321.566884417 | 2.69e-11 | 1e-08 | pyscf | yes |  |
| s_alanine_def2-svp | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| s_alanine_def2-svp | E one-electron | -934.862532176 | -934.862532156 | 2.07e-08 | 1e-07 | pyscf | yes |  |
| s_alanine_def2-svp | E two-electron (coulomb+exchange) | 363.607641002 | 363.607640973 | 2.88e-08 | 1e-07 | pyscf | yes |  |
| s_alanine_def2-svp | nbf | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| s_alanine_def2-svp | nmo | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| s_alanine_def2-svp | smallest overlap eigenvalue | 0.0019351315581 | 0.00193513155765 | 2.30e-10 | 1e-08 | pyscf | yes |  |
| s_alanine_def2-svp | occupied orbital energies alpha (max over 24, worst #0) | -20.4475572644 | -20.4475573125 | 4.81e-08 | 1e-06 | pyscf | yes |  |
| s_alanine_def2-svp | LUMO alpha | 0.0894877288004 | 0.0894877302493 | 1.45e-09 | 1e-06 | pyscf | yes |  |
| s_alanine_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| s_alanine_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| s_alanine_def2-svp | dipole component (au) (max over 3, worst #1) | 0.107179166774 | 0.107179099648 | 6.71e-08 | 1e-06 | pyscf | yes |  |
| s_alanine_def2-svp | Mulliken charge (max over 13, worst #2) | 0.45795759847 | 0.457957647496 | 4.90e-08 | 1e-06 | pyscf | yes |  |
| s_alanine_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -321.566884417 | -321.566884417 | 2.50e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| d_benzene_def2-tzvp | energy | -230.783522747 | -230.783522748 | 2.86e-10 | 1e-08 | pyscf | yes |  |
| d_benzene_def2-tzvp | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| d_benzene_def2-tzvp | E one-electron | -712.968202045 | -712.968202048 | 2.73e-09 | 1e-07 | pyscf | yes |  |
| d_benzene_def2-tzvp | E two-electron (coulomb+exchange) | 278.960319211 | 278.960319207 | 4.08e-09 | 1e-07 | pyscf | yes |  |
| d_benzene_def2-tzvp | nbf | 222 | 222 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_benzene_def2-tzvp | nmo | 222 | 222 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_benzene_def2-tzvp | smallest overlap eigenvalue | 1.04893568473e-05 | 1.04893568444e-05 | 2.78e-10 | 1e-08 | pyscf | yes |  |
| d_benzene_def2-tzvp | occupied orbital energies alpha (max over 21, worst #3) | -11.2336271525 | -11.2336271504 | 2.16e-09 | 1e-06 | pyscf | yes |  |
| d_benzene_def2-tzvp | LUMO alpha | 0.122917419721 | 0.122917421308 | 1.59e-09 | 1e-06 | pyscf | yes |  |
| d_benzene_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| d_benzene_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| d_benzene_def2-tzvp | dipole component (au) (max over 3, worst #0) | -2.24176233132e-12 | -2.73753242297e-13 | 1.97e-12 | 1e-06 | pyscf | yes |  |
| d_benzene_def2-tzvp | Mulliken charge (max over 12, worst #0) | -0.125385377305 | -0.125385395765 | 1.85e-08 | 1e-06 | pyscf | yes |  |
| d_benzene_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -230.783522748 | -230.783522748 | 9.09e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| d_hi_def2-tzvp | energy | -297.242009246 | -297.242009246 | 1.42e-12 | 1e-07 | pyscf | yes |  |
| d_hi_def2-tzvp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| d_hi_def2-tzvp | E one-electron | -534.509645845 | -534.50964583 | 1.53e-08 | 1e-07 | pyscf | yes |  |
| d_hi_def2-tzvp | E two-electron (coulomb+exchange) | 229.045492241 | 229.045492225 | 1.55e-08 | 1e-07 | pyscf | yes |  |
| d_hi_def2-tzvp | nbf | 56 | 56 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_hi_def2-tzvp | nmo | 56 | 56 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_hi_def2-tzvp | smallest overlap eigenvalue | 0.00543213527835 | 0.00543213527831 | 7.50e-12 | 1e-08 | pyscf | yes |  |
| d_hi_def2-tzvp | occupied orbital energies alpha (max over 13, worst #0) | -7.7479464685 | -7.74794646533 | 3.18e-09 | 1e-06 | pyscf | yes |  |
| d_hi_def2-tzvp | LUMO alpha | 0.0876233039915 | 0.0876233060428 | 2.05e-09 | 1e-06 | pyscf | yes |  |
| d_hi_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| d_hi_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| d_hi_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.221140495071 | -0.221140447568 | 4.75e-08 | 1e-06 | pyscf | yes |  |
| d_hi_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.133477782917 | -0.133477768188 | 1.47e-08 | 1e-06 | pyscf | yes |  |
| d_hi_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -297.242009246 | -297.242009246 | 4.55e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| d_o2_def2-tzvp | energy | -149.683261829 | -149.683261829 | 4.18e-12 | 1e-08 | pyscf | yes |  |
| d_o2_def2-tzvp | energy [stability_check=true] | -149.683261829 | -149.683261829 | 4.18e-12 | 1e-08 | pyscf | yes |  |
| d_o2_def2-tzvp | E nuclear | 28.0498107485 | 28.0498107494 | 9.01e-10 | 1e-09 | pyscf | yes |  |
| d_o2_def2-tzvp | E one-electron | -261.630175181 | -261.630175211 | 3.00e-08 | 1e-07 | pyscf | yes |  |
| d_o2_def2-tzvp | E two-electron (coulomb+exchange) | 83.8971026026 | 83.8971026316 | 2.91e-08 | 1e-07 | pyscf | yes |  |
| d_o2_def2-tzvp | nbf | 62 | 62 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_o2_def2-tzvp | nmo | 62 | 62 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_o2_def2-tzvp | smallest overlap eigenvalue | 0.00187892947168 | 0.00187892947099 | 3.71e-10 | 1e-08 | pyscf | yes |  |
| d_o2_def2-tzvp | occupied orbital energies alpha (max over 9, worst #4) | -0.844202663731 | -0.844202672508 | 8.78e-09 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | LUMO alpha | 0.335358048138 | 0.335358045653 | 2.48e-09 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | occupied orbital energies beta (max over 7, worst #2) | -1.58531508133 | -1.58531509191 | 1.06e-08 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | LUMO beta | 0.102828737887 | 0.102828736423 | 1.46e-09 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | <S^2> | 2.04562864968 | 2.04562865369 | 4.01e-09 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | dipole component (au) (max over 3, worst #2) | 3.19744231092e-14 | 1.66200386786e-13 | 1.34e-13 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | Mulliken charge (max over 2, worst #0) | -4.86297200425e-14 | 2.30926389122e-14 | 7.17e-14 | 1e-06 | pyscf | yes |  |
| d_o2_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -149.683261829 | -149.683261829 | 0.00e+00 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| d_ch3_def2-svp | energy | -39.5288782618 | -39.5288782618 | 6.47e-13 | 1e-08 | pyscf | yes |  |
| d_ch3_def2-svp | energy [stability_check=true] | -39.5288782618 | -39.5288782618 | 6.47e-13 | 1e-08 | pyscf | yes |  |
| d_ch3_def2-svp | E nuclear | 9.67725107164 | 9.67725107195 | 3.11e-10 | 1e-09 | pyscf | yes |  |
| d_ch3_def2-svp | E one-electron | -71.5080042966 | -71.5080042932 | 3.36e-09 | 1e-07 | pyscf | yes |  |
| d_ch3_def2-svp | E two-electron (coulomb+exchange) | 22.3018749631 | 22.3018749595 | 3.67e-09 | 1e-07 | pyscf | yes |  |
| d_ch3_def2-svp | nbf | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_ch3_def2-svp | nmo | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| d_ch3_def2-svp | smallest overlap eigenvalue | 0.0220388624057 | 0.0220388624038 | 8.91e-11 | 1e-08 | pyscf | yes |  |
| d_ch3_def2-svp | <S^2> | 0.75 | 0.75 | 3.55e-15 | 1e-10 | pyscf | yes |  |
| d_ch3_def2-svp | <S^2> exact S(S+1) | 0.75 | 0.75 | 3.55e-15 | 1e-10 | exact | yes |  |
| d_ch3_def2-svp | dipole component (au) (max over 3, worst #0) | -6.11144961304e-08 | -6.11139248097e-08 | 5.71e-13 | 1e-06 | pyscf | yes |  |
| d_ch3_def2-svp | Mulliken charge (max over 4, worst #0) | -0.207980778504 | -0.207980802485 | 2.40e-08 | 1e-06 | pyscf | yes |  |
| d_ch3_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -39.5288782618 | -39.5288782618 | 6.39e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_h2o_def2-tzvp | energy | -76.0589606973 | -76.0589606973 | 2.56e-12 | 1e-07 | pyscf | yes |  |
| i_h2o_def2-tzvp | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| i_h2o_def2-tzvp | E one-electron | -123.069413899 | -123.069413963 | 6.47e-08 | 1e-07 | pyscf | yes |  |
| i_h2o_def2-tzvp | E two-electron (coulomb+exchange) | 37.8212599723 | 37.8212600367 | 6.44e-08 | 1e-07 | pyscf | yes |  |
| i_h2o_def2-tzvp | nbf | 43 | 43 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_h2o_def2-tzvp | nmo | 43 | 43 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_h2o_def2-tzvp | smallest overlap eigenvalue | 0.00831801082146 | 0.00831801082036 | 1.32e-10 | 1e-08 | pyscf | yes |  |
| i_h2o_def2-tzvp | occupied orbital energies alpha (max over 5, worst #0) | -20.5600076598 | -20.5600076822 | 2.24e-08 | 1e-06 | pyscf | yes |  |
| i_h2o_def2-tzvp | LUMO alpha | 0.127549222959 | 0.127549220697 | 2.26e-09 | 1e-06 | pyscf | yes |  |
| i_h2o_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_h2o_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_h2o_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.851871111715 | -0.85187114145 | 2.97e-08 | 1e-06 | pyscf | yes |  |
| i_h2o_def2-tzvp | Mulliken charge (max over 3, worst #0) | -0.686669512623 | -0.686669510378 | 2.24e-09 | 1e-06 | pyscf | yes |  |
| i_h2o_def2-tzvp | RI error E(RI)-E(exact) | 5.4887882186e-06 | 5.48878813333e-06 | 8.53e-14 | 1e-07 | pyscf | yes | DUSK exact from r_h2o_def2-tzvp |
| i_h2o_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -76.0589606973 | -76.0589606973 | 4.97e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_h2o_def2-tzvp | energy | -76.0589606973 | -76.0589606969 | 4.11e-10 | 1e-06 | ORCA | yes |  |
| i_h2o_def2-tzvp | HOMO alpha | -0.508110860405 | -0.508111 | 1.40e-07 | 1e-05 | ORCA | yes |  |
| i_h2o_def2-tzvp | LUMO alpha | 0.127549222959 | 0.127549 | 2.23e-07 | 1e-05 | ORCA | yes |  |
| i_h2o_def2-tzvp | dipole component (au) (max over 3, worst #2) | -0.851871111715 | -0.851871088 | 2.37e-08 | 1e-04 | ORCA | yes |  |
| i_h2o_def2-tzvp | Mulliken charge (max over 3, worst #0) | -0.686669512623 | -0.68667 | 4.87e-07 | 1e-05 | ORCA | yes |  |
| i_benzene_def2-svp | energy | -230.535510295 | -230.535510295 | 2.13e-12 | 1e-07 | pyscf | yes |  |
| i_benzene_def2-svp | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| i_benzene_def2-svp | E one-electron | -712.479546773 | -712.479546778 | 5.41e-09 | 1e-07 | pyscf | yes |  |
| i_benzene_def2-svp | E two-electron (coulomb+exchange) | 278.71967639 | 278.719676389 | 1.12e-09 | 1e-07 | pyscf | yes |  |
| i_benzene_def2-svp | nbf | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_benzene_def2-svp | nmo | 114 | 114 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_benzene_def2-svp | smallest overlap eigenvalue | 0.000320605501701 | 0.000320605501606 | 2.97e-10 | 1e-08 | pyscf | yes |  |
| i_benzene_def2-svp | occupied orbital energies alpha (max over 21, worst #6) | -1.13828380448 | -1.13828380128 | 3.20e-09 | 1e-06 | pyscf | yes |  |
| i_benzene_def2-svp | LUMO alpha | 0.132944691301 | 0.132944693013 | 1.71e-09 | 1e-06 | pyscf | yes |  |
| i_benzene_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_benzene_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_benzene_def2-svp | dipole component (au) (max over 3, worst #1) | 1.60547131145e-11 | -6.05457011145e-14 | 1.61e-11 | 1e-06 | pyscf | yes |  |
| i_benzene_def2-svp | Mulliken charge (max over 12, worst #3) | -0.0402864013881 | -0.040286404188 | 2.80e-09 | 1e-06 | pyscf | yes |  |
| i_benzene_def2-svp | RI error E(RI)-E(exact) | 0.000115763420865 | 0.000115763367091 | 5.38e-11 | 1e-07 | pyscf | yes | DUSK exact from r_benzene_def2-svp |
| i_benzene_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -230.535510295 | -230.535510295 | 2.79e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_benzene_def2-svp | energy | -230.535510295 | -230.535510294 | 1.10e-09 | 1e-06 | ORCA | yes |  |
| i_benzene_def2-svp | HOMO alpha | -0.337058240488 | -0.337058 | 2.40e-07 | 1e-05 | ORCA | yes |  |
| i_benzene_def2-svp | LUMO alpha | 0.132944691301 | 0.132945 | 3.09e-07 | 1e-05 | ORCA | yes |  |
| i_benzene_def2-svp | dipole component (au) (max over 3, worst #1) | 1.60547131145e-11 | 0 | 1.61e-11 | 1e-04 | ORCA | yes |  |
| i_benzene_def2-svp | Mulliken charge (max over 12, worst #3) | -0.0402864013881 | -0.040287 | 5.99e-07 | 1e-05 | ORCA | yes |  |
| i_alanine_def2-svp | energy | -321.566638332 | -321.566638332 | 2.31e-11 | 1e-07 | pyscf | yes |  |
| i_alanine_def2-svp | E nuclear | 249.688006758 | 249.688006766 | 8.02e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| i_alanine_def2-svp | E one-electron | -934.861812343 | -934.861812322 | 2.09e-08 | 1e-07 | pyscf | yes |  |
| i_alanine_def2-svp | E two-electron (coulomb+exchange) | 363.607167254 | 363.607167225 | 2.89e-08 | 1e-07 | pyscf | yes |  |
| i_alanine_def2-svp | nbf | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_alanine_def2-svp | nmo | 119 | 119 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_alanine_def2-svp | smallest overlap eigenvalue | 0.0019351315581 | 0.00193513155765 | 2.30e-10 | 1e-08 | pyscf | yes |  |
| i_alanine_def2-svp | occupied orbital energies alpha (max over 24, worst #0) | -20.4475613193 | -20.4475613675 | 4.82e-08 | 1e-06 | pyscf | yes |  |
| i_alanine_def2-svp | LUMO alpha | 0.0894933570742 | 0.0894933585096 | 1.44e-09 | 1e-06 | pyscf | yes |  |
| i_alanine_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_alanine_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_alanine_def2-svp | dipole component (au) (max over 3, worst #1) | 0.107143103101 | 0.107143035802 | 6.73e-08 | 1e-06 | pyscf | yes |  |
| i_alanine_def2-svp | Mulliken charge (max over 13, worst #2) | 0.457861308115 | 0.457861358101 | 5.00e-08 | 1e-06 | pyscf | yes |  |
| i_alanine_def2-svp | RI error E(RI)-E(exact) | 0.000246085909339 | 0.000246085916046 | 6.71e-12 | 1e-07 | pyscf | yes | DUSK exact from d_alanine_def2-svp |
| i_alanine_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -321.566638332 | -321.566638332 | 2.05e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_hi_def2-svp | energy | -297.231517985 | -297.231517985 | 1.14e-13 | 1e-07 | pyscf | yes |  |
| i_hi_def2-svp | E nuclear | 8.22214435834 | 8.22214435861 | 2.64e-10 | 1e-09 | pyscf | yes |  |
| i_hi_def2-svp | E one-electron | -534.511621717 | -534.511621706 | 1.15e-08 | 1e-07 | pyscf | yes |  |
| i_hi_def2-svp | E two-electron (coulomb+exchange) | 229.057959374 | 229.057959362 | 1.17e-08 | 1e-07 | pyscf | yes |  |
| i_hi_def2-svp | nbf | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_hi_def2-svp | nmo | 31 | 31 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_hi_def2-svp | smallest overlap eigenvalue | 0.042917981831 | 0.0429179818286 | 5.48e-11 | 1e-08 | pyscf | yes |  |
| i_hi_def2-svp | occupied orbital energies alpha (max over 13, worst #10) | -0.531152129957 | -0.531152131873 | 1.92e-09 | 1e-06 | pyscf | yes |  |
| i_hi_def2-svp | LUMO alpha | 0.0992227075975 | 0.0992227059964 | 1.60e-09 | 1e-06 | pyscf | yes |  |
| i_hi_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_hi_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_hi_def2-svp | dipole component (au) (max over 3, worst #2) | -0.26313610785 | -0.263136066932 | 4.09e-08 | 1e-06 | pyscf | yes |  |
| i_hi_def2-svp | Mulliken charge (max over 2, worst #1) | -0.0664970224599 | -0.0664970134451 | 9.01e-09 | 1e-06 | pyscf | yes |  |
| i_hi_def2-svp | RI error E(RI)-E(exact) | 1.36786717917e-05 | 1.36786715075e-05 | 2.84e-13 | 1e-07 | pyscf | yes | DUSK exact from e_hi_def2-svp |
| i_hi_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -297.231517985 | -297.231517985 | 1.14e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_hi_def2-svp | energy | -297.231517985 | -297.231517984 | 2.28e-10 | 1e-06 | ORCA | yes |  |
| i_hi_def2-svp | HOMO alpha | -0.384221638367 | -0.384222 | 3.62e-07 | 1e-05 | ORCA | yes |  |
| i_hi_def2-svp | LUMO alpha | 0.0992227075975 | 0.099223 | 2.92e-07 | 1e-05 | ORCA | yes |  |
| i_hi_def2-svp | dipole component (au) (max over 3, worst #2) | -0.26313610785 | -0.263136823 | 7.15e-07 | 1e-04 | ORCA | yes |  |
| i_hi_def2-svp | Mulliken charge (max over 2, worst #0) | 0.0664970224599 | 0.066497 | 2.25e-08 | 1e-05 | ORCA | yes |  |
| i_agh_def2-tzvp | energy | -146.658247562 | -146.658247562 | 2.39e-12 | 1e-07 | pyscf | yes |  |
| i_agh_def2-tzvp | E nuclear | 6.21407107983 | 6.21407108002 | 2.00e-10 | 1e-09 | pyscf | yes |  |
| i_agh_def2-tzvp | E one-electron | -274.305891858 | -274.305891696 | 1.62e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| i_agh_def2-tzvp | E two-electron (coulomb+exchange) | 121.433573217 | 121.433573054 | 1.63e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| i_agh_def2-tzvp | nbf | 46 | 46 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_agh_def2-tzvp | nmo | 46 | 46 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_agh_def2-tzvp | smallest overlap eigenvalue | 0.0213793943259 | 0.0213793943257 | 6.02e-12 | 1e-08 | pyscf | yes |  |
| i_agh_def2-tzvp | occupied orbital energies alpha (max over 10, worst #5) | -0.525455309186 | -0.525455327541 | 1.84e-08 | 1e-06 | pyscf | yes |  |
| i_agh_def2-tzvp | LUMO alpha | 0.0103747145187 | 0.0103747076372 | 6.88e-09 | 1e-06 | pyscf | yes |  |
| i_agh_def2-tzvp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_agh_def2-tzvp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_agh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.66679513322 | -1.66679519123 | 5.80e-08 | 1e-06 | pyscf | yes |  |
| i_agh_def2-tzvp | Mulliken charge (max over 2, worst #1) | -0.207952128882 | -0.207952164642 | 3.58e-08 | 1e-06 | pyscf | yes |  |
| i_agh_def2-tzvp | RI error E(RI)-E(exact) | 1.55558606991e-05 | 1.55558633992e-05 | 2.70e-12 | 1e-07 | pyscf | yes | DUSK exact from e_agh_def2-tzvp |
| i_agh_def2-tzvp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -146.658247562 | -146.658247562 | 0.00e+00 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_agh_def2-tzvp | energy | -146.658247562 | -146.658247566 | 4.72e-09 | 1e-06 | ORCA | yes |  |
| i_agh_def2-tzvp | HOMO alpha | -0.325841188846 | -0.325841 | 1.89e-07 | 1e-05 | ORCA | yes |  |
| i_agh_def2-tzvp | LUMO alpha | 0.0103747145187 | 0.010375 | 2.85e-07 | 1e-05 | ORCA | yes |  |
| i_agh_def2-tzvp | dipole component (au) (max over 3, worst #2) | -1.66679513322 | -1.666794971 | 1.62e-07 | 1e-04 | ORCA | yes |  |
| i_agh_def2-tzvp | Mulliken charge (max over 2, worst #0) | 0.207952128882 | 0.207952 | 1.29e-07 | 1e-05 | ORCA | yes |  |
| i_xef2_def2-svp | energy | -526.81603105 | -526.816031048 | 2.74e-09 | 1e-07 | pyscf | yes |  |
| i_xef2_def2-svp | E nuclear | 136.108554246 | 136.10855425 | 4.37e-09 | 1e-09 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_xef2_def2-svp | E one-electron | -1120.22778325 | -1120.2277838 | 5.57e-07 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_xef2_def2-svp | E two-electron (coulomb+exchange) | 457.303197952 | 457.303198507 | 5.55e-07 | 1e-07 | pyscf | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_xef2_def2-svp | nbf | 78 | 78 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_xef2_def2-svp | nmo | 78 | 78 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_xef2_def2-svp | smallest overlap eigenvalue | 0.00578689875125 | 0.00578689875125 | 1.32e-12 | 1e-08 | pyscf | yes |  |
| i_xef2_def2-svp | occupied orbital energies alpha (max over 22, worst #1) | -26.2586515181 | -26.2586511986 | 3.20e-07 | 1e-06 | pyscf | yes |  |
| i_xef2_def2-svp | LUMO alpha | 0.0470135133167 | 0.0470134855789 | 2.77e-08 | 1e-06 | pyscf | yes |  |
| i_xef2_def2-svp | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_xef2_def2-svp | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_xef2_def2-svp | dipole component (au) (max over 3, worst #2) | 2.83861822936e-11 | -2.19547833803e-14 | 2.84e-11 | 1e-06 | pyscf | yes |  |
| i_xef2_def2-svp | Mulliken charge (max over 3, worst #0) | 1.02405118468 | 1.02405143371 | 2.49e-07 | 1e-06 | pyscf | yes |  |
| i_xef2_def2-svp | RI error E(RI)-E(exact) | 0.000328454825876 | 0.000328454868168 | 4.23e-11 | 1e-07 | pyscf | yes | DUSK exact from e_xef2_def2-svp |
| i_xef2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -526.816031048 | -526.816031048 | 1.71e-12 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_o2_def2-svp | energy | -149.490224461 | -149.490224461 | 7.19e-12 | 1e-07 | pyscf | yes |  |
| i_o2_def2-svp | energy [stability_check=true] | -149.490224461 | -149.490224461 | 7.19e-12 | 1e-07 | pyscf | yes |  |
| i_o2_def2-svp | E nuclear | 28.0498107485 | 28.0498107494 | 9.01e-10 | 1e-09 | pyscf | yes |  |
| i_o2_def2-svp | E one-electron | -261.328426707 | -261.328426719 | 1.12e-08 | 1e-07 | pyscf | yes |  |
| i_o2_def2-svp | E two-electron (coulomb+exchange) | 83.7883914977 | 83.788391508 | 1.03e-08 | 1e-07 | pyscf | yes |  |
| i_o2_def2-svp | nbf | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_o2_def2-svp | nmo | 28 | 28 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_o2_def2-svp | smallest overlap eigenvalue | 0.0150383066196 | 0.0150383066173 | 1.54e-10 | 1e-08 | pyscf | yes |  |
| i_o2_def2-svp | occupied orbital energies alpha (max over 9, worst #4) | -0.846272705606 | -0.846272707661 | 2.05e-09 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | LUMO alpha | 0.443108734049 | 0.443108733944 | 1.05e-10 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | occupied orbital energies beta (max over 7, worst #2) | -1.57494728006 | -1.5749472831 | 3.03e-09 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | LUMO beta | 0.108248673161 | 0.108248674043 | 8.82e-10 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | <S^2> | 2.03383415734 | 2.03383415773 | 3.86e-10 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | dipole component (au) (max over 3, worst #2) | -3.37507799486e-14 | -5.83209695815e-14 | 2.46e-14 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | Mulliken charge (max over 2, worst #1) | -1.12659881424e-13 | 3.64153152077e-14 | 1.49e-13 | 1e-06 | pyscf | yes |  |
| i_o2_def2-svp | RI error E(RI)-E(exact) | 0.000196729594364 | 0.000196729594762 | 3.98e-13 | 1e-07 | pyscf | yes | DUSK exact from u_o2_def2-svp |
| i_o2_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -149.490224461 | -149.490224461 | 5.68e-14 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_o2_def2-svp | energy | -149.490224461 | -149.49022446 | 1.39e-09 | 1e-06 | ORCA | yes |  |
| i_o2_def2-svp | <S^2> | 2.03383415734 | 2.033834 | 1.57e-07 | 1e-04 | ORCA | yes |  |
| i_o2_def2-svp | HOMO alpha | -0.558303641038 | -0.558304 | 3.59e-07 | 1e-05 | ORCA | yes |  |
| i_o2_def2-svp | LUMO alpha | 0.443108734049 | 0.443109 | 2.66e-07 | 1e-05 | ORCA | yes |  |
| i_o2_def2-svp | HOMO beta | -0.57979012161 | -0.57979 | 1.22e-07 | 1e-05 | ORCA | yes |  |
| i_o2_def2-svp | LUMO beta | 0.108248673161 | 0.108249 | 3.27e-07 | 1e-05 | ORCA | yes |  |
| i_o2_def2-svp | dipole component (au) (max over 3, worst #2) | -3.37507799486e-14 | -0 | 3.38e-14 | 1e-04 | ORCA | yes |  |
| i_o2_def2-svp | Mulliken charge (max over 2, worst #1) | -1.12659881424e-13 | 0 | 1.13e-13 | 1e-05 | ORCA | yes |  |
| i_ch3_def2-svp | energy | -39.5288736936 | -39.5288736936 | 4.69e-13 | 1e-07 | pyscf | yes |  |
| i_ch3_def2-svp | energy [stability_check=true] | -39.5288736936 | -39.5288736936 | 4.69e-13 | 1e-07 | pyscf | yes |  |
| i_ch3_def2-svp | E nuclear | 9.67725107164 | 9.67725107195 | 3.11e-10 | 1e-09 | pyscf | yes |  |
| i_ch3_def2-svp | E one-electron | -71.5079459519 | -71.5079459482 | 3.75e-09 | 1e-07 | pyscf | yes |  |
| i_ch3_def2-svp | E two-electron (coulomb+exchange) | 22.3018211867 | 22.3018211826 | 4.06e-09 | 1e-07 | pyscf | yes |  |
| i_ch3_def2-svp | nbf | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_ch3_def2-svp | nmo | 29 | 29 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_ch3_def2-svp | smallest overlap eigenvalue | 0.0220388624057 | 0.0220388624038 | 8.91e-11 | 1e-08 | pyscf | yes |  |
| i_ch3_def2-svp | <S^2> | 0.75 | 0.75 | 5.33e-15 | 1e-10 | pyscf | yes |  |
| i_ch3_def2-svp | <S^2> exact S(S+1) | 0.75 | 0.75 | 5.33e-15 | 1e-10 | exact | yes |  |
| i_ch3_def2-svp | dipole component (au) (max over 3, worst #0) | -6.11830093256e-08 | -6.11824262781e-08 | 5.83e-13 | 1e-06 | pyscf | yes |  |
| i_ch3_def2-svp | Mulliken charge (max over 4, worst #0) | -0.207900241191 | -0.207900266528 | 2.53e-08 | 1e-06 | pyscf | yes |  |
| i_ch3_def2-svp | RI error E(RI)-E(exact) | 4.56817325301e-06 | 4.56817306116e-06 | 1.92e-13 | 1e-07 | pyscf | yes | DUSK exact from d_ch3_def2-svp |
| i_ch3_def2-svp | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -39.5288736936 | -39.5288736936 | 7.25e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| i_nh4p_cc-pvdz | energy | -56.5442230259 | -56.5442230259 | 3.50e-12 | 1e-07 | pyscf | yes |  |
| i_nh4p_cc-pvdz | E nuclear | 16.2259076583 | 16.2259076588 | 5.21e-10 | 1e-09 | pyscf | yes |  |
| i_nh4p_cc-pvdz | E one-electron | -104.59627108 | -104.596271292 | 2.12e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| i_nh4p_cc-pvdz | E two-electron (coulomb+exchange) | 31.826140396 | 31.826140607 | 2.11e-07 | 1e-07 | pyscf | **NO** | convergence of the tight preset; both-converged follow-up agrees |
| i_nh4p_cc-pvdz | nbf | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_nh4p_cc-pvdz | nmo | 34 | 34 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| i_nh4p_cc-pvdz | smallest overlap eigenvalue | 0.0151767702303 | 0.0282222365937 | 4.62e-01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| i_nh4p_cc-pvdz | occupied orbital energies alpha (max over 5, worst #0) | -15.9522996925 | -15.9522997051 | 1.26e-08 | 1e-06 | pyscf | yes |  |
| i_nh4p_cc-pvdz | LUMO alpha | -0.0906197272692 | -0.0906197342786 | 7.01e-09 | 1e-06 | pyscf | yes |  |
| i_nh4p_cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| i_nh4p_cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| i_nh4p_cc-pvdz | dipole component (au) (max over 3, worst #0) | 0.188972612463 | 0.188972612456 | 6.07e-12 | 1e-06 | pyscf | yes |  |
| i_nh4p_cc-pvdz | Mulliken charge (max over 5, worst #0) | 0.0805570781188 | 0.0805569992652 | 7.89e-08 | 1e-06 | pyscf | yes |  |
| i_nh4p_cc-pvdz | basis data: pyscf built-in vs DUSK .gbs (energy) (not counted) | -56.5442230259 | -56.5442230259 | 2.98e-13 | 1e-08 | pyscf/pyscf | yes | diagnostic: both columns pyscf; DUSK column = pyscf with DUSK's .gbs |
| l_benzene_aug-cc-pvdz | energy | -230.727978898 | -230.727978899 | 3.62e-10 | 1e-08 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| l_benzene_aug-cc-pvdz | E one-electron | -712.705635769 | -712.705635771 | 1.86e-09 | 1e-07 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | E two-electron (coulomb+exchange) | 278.753296784 | 278.753296779 | 5.03e-09 | 1e-07 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | nbf | 192 | 192 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | nmo | 192 | 192 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | smallest overlap eigenvalue | 2.40077549661e-06 | 2.40077549582e-06 | 3.29e-10 | 1e-08 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | occupied orbital energies alpha (max over 21, worst #3) | -11.2418364448 | -11.2418364432 | 1.61e-09 | 1e-06 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | LUMO alpha | 0.0359893440804 | 0.0359893444474 | 3.67e-10 | 1e-06 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| l_benzene_aug-cc-pvdz | dipole component (au) (max over 3, worst #1) | -1.75397474322e-11 | -4.78225857352e-14 | 1.75e-11 | 1e-06 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz | Mulliken charge (max over 12, worst #0) | 0.435202215306 | 0.435202024488 | 1.91e-07 | 1e-06 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz_ld | pyscf converged (not counted) |  |  |  | 0e+00 | pyscf | **NO** | pyscf not converged |
| l_benzene_aug-cc-pvdz_ld | energy | -230.725741988 | -230.72574128 | 7.08e-07 | 1e-08 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | E nuclear | 203.224360087 | 203.224360094 | 6.53e-09 | 1e-09 | pyscf | **NO** | bohr constant (CODATA 2018 vs pyscf); bohr-input follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | E one-electron | -712.693927844 | -712.696533143 | 2.61e-03 | 1e-07 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | E two-electron (coulomb+exchange) | 278.743825769 | 278.746431768 | 2.61e-03 | 1e-07 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | nbf | 192 | 192 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz_ld | nmo | 170 | 170 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz_ld | smallest overlap eigenvalue | 0.001481413165 | 2.40077549582e-06 | 6.16e+02 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| l_benzene_aug-cc-pvdz_ld | occupied orbital energies alpha (max over 21, worst #1) | -11.2438278164 | -11.2440980783 | 2.70e-04 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | LUMO alpha | 0.0411655448976 | 0.0411565304574 | 9.01e-06 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| l_benzene_aug-cc-pvdz_ld | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| l_benzene_aug-cc-pvdz_ld | dipole component (au) (max over 3, worst #0) | 6.39488462184e-14 | 0.000141583042741 | 1.42e-04 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_benzene_aug-cc-pvdz_ld | Mulliken charge (max over 12, worst #5) | -0.0530046719055 | -0.0536180923531 | 6.13e-04 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | pyscf converged (not counted) |  |  |  | 0e+00 | pyscf | **NO** | pyscf not converged |
| l_h2o_def2-qzvp_ld | energy | -75.6486245571 | -75.6115273934 | 3.71e-02 | 1e-08 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | E nuclear | 9.18919322901 | 9.18919322931 | 2.95e-10 | 1e-09 | pyscf | yes |  |
| l_h2o_def2-qzvp_ld | E one-electron | -122.561972631 | -123.419412464 | 8.57e-01 | 1e-07 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | E two-electron (coulomb+exchange) | 37.724154845 | 38.6186918412 | 8.95e-01 | 1e-07 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | nbf | 117 | 117 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_h2o_def2-qzvp_ld | nmo | 109 | 109 | 0.00e+00 | 0e+00 | pyscf | yes |  |
| l_h2o_def2-qzvp_ld | smallest overlap eigenvalue | 0.0111067785112 | 0.000309556484463 | 3.49e+01 | 1e-08 | pyscf | **NO** | cc-pVXZ contraction form of DUSK's file; same span, follow-up vs pyscf+DUSK .gbs agrees |
| l_h2o_def2-qzvp_ld | occupied orbital energies alpha (max over 5, worst #0) | -20.3885939808 | -20.7853847164 | 3.97e-01 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | LUMO alpha | 0.110910558412 | 0.0891824886697 | 2.17e-02 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | <S^2> | 0 | 0 | 0.00e+00 | 1e-10 | pyscf | yes |  |
| l_h2o_def2-qzvp_ld | <S^2> exact S(S+1) | 0 | 0 | 0.00e+00 | 1e-10 | exact | yes |  |
| l_h2o_def2-qzvp_ld | dipole component (au) (max over 3, worst #1) | 8.881784197e-16 | 0.179427233712 | 1.79e-01 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| l_h2o_def2-qzvp_ld | Mulliken charge (max over 3, worst #0) | 0.0211135066074 | -0.0408603359984 | 6.20e-02 | 1e-06 | pyscf | **NO** | pyscf remove_linear_dep_ unconverged; own canonical-orth follow-up agrees |
| alanine def2-svp | energy direct vs stored (DUSK vs DUSK) (not counted) | -321.566884417 | -321.566884417 | 2.10e-12 | 1e-08 | DUSK | yes |  |
| r_alanine_cc-pvdz | E nuclear, geometry in bohr with pyscf's bohr constant | 249.688006766 | 249.688006766 | 4.38e-12 | 1e-09 | pyscf follow-up | yes |  |
| r_alanine_cc-pvdz | energy, geometry in bohr with pyscf's bohr constant | -321.83644302 | -321.83644302 | 6.93e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_benzene_def2-svp | E nuclear, geometry in bohr with pyscf's bohr constant | 203.224360094 | 203.224360094 | 1.01e-11 | 1e-09 | pyscf follow-up | yes |  |
| r_benzene_def2-svp | energy, geometry in bohr with pyscf's bohr constant | -230.535626059 | -230.535626059 | 5.86e-11 | 1e-08 | pyscf follow-up | yes |  |
| e_xef2_def2-svp | E nuclear, geometry in bohr with pyscf's bohr constant | 136.10855425 | 136.10855425 | 4.63e-12 | 1e-09 | pyscf follow-up | yes |  |
| e_xef2_def2-svp | energy, geometry in bohr with pyscf's bohr constant | -526.816359505 | -526.816359502 | 2.71e-09 | 1e-07 | pyscf follow-up | yes |  |
| e_i2_def2-svp | E nuclear, geometry in bohr with pyscf's bohr constant | 124.05692304 | 124.05692304 | 1.12e-11 | 1e-09 | pyscf follow-up | yes |  |
| e_i2_def2-svp | energy, geometry in bohr with pyscf's bohr constant | -593.316181879 | -593.316181879 | 3.22e-11 | 1e-07 | pyscf follow-up | yes |  |
| r_h2o_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0175878796234 | 0.0175878796228 | 3.37e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_h2o_cc-pvdz | energy vs pyscf with DUSK's .gbs | -76.0267679974 | -76.0267679974 | 1.95e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_h2o_cc-pvtz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00257759312124 | 0.00257759312106 | 7.17e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_h2o_cc-pvtz | energy vs pyscf with DUSK's .gbs | -76.0570982357 | -76.0570982357 | 1.99e-13 | 1e-08 | pyscf follow-up | yes |  |
| r_ch4_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0121385354837 | 0.0121385354831 | 5.21e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_ch4_cc-pvdz | energy vs pyscf with DUSK's .gbs | -40.1971894632 | -40.1971894632 | 3.69e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_n2_cc-pvtz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00124307416214 | 0.00124307416198 | 1.32e-10 | 1e-08 | pyscf follow-up | yes |  |
| r_n2_cc-pvtz | energy vs pyscf with DUSK's .gbs | -108.983411524 | -108.983411524 | 7.15e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_nh4p_cc-pvtz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00136722011659 | 0.00136722011648 | 7.58e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_nh4p_cc-pvtz | energy vs pyscf with DUSK's .gbs | -56.562956501 | -56.562956501 | 2.16e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_benzene_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.000329648610028 | 0.000329648609941 | 2.62e-10 | 1e-08 | pyscf follow-up | yes |  |
| r_benzene_cc-pvdz | energy vs pyscf with DUSK's .gbs | -230.721903099 | -230.721903099 | 2.19e-10 | 1e-08 | pyscf follow-up | yes |  |
| r_alanine_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00231102052409 | 0.00231102052373 | 1.53e-10 | 1e-08 | pyscf follow-up | yes |  |
| r_alanine_cc-pvdz | energy vs pyscf with DUSK's .gbs | -321.83644302 | -321.83644302 | 1.02e-12 | 1e-08 | pyscf follow-up | yes |  |
| u_o2_cc-pvtz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0038794473237 | 0.00387944732331 | 1.00e-10 | 1e-08 | pyscf follow-up | yes |  |
| u_o2_cc-pvtz | energy vs pyscf with DUSK's .gbs | -149.675186262 | -149.675186262 | 5.74e-12 | 1e-08 | pyscf follow-up | yes |  |
| u_no_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00973361089976 | 0.00973361089916 | 6.15e-11 | 1e-08 | pyscf follow-up | yes |  |
| u_no_cc-pvdz | energy vs pyscf with DUSK's .gbs | -129.260391626 | -129.260391626 | 2.13e-12 | 1e-08 | pyscf follow-up | yes |  |
| u_n2str_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0259527321942 | 0.0259527321925 | 6.62e-11 | 1e-08 | pyscf follow-up | yes |  |
| u_n2str_cc-pvdz | energy vs pyscf with DUSK's .gbs | -108.769405741 | -108.769405741 | 1.89e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_n2str_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0259527321942 | 0.0259527321925 | 6.62e-11 | 1e-08 | pyscf follow-up | yes |  |
| r_n2str_cc-pvdz | energy vs pyscf with DUSK's .gbs | -108.46862142 | -108.46862142 | 1.56e-11 | 1e-08 | pyscf follow-up | yes |  |
| o_no_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.00973361089976 | 0.00973361089916 | 6.15e-11 | 1e-08 | pyscf follow-up | yes |  |
| o_no_cc-pvdz | energy vs pyscf with DUSK's .gbs | -129.253641192 | -129.253641192 | 1.36e-12 | 1e-08 | pyscf follow-up | yes |  |
| i_nh4p_cc-pvdz | smallest overlap eigenvalue vs pyscf with DUSK's .gbs | 0.0151767702303 | 0.0151767702301 | 1.24e-11 | 1e-08 | pyscf follow-up | yes |  |
| i_nh4p_cc-pvdz | energy vs pyscf with DUSK's .gbs | -56.5442230259 | -56.5442230259 | 3.20e-12 | 1e-08 | pyscf follow-up | yes |  |
| r_nh4p_def2-svp | E one-electron, both converged to ~1e-11 | -104.516065316 | -104.516065317 | 1.02e-09 | 1e-07 | pyscf follow-up | yes |  |
| r_nh4p_def2-svp | E two-electron, both converged to ~1e-11 | 31.7921547593 | 31.7921547598 | 5.00e-10 | 1e-07 | pyscf follow-up | yes |  |
| r_nh4p_def2-svp | Mulliken charge, both converged to ~1e-11 (max over 5, worst #0) | -0.00643907044018 | -0.0064390703436 | 9.66e-11 | 1e-06 | pyscf follow-up | yes |  |
| e_agh_def2-tzvp | E one-electron, both converged to ~1e-11 | -274.305876359 | -274.305876359 | 2.83e-10 | 1e-07 | pyscf follow-up | yes |  |
| e_agh_def2-tzvp | E two-electron, both converged to ~1e-11 | 121.433542162 | 121.433542162 | 8.55e-11 | 1e-07 | pyscf follow-up | yes |  |
| e_agh_def2-tzvp | Mulliken charge, both converged to ~1e-11 (max over 2, worst #1) | -0.208057172457 | -0.20805717247 | 1.34e-11 | 1e-06 | pyscf follow-up | yes |  |
| e_xef2_def2-svp | E one-electron, both converged to ~1e-11 | -1120.22747612 | -1120.22747664 | 5.24e-07 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-svp | E two-electron, both converged to ~1e-11 | 457.302562367 | 457.302562889 | 5.22e-07 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-svp | Mulliken charge, both converged to ~1e-11 (max over 3, worst #0) | 1.02407827345 | 1.02407852327 | 2.50e-07 | 1e-06 | pyscf follow-up | yes |  |
| e_xef2_def2-tzvp | E one-electron, both converged to ~1e-11 | -1120.38714865 | -1120.38715832 | 9.67e-06 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | E two-electron, both converged to ~1e-11 | 457.206155559 | 457.206163571 | 8.01e-06 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| e_xef2_def2-tzvp | Mulliken charge, both converged to ~1e-11 (max over 3, worst #0) | 1.02540644603 | 1.02540517988 | 1.27e-06 | 1e-06 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_agh_def2-tzvp | E one-electron, both converged to ~1e-11 | -274.305891694 | -274.305891694 | 3.62e-10 | 1e-07 | pyscf follow-up | yes |  |
| i_agh_def2-tzvp | E two-electron, both converged to ~1e-11 | 121.433573052 | 121.433573052 | 1.65e-10 | 1e-07 | pyscf follow-up | yes |  |
| i_agh_def2-tzvp | Mulliken charge, both converged to ~1e-11 (max over 2, worst #0) | 0.207952164488 | 0.207952164486 | 2.05e-12 | 1e-06 | pyscf follow-up | yes |  |
| i_xef2_def2-svp | E one-electron, both converged to ~1e-11 | -1120.22778328 | -1120.2277838 | 5.24e-07 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_xef2_def2-svp | E two-electron, both converged to ~1e-11 | 457.303197984 | 457.303198507 | 5.22e-07 | 1e-07 | pyscf follow-up | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| i_xef2_def2-svp | Mulliken charge, both converged to ~1e-11 (max over 3, worst #0) | 1.02405118401 | 1.02405143365 | 2.50e-07 | 1e-06 | pyscf follow-up | yes |  |
| i_nh4p_cc-pvdz | E one-electron, both converged to ~1e-11 | -104.596271291 | -104.596271291 | 8.81e-10 | 1e-07 | pyscf follow-up | yes |  |
| i_nh4p_cc-pvdz | E two-electron, both converged to ~1e-11 | 31.8261406063 | 31.8261406066 | 3.56e-10 | 1e-07 | pyscf follow-up | yes |  |
| i_nh4p_cc-pvdz | Mulliken charge, both converged to ~1e-11 (max over 5, worst #0) | 0.0805569993621 | 0.0805569994568 | 9.47e-11 | 1e-06 | pyscf follow-up | yes |  |
| r_h2o_def2-tzvp | E one-electron, both converged to ~1e-11 | -123.069408905 | -123.069408905 | 5.63e-10 | 1e-07 | pyscf follow-up | yes |  |
| r_h2o_def2-tzvp | E two-electron, both converged to ~1e-11 | 37.8212494897 | 37.82124949 | 2.65e-10 | 1e-07 | pyscf follow-up | yes |  |
| r_h2o_def2-tzvp | Mulliken charge, both converged to ~1e-11 (max over 3, worst #0) | -0.686516934563 | -0.686516934639 | 7.59e-11 | 1e-06 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | energy vs own canonical-orthogonalisation SCF on pyscf integrals | -230.725741988 | -230.725741988 | 6.04e-11 | 1e-08 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | E one-electron (same) | -712.693927844 | -712.693927823 | 2.08e-08 | 1e-07 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | nmo (same) | 170 | 170 | 0.00e+00 | 0e+00 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | smallest kept overlap eigenvalue (same) | 0.001481413165 | 0.00148141316474 | 1.74e-10 | 1e-08 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | occupied orbital energies (same) (max over 21, worst #6) | -1.15120930261 | -1.15120929724 | 5.37e-09 | 1e-06 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | LUMO (same) | 0.0411655448976 | 0.0411655451195 | 2.22e-10 | 1e-06 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | dipole component (same) (max over 3, worst #1) | 7.46069872548e-14 | -7.22872282866e-14 | 1.47e-13 | 1e-06 | pyscf follow-up | yes |  |
| l_benzene_aug-cc-pvdz_ld | Mulliken charge (same) (max over 12, worst #5) | -0.0530046719055 | -0.053004678731 | 6.83e-09 | 1e-06 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | energy vs own canonical-orthogonalisation SCF on pyscf integrals | -75.6486245571 | -75.6486245572 | 7.04e-11 | 1e-08 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | E one-electron (same) | -122.561972631 | -122.561972569 | 6.26e-08 | 1e-07 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | nmo (same) | 109 | 109 | 0.00e+00 | 0e+00 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | smallest kept overlap eigenvalue (same) | 0.0111067785112 | 0.0111067785092 | 1.82e-10 | 1e-08 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | occupied orbital energies (same) (max over 5, worst #0) | -20.3885939808 | -20.3885939584 | 2.24e-08 | 1e-06 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | LUMO (same) | 0.110910558412 | 0.110910556872 | 1.54e-09 | 1e-06 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | dipole component (same) (max over 3, worst #2) | -0.791900061497 | -0.791900165721 | 1.04e-07 | 1e-06 | pyscf follow-up | yes |  |
| l_h2o_def2-qzvp_ld | Mulliken charge (same) (max over 3, worst #0) | 0.0211135066074 | 0.0211134842926 | 2.23e-08 | 1e-06 | pyscf follow-up | yes |  |
| r_n2str_cc-pvdz | energy with stability_check=true (pyscf: stability-followed) | -108.46862142 | -108.46862142 | 1.57e-11 | 1e-08 | pyscf follow-up | yes |  |
| x_xp_full | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.072438845 | -527.072440495 | 1.65e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_xp_nof_F | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.071316767 | -527.071318393 | 1.63e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_xp_nof_Xe | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.057918788 | -527.057920488 | 1.70e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_xp_nod_F | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.052547917 | -527.052549504 | 1.59e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_r2.3 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.000721986 | -527.00072284 | 8.54e-07 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_r3.0 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -526.815138 | -526.815138022 | 2.21e-08 | 1e-07 | pyscf probe | yes |  |
| x_xefp | XeF2 probe energy (DUSK basis+ECP data on both sides) | -427.267365005 | -427.267365005 | 8.64e-12 | 1e-07 | pyscf probe | yes |  |
| x_d-0.02 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.071536855 | -527.071538382 | 1.53e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_d-0.01 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.072018809 | -527.072020397 | 1.59e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_d+0.01 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.072793651 | -527.072795379 | 1.73e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_d+0.02 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.073079762 | -527.073081567 | 1.81e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_rot0 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.072438845 | -527.072440495 | 1.65e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |
| x_rot1 | XeF2 probe energy (DUSK basis+ECP data on both sides) | -527.072438845 | -527.072440495 | 1.65e-06 | 1e-07 | pyscf probe | **NO** | XeF2 ECP: remains vs pyscf; ORCA agrees with DUSK (2.4e-8) |

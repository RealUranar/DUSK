# Literature review for a CPU Gaussian-basis SCF library (HF/KS, quantum crystallography)

Scope: C++ library, OpenMP + MKL, 10-500 atoms, wavefunctions for HAR and XCW fitting (lambda * chi^2 added to the Fock matrix, lambda scanned).
Conventions: "(in Zotero)" = found in the user's library (read-only search). "(unverified)" = could not be checked against a primary source; treat as a lead, not a fact. References are numbered [n] and listed at the end with DOIs that were checked against Crossref or a publisher/preprint page. Verdicts: NOW / LATER / SKIP.

Source limits: paywalled full texts (most JCP/JCTC papers) were not readable; for those I used abstracts, so iteration counts and error numbers are given only where an abstract or a manual states them. Where I have no number I say so.

---

## 1. SCF convergence

**Established**
- CDIIS (Pulay 1980/82 [1,2]): commutator error FDS-SDF, extrapolate Fock matrices. Default in PySCF, Psi4, Q-Chem, ORCA.
- EDIIS (Kudin-Scuseria-Cances 2002 [3]) and ADIIS (Hu-Yang 2010 [4]): minimise an energy model over density-matrix interpolation, used far from convergence, blended with CDIIS near convergence. Garza-Scuseria 2012 [5] show ADIIS equals EDIIS for Hartree-Fock, could not reproduce published EDIIS failures, and recommend EDIIS+DIIS; Hu-Yang [4] claim ADIIS+DIIS is better for Kohn-Sham. The two papers disagree on KS; treat ADIIS+CDIIS as the practical choice and test it.
- KDIIS (Kollmar's DIIS variant, used in ORCA; I could not verify the original citation (unverified)) and KAIN (Harrison 2004 [6]).
- Damping and level shifting (Saunders-Hillier 1973 [7]); optimal damping algorithm ODA (Cances-Le Bris 2000 [8]); fractional occupation/smearing (Rabuck-Scuseria 1999 [9]; Cances 2001 [10]).
- Second order: approximate SOSCF (Chaban-Schmidt-Gordon 1997 [11]; Neese 2000 [12], ORCA); geometric direct minimisation GDM (Van Voorhis-Head-Gordon 2002 [13]); augmented Roothaan-Hall ARH (Host et al. 2008 [14]).
- Stability analysis (Seeger-Pople 1977 [15]; Bauernschmitt-Ahlrichs 1996 [16]): lowest eigenvalue of the orbital Hessian; follow the unstable mode.
- Linear dependence: canonical orthogonalisation with an eigenvalue cut (typically 1e-7 to 1e-8, from memory (unverified)).

**2018-2026**
- TRAH (Helmich-Paris 2021 [17]): trust-region augmented-Hessian for RHF/UHF/RKS/UKS, Hessian-vector products only, level-shifted Newton equations solved iteratively. The abstract states it can always reach tight convergence in modest iteration numbers, usually needs more iterations than DIIS/KDIIS when both converge, but total runtime stays competitive; it often finds lower-energy symmetry-broken solutions than DIIS. No iteration table was readable.
- OpenOrbitalOptimizer (Lehtola-Burns 2025 [18]): reusable C++ library with DIIS, EDIIS, ADIIS and ODA, driven by a user callback returning energy and Fock matrices. This is the closest existing design precedent: SCF accelerator separated from the integral engine.
- Pivoted-Cholesky orthogonalisation for overcomplete bases (Lehtola 2019 [19]): drop-in replacement for canonical orthogonalisation that keeps well-conditioned functions.

**Defaults of existing codes** (what I could verify)

| Code | Default accelerator and settings | Fallback |
|---|---|---|
| ORCA 6.0 manual [20] | DIIS (DIISMaxEq 5, DIISStart 0.2 Eh); SOSCF off (CNVSOSCF false, SOSCFStart 0.01); static damping DampFac 0.7 while error > 0.1 Eh; LShift 0.25 Eh; guess PModel (ORCA manual via search, not re-read); convergence "between medium and strong" (medium: TolE 1e-6, TolRMSP 1e-6, TolMaxP 1e-5, TolErr 1e-5) | AutoTRAH on: after >= 20 iterations, fit slope of log10 gradient norm over 10 iterations, switch to TRAH if slope < 1.125 |
| PySCF (hf.py source) | CDIIS space 8, start cycle 1, no damping, no level shift, conv_tol 1e-9, gradient tol sqrt(conv_tol), max_cycle 50, guess `minao`, direct_scf True with tol 1e-13, incremental Fock from dm - dm_last | `mf.newton()` for second order (co-iterative AH; I did not verify its paper) |
| Psi4 | DIIS; guess option AUTO (values AUTO, CORE, GWH, SAD, SADNO, SAP, SAPGAU, HUCKEL, READ; older manuals: SAD for RHF, GWH for ROHF/UHF; the current AUTO mapping was not retrievable) [21] | damping via guess mix; stability analysis; SOSCF (unverified in detail) |
| Q-Chem 5 | DIIS default; GDM default for ROHF; DIIS_GDM (DIIS to a loose threshold, then GDM) is the recommended fallback (Q-Chem manual) [22] | GDM |
| occ (peterspackman/occ) | README lists HF R/U/G, DFT up to meta-GGA and global hybrids, RI-JK, C++17, Eigen, libcint, libxc, LGPL-3.0; SCF defaults not stated on the README, source not read | (unverified) |

Where sources disagree: a community ORCA guide describes the default as "DIIS + SOSCF + TRAH"; the 6.0 manual lists CNVSOSCF default false. Trust the manual.

**Recommendation**
- NOW: CDIIS with error vector in the orthonormal basis (X^T(FDS-SDF)X), space 8, start when max error < 0.1-0.5; initial damping/level shift off by default but supported; convergence on orbital-gradient RMS and max plus energy change. Use ADIIS+CDIIS (or EDIIS+CDIIS) as default start phase. Reason: cheap, no extra Fock builds, covers closed-shell organics for crystallography.
- NOW: structure the accelerator like OpenOrbitalOptimizer [18]: it only sees `(orbitals) -> (energy, Fock)`. For XCW the energy passed in must include the lambda chi^2 term, otherwise EDIIS/ADIIS/ODA minimise the wrong functional.
- NOW: stability check on request (orbital Hessian lowest eigenvalue via Davidson on Hessian-vector products); level shift as fallback.
- NOW: lindep handling by canonical orthogonalisation; LATER swap to pivoted Cholesky [19] for diffuse bases and 500-atom molecules.
- LATER: TRAH [17] as an automatic fallback (after ~20 stalled iterations, as ORCA does). Requires Hessian-vector products = one J/K-type build per product, so it comes almost free once direct J/K accepts a general (non-symmetric-density) input. Skip GDM and ARH (TRAH covers them). Skip smearing initially; keep a hook for fractional occupations (needed for metal complexes and for ODA).

## 2. Initial guesses

**Established:** core Hamiltonian (poor for anything beyond first row); GWH/extended Huckel; SAD (van Lenthe 2006 [23]: spherically averaged fractional-occupation atomic densities, non-idempotent, needs purification or a first Fock build with a non-idempotent density, projected from atomic minimal or full basis); minimal-basis projection (PySCF `minao`); guess from a smaller basis (basis-set projection); SADNO (Psi4).

**2018-2026**
- SAP (Lehtola 2019 [24]): build a Fock-like matrix from superposed atomic effective potentials (kinetic + nuclear + tabulated numerical atomic potential), diagonalise once. On a 259-molecule test set (periods 1-4) SAP is best on average, extended Huckel is a good alternative with less scatter; the abstract gives no iteration counts. Gaussian-basis implementation (Lehtola-Visscher-Engel 2020 [25]) fits the atomic potential with Gaussian functions so only existing integrals (nuclear-attraction-like) are needed; Valeev and co-workers published a 2026 comment showing a "nearly trivial" modification of nuclear-attraction integrals suffices (arXiv 2603.16989, comment on [25]; not peer-review checked).
- Basis-set projection and many-body expansion (Barca et al., ChemRxiv 2024, JCTC version listed as DOI 10.1021/acs.jctc.4c01465 (unverified)): wall-time reductions up to 21.9 % (HF), 27.6 % (B3LYP), 21.6 % (MN15) including guess cost, systems up to 14,386 basis functions. Source: preprint abstract; hybrid-DFT and large systems only.
- No source I could read reports plain iteration counts per guess; Lehtola [24] quantifies guess quality as energy/density error, not iterations. I will not quote iteration savings.

**Recommendation**
- NOW: core (debug only), SAD via atomic UHF/ROHF fractional-occupation atoms (spherical average) with projection into the molecular basis, plus read-from-previous (essential for lambda scans and geometry sets: previous-lambda density is the best guess).
- NOW or early speed phase: SAP [24,25]; it needs the tabulated atomic potentials and Gaussian-fit coefficients (data tables, not code) and one-electron-type integrals only. Pick SAP over Huckel because it is parameter-free and does not need a minimal-basis for every element.
- LATER: small-basis projection (useful for 300-500 atoms, ~20 % wall time per [Barca]).
- SKIP: GWH.

## 3. Fock-matrix construction

**J/K by direct SCF**
- Integral-direct SCF (Almlof-Faegri-Korsell 1982 [26]) with Schwarz screening and incremental Fock builds on the density difference (Haser-Ahlrichs 1989 [27]): PySCF uses prescreen on Q * density-condition with direct_scf_tol 1e-13 and incremental builds. Cost: O(N^2) with screening; exchange can be O(N) for gapped systems with LinK (Ochsenfeld-White-Head-Gordon 1998 [28]).
- Typical practice: integral threshold 1e-10 to 1e-12 on the product Q_ab Q_cd |D|; reset the incremental build every ~10-15 iterations or when the density change gets small relative to the threshold, to avoid drift (practice, not from one verified source).

**RI-J / RI-JK**
- RI-J: Whitten 1973 [29], Dunlap-Connolly-Sabin 1979 [30], Vahtras-Almlof-Feyereisen 1993 [31], Eichkorn et al. 1995 [32]; multipole-accelerated RI-J (Sierka-Hogekamp-Ahlrichs 2003 [33]); J-fit sets def2/J (Weigend 2006 [34], in Zotero).
- RI-JK with a Coulomb-fit set: Weigend 2002 [35]; Weigend's JK-fit sets ("Hartree-Fock exchange fitting basis sets for H to Rn", J. Comput. Chem. 29, 167 (2008), DOI 10.1002/jcc.20702).
- Cost: naive RI-K is O(N^4) in operations but BLAS-3 friendly (Helmich-Paris et al. [36] state this scaling). occ-RI-K (Manzer-Horn-Mardirossian-Head-Gordon 2015 [37]) contracts with occupied orbitals first, ignores the virtual-space part of K (K does not need it for energy, gradient and DIIS error vector); abstract: identical accuracy to conventional RI-K, 14x faster than the conventional algorithm and 3.3x faster than RI-K for a C68H22 fragment with 4400 basis functions. A later paper quotes the operation-count ratio N(N+X)/(O(N+2X)) (secondhand, unverified).
- Local fitting and Cholesky: Cholesky decomposition of the 4-index tensor (Koch-Sanchez de Meras-Pedersen 2003 [38]); atomic CD/acCD auxiliary sets (Aquilante et al. 2009 [39]); robust local fitting in a local metric (Merlot et al. 2013 [40]); atomic RI for exchange (Sodt-Head-Gordon 2008 [41], in Zotero).
- Memory (my arithmetic): packed 3-index tensor = N(N+1)/2 * N_aux * 8 B. N=1000, N_aux=3500: 14 GB; N=2000, N_aux=7000: ~112 GB; N=3000, N_aux=10000: ~360 GB. In-core RI-JK is therefore practical to N~1500-2000 on a 256 GB node; beyond that use occ-RI-K with (ia|P) half-transformed blocks recomputed or stored in a fitted-J-only mode plus seminumerical K.
- Error per atom: I found no verifiable per-atom RI-J/RI-JK error number; sources report mean absolute energy errors in kcal/mol on benchmark sets (see COSX below). Measure it in the library's own test suite (E_RI - E_exact per atom, same basis) and do not hardcode a claim.

**Semi-numerical exchange**
- COSX/RIJCOSX (Neese-Wennmohs-Hansen-Becker 2009 [42]); overlap fitting (Izsak-Neese 2011 [43]); the improved algorithm (Helmich-Paris, de Souza, Neese, Izsak 2021 [36], in Zotero): new global-optimised grids, DefGrid2 default, mean absolute energy errors "well below 0.1 kcal/mol", grids ~2.5x larger than the old default, twofold speedup of the analytic potential integrals for triple-zeta and up to 16x for quadruple-zeta, 320-atom RIJCOSX/cc-pVQZ SCF 21x faster than fully analytic. Grid recipe: Treutler-Ahlrichs M3 radial mapping with second-kind Gauss-Chebyshev, five-region Lebedev pruning, n_r = (15*eps - 40) + beta*row, AngularGrid levels 1-7; COSX grid used in SCF is stepped (smallest grid, then medium near convergence, then final energy on the large grid).
- sn-LinK (Laqua-Kussmann-Ochsenfeld 2018 [44], 2020 [45]): linear-scaling seminumerical exchange, errors "significantly below 1 mEh" for the smallest grid (total energies on test sets, 2020 GPU paper abstract), tested up to 1347 atoms. Mixed single/double precision gives close to a doubling on CPU for seminumerical exchange (Laqua et al., J. Chem. Phys. 2021, DOI 10.1063/5.0045084; authors/volume not verified (unverified)). Plessow-Weigend 2012 [46] is the other reference implementation.
- Both need batched point-potential integrals sum_g w_g phi_k(g) (mu nu|r_g)^-1 (the library's "batched point potentials"), grids with basis-function screening and BLAS-3 contraction.

**Auxiliary basis generation**
- AutoAux (Stoychev-Auer-Neese 2017 [47], in Zotero). Lehtola 2021 [48] (pivoted Cholesky on products, "straightforward and accurate") and 2023 [49] (contracted and reduced sets, gamma ~3-4 for fewer functions; in Zotero). Hellweg-Rappoport 2015 [50] gives def2-xVPD aux sets.
- For heavy elements and crystallographic bases, def2 sets exist for the whole table (Weigend [34]); AutoAux/Lehtola are needed only for non-standard bases.

**Recommendation**
- NOW: direct J/K with Schwarz + density screening, incremental Fock from D - D_last, reset policy; RI-J; and RI-JK in-core via the planned fitted 3-index tensor (occ-RI-K contraction order). This is the default engine for HAR/XCW sizes (up to ~150 atoms).
- NOW: occ-RI-K [37] because HF exchange is the rate-limiting step for hybrids and HF; it needs only (mu i|P) half-transformed tensors, i.e. one BLAS-3 contraction of the stored 3-index tensor with C_occ.
- LATER: COSX/sn-LinK for 200-500 atoms (needs AO values on grids and batched point potentials, both planned). Use COSX only if the 0.1 kcal/mol class error is acceptable; XCW fitting differentiates densities across lambda, so use the same grid at every lambda (grid-induced noise would enter chi^2). Keep the final energy/density with a finer grid or analytic K.
- LATER: Lehtola 2021/2023 auxiliary basis generation as a data-free fallback; ship def2/J, def2-JKFIT and def2 aux tables first.
- SKIP: Cholesky 4-index storage, local fitting, multipole-accelerated RI-J (they pay off above ~500 atoms; revisit then).

## 4. DFT numerical integration

**Established:** Becke partition (1988 [51]); Stratmann-Scuseria-Frisch cutoff partition for linear scaling (1996 [52]); radial: Treutler-Ahlrichs M3 (1995 [53]), Mura-Knowles (1996 [54]), Krack-Koster adaptive (1998 [55]), Gauss-Chebyshev; angular: Lebedev; pruning: SG-1 (Gill-Johnson-Pople 1993 [56]); SG-2/SG-3 (Dasgupta-Herbert 2017 [57]).

**Standard grid definitions**
- PySCF level 3 (gen_grid.py): Treutler-Ahlrichs radial, original Becke partition with Treutler radii adjustment and Bragg radii, NWChem pruning; radial counts 50/75/80/90/95/100/105 by period; Lebedev order 29 for periods 1-2 and 35 for others (302 and 434 points per the docstring); no grid-response code in that file.
- ORCA DefGrid2: AngularGrid pruning levels 1-7 (Table I of [36]: e.g. level 4 = Lebedev 26/110/194/302/194 over five radial regions), radial IntAcc (eps) as above; COSX uses levels (1,2,3) for DefGrid2. IntAcc values listed in [36]: 3.816, 4.020, 4.338, 4.871 (assignment to DefGrids not unambiguous in the text).
- Q-Chem SG-2: pruned (75,302), 31-39 % of the nominal points (7790 points for carbon in Q-Chem's table); SG-3: pruned (99,590), 25-33 % of nominal; pruning errors vs unpruned: G2/M06-2X mean unsigned deviation 0.09 (SG-2) and 0.03 kcal/mol (SG-3) (Dasgupta-Herbert SI via search).

**Blocked evaluation:** partition grid points into spatial blocks (~64-256 points, ORCA COSX uses batches of 64 points), screen basis functions per block by their extent, evaluate AO values/gradients/laplacians only for the surviving subset, form rho and sigma by BLAS-3 contraction with D, and accumulate V_xc by BLAS-3. This is what GauXC (Williams-Young et al. 2021 [58], 2023 [59]) and libxc consumers do; I could not read GauXC's papers for thresholds.

**Meta-GGA sensitivity and RS hybrids:** meta-GGAs need larger grids than GGAs (Wheeler-Houk 2010 [60]); Q-Chem states SG-2 and SG-3 appear adequate for SCAN but not fully converged for non-bonded interactions (Q-Chem manual via search); Lehtola-Marques 2022 [61] show many recent functionals are numerically ill-behaved (oscillations, divergences at low density), SCAN being a known case, and r2SCAN was designed to be numerically more efficient (Furness et al. 2020 [62]; SCAN: Sun-Ruzsinszky-Perdew 2015 [63]). Range-separated hybrids need only an erf-attenuated Coulomb operator in J/K (the integral library has this); the grid issue is the same as for the underlying functional. libxc interface: Lehtola et al. 2018 [64] (in Zotero).

**Recommendation**
- NOW (prototype): LDA/GGA and global hybrids; Treutler-Ahlrichs radial, Becke partition with Becke size adjustment, Lebedev 302 pruned (Gill/NWChem-style), (75,302)-class default; blocked AO evaluation with basis-function screening; libxc for functionals.
- Speed phase: SSF partition cutoff, (99,590) preset for meta-GGA; r2SCAN and not SCAN as the supported meta-GGA; grid-quality tests via rotation invariance (E must change < 1e-6 Eh per rotation of a molecule).
- LATER: grid response in gradients; RS-hybrid ranges via libxc; spherical-design alternatives are not worth it (Helmich-Paris et al. found Lebedev better than Womersley/Graf in their tests [36]).

## 5. Performance engineering on CPUs

Sources here are thin: mostly engineering practice plus a few papers; treat as design guidance, not verified numbers.
- 3-index tensor layout: store (P | mu nu) with the pair index packed over mu>=nu in blocks, aux index slowest-varying, so that J (one GEMV over pairs) and K (GEMM with C_occ) both stream contiguous memory. Packed halves memory, but BLAS-3 K needs a full (mu, nu) square per P: unpack one block of P at a time (block size chosen to fit L2/L3) instead of storing full.
- BLAS-3 formulations: J = (mu nu|P) * (J^-1 * (P|rho)) two GEMVs; K: build (mu i|P) = sum_nu (mu nu|P) C_{nu i}, then K_{mu nu} = sum_{iP} (mu i|P)(nu i|P) (occ-RI-K [37]); XC: gather AO block, rho = (phi D) . phi, V = phi^T diag(w v) phi.
- In-core vs direct: switch by estimated memory; always possible to fall back to direct (the integral library has direct J/K).
- Mixed precision: single-precision integrals/contractions nearly double CPU performance for seminumerical exchange (Laqua et al. 2021, see section 3, unverified details); hold D, F, energies in double, and keep the DIIS/orbital-gradient evaluation in double.
- Threading: with MKL, `mkl_set_num_threads_local` overrides global settings per thread; inside an OpenMP parallel region MKL by default runs sequentially (MKL_DYNAMIC); nested parallel regions with threaded BLAS oversubscribe (Intel oneMKL developer guide via search). Policy: outer OpenMP over shell-pair/grid blocks with sequential MKL (`mkl_set_num_threads_local(1)` per thread) for integral digestion; threaded MKL only around large GEMM/eigensolver calls outside parallel regions; set MKL_DYNAMIC=FALSE explicitly if relying on nesting.
- NUMA: first-touch initialise large arrays in the same parallel decomposition that uses them; pin threads (OMP_PROC_BIND=close, OMP_PLACES=cores); per-thread Fock accumulators reduce false sharing but cost threads x N^2 memory, which at N=3000 and 64 threads is 4.6 GB (my arithmetic).
- Recommendation NOW: sequential MKL in parallel regions, per-thread J/K buffers, first-touch; LATER: mixed precision in K/COSX only.

## 6. Perturbations and response

- External-potential and finite-field terms are one-electron and add to H_core (dipole, point charges, electrostatic embedding); constrained SCF adds a Lagrange-multiplier term to F.
- Coupled-perturbed SCF: Gerratt-Mills 1968 [65] (the first-order equations), Pople et al. 1979 [66] (derivative theory). Needed for dipole polarisabilities, not for HAR/XCW. In the SCF solver the CPSCF equations are the same linear system as the stability Hessian, so Hessian-vector products serve all three.
- Density-dependent external terms: for an energy E[D] = E_SCF[D] + lambda * chi^2[D] the Fock matrix gets lambda * dchi^2/dD, and the orbital Hessian gets lambda * d^2chi^2/dD^2. If chi^2 is quadratic in F_calc(h) and F_calc is linear in D (fixed stockholder weights), the extra Hessian-vector product is a sum over reflections of rank-one terms plus a residual-weighted second-derivative term; if the Hirshfeld weights are updated with D, treat the extra term as Gauss-Newton (drop second derivatives) in TRAH: convergence is then super-linear rather than quadratic. This is my analysis, not a cited result.
- Recommendation NOW: a Fock-hook `extra(D) -> (E, F_extra)`; LATER: optional `extra_hvp(D, kappa)`.

## 7. X-ray constrained wavefunction (XCW) fitting

**Established:** Jayatilaka 1998 [67] and Jayatilaka-Grimwood 2001 [68] (both in Zotero) minimise E_SCF + lambda (chi^2 - Delta) with chi^2 = sum_h |F_exp - F_calc|^2 / sigma^2 / (N_r - N_p) over structure factors of a single-determinant wavefunction; lambda is increased stepwise from 0 (HF/KS) until chi^2 reaches a target (usually 1), the original "lambda-halting" rule. Original review: Grabowsky-Genoni-Burgi 2017 [69] (in Zotero); Genoni et al. 2018 [70].

**The termination problem and 2018-2026 developments**
- Genoni 2022 [71]: the stopping rule had no firm basis; reformulation using the stationarity condition of the Jayatilaka functional with respect to lambda (from the abstract summary I read). Bürgi-Genoni argue data act as restraints in the crystallographic sense (tribute issue, Acta B 2022; not individually verified).
- Davidson-Grabowsky-Jayatilaka 2022 [72, 73] (I in Zotero; II reproducibility): HA-XCW, Hirshfeld-atom partition (one-centre model), full procedure described and reviewed.
- Hupf et al. 2023 [74] (in Zotero): XCW density compared to correlated references, experimentally obtained correlation and polarisation, XC potentials.
- Genoni-Martin Pendas 2024 [75]: XRW with DFT and perspectives for periodic ab initio; Genoni-Sironi 2025 [76] (in Zotero): inversion of the XRW equations towards XC functionals.
- Relativistic XCW (Podhorsky et al. 2021, in Zotero; Bucinsky-Jayatilaka-Grabowsky 2019 [77]).
- Generalisation: Chuchurka et al. arXiv 2410.22783 ("Experimentally constrained wave function method"): any observable as constraint, GHF/CC, lambda balances theory and experiment (preprint, not checked beyond the abstract).
- Related HAR work that shares the SCF engine: Capelli et al. 2014 [78], NoSpherA2 [79] (ORCA as engine), Seifert-Brux-Piel-Kleemiss 2026 [80] (grid-free analytic form factors from density fitting; in Zotero), periodic HAR 2026 [81] (in Zotero), Wieduwilt et al. 2020 on post-HF for HAR (in Zotero), Genoni-Macchi 2020 review (in Zotero), Krawczuk-Genoni 2024 (in Zotero). A master thesis "Efficient implementation of the X-ray-informed wavefunction fitting routine" (Bartusel, RWTH 2026) is in the user's Zotero; I did not read it.
- I found no 2018-2026 paper with a verified numerical scan protocol (lambda grid, convergence tolerance, number of SCF iterations per lambda). Do not hardcode one.

**What the SCF library must expose**
1. A Fock-hook interface: callback `extra(D, S, grid/operators) -> (E_extra, F_extra)`, called every iteration and included in the energy, the DIIS error vector (it enters F) and in EDIIS/ADIIS/ODA energy evaluations.
2. Warm start: previous-lambda density/orbitals as guess; return converged D, C, E, E_extra, and orbital gradient norm; restart without re-forming integrals or the fitted tensor (the lambda scan then costs ~5-15 extra iterations per step instead of a fresh SCF; no source number, to be measured).
3. Tight convergence on the constrained functional: the gradient of E + lambda chi^2, not of E_SCF.
4. Fourier-type one-electron integrals: structure factor F_calc(h) = sum_mu,nu D_{mu nu} <mu|exp(i h.r) w_A|nu>. Without weights this is analytic (batched over h vectors with symmetry-equivalents); with Hirshfeld weights use AO values on grids. Memory trap: precomputing N_refl x N^2 operator matrices is 20 GB for N=500 and 10^4 complex reflections, so evaluate per shell-pair on the fly or go through a grid potential V(r_g) = lambda * sum_h c_h exp(-i h.r_g) w_A(r_g) and one XC-like AO build.
5. Density accessors: rho(r_g), fitted-density coefficients (RI), Hirshfeld atomic weights computed from D; keep them recomputed each iteration only if the constraint model needs it.
6. LATER: Hessian-vector hook (section 6) for TRAH; periodic/crystal field embedding via point-charge shells.

## 8. Scalar relativistic and ECP treatment

- def2 ECPs (Andrae et al. 1990 [82] family; Weigend-Ahlrichs 2005 [83] def2 sets, which pair with ECPs from Z=37): standard for 4d/5d elements; the integral library adds ECPs on request.
- X2C one-electron (Dyall 1997 [84] normalised elimination of the small component as the basis of X2C; Liu-Peng X2C papers not verified (unverified)); DKH (Reiher 2006 [85]; Jansen-Hess 1989 [86], in Zotero). All are one-electron modifications of T+V (and the picture-change for properties); SARC basis sets for all-electron DKH/ZORA (Pantazis-Neese, in Zotero). Relativistic effects change structure factors of heavy atoms: Bucinsky et al. 2016 [87] (in Zotero) show effects of relativity and correlation on structure factors of Hg/Bi compounds; Podhorsky 2021 shows XCW can partly absorb relativity.
- Recommendation: NOW ECPs (needed for any Br/I/Hg crystal work) as plain one-electron terms; LATER X2C-1e with a fully decontracted basis (spin-free, one-electron only) for all-electron heavy atoms and for XCW tests of relativity; SKIP DKH to high order and two-electron picture-change corrections.

---

## Ranked implementation list

| # | Method | Phase | Expected benefit | Needs from integral library |
|---|---|---|---|---|
| 1 | Direct J/K, Schwarz + density screening, incremental Fock | prototype | Baseline for any size; O(N^2) | direct J/K builder with density-difference input and threshold |
| 2 | CDIIS + ADIIS/EDIIS start, damping and level shift, convergence on orbital gradient | prototype | Reliable convergence for closed-shell organics | none (energy and Fock only) |
| 3 | Fock-hook for lambda chi^2 term, energy included in all accelerators | prototype | Makes XCW trivial and correct | nothing new for the hook; Fourier integrals below |
| 4 | SAD guess + read-previous density | prototype | Fewer iterations, essential for lambda scans | one-electron integrals; atomic SCF |
| 5 | RI-J and RI-JK with fitted 3-index tensor, occ-RI-K contraction | speed phase | Big speedup for hybrids, 14x/3.3x vs conventional/RI-K at 4400 bf [37] | fitted 3-index tensor, J^-1 metric, aux sets (def2/J, JKFIT) |
| 6 | LDA/GGA/hybrid XC with blocked AO evaluation, Treutler-Becke-Lebedev (75,302) default, libxc | speed phase | Needed for KS-based HAR/XCW | AO values (and gradients) on grids |
| 7 | Stability analysis and Hessian-vector products | speed phase | Detect saddle solutions, enables TRAH | general-density J/K |
| 8 | SAP guess | speed phase | Parameter-free, robust across the table | Gaussian-fit atomic potential tables, nuclear-attraction-type integrals |
| 9 | Batched Fourier (structure-factor) integrals over h vectors | speed phase | Removes the N_refl x N^2 memory trap for XCW | new integral kind: <mu|exp(ih.r)|nu> batched; or grid route (#6) |
| 10 | ECP and X2C-1e | speed phase / later | Heavy-element crystallography | ECP integrals (planned), spin-free X2C needs decontracted one-electron matrices |
| 11 | TRAH fallback | later | Converges hard open-shell/metal cases; lower energy broken-symmetry | Hessian-vector builds |
| 12 | COSX / sn-LinK seminumerical exchange | later | 21x vs analytic at 320 atoms (COSX, QZ) [36]; sub-mEh errors (sn-LinK) | batched point potentials, grids, AO values |
| 13 | SSF partition, (99,590) meta-GGA grids, r2SCAN | later | Meta-GGA correctness | grid machinery |
| 14 | Pivoted-Cholesky linear dependence, small-basis projection guess | later | Large diffuse systems | none |
| 15 | Smearing, GDM, ARH, local fitting, Cholesky 4-index | skip (revisit if needs change) | Marginal for target use | - |

---

## References

[1] Pulay P. Chem. Phys. Lett. 73, 393 (1980). 10.1016/0009-2614(80)80396-4
[2] Pulay P. J. Comput. Chem. 3, 556 (1982). 10.1002/jcc.540030413
[3] Kudin KN, Scuseria GE, Cances E. J. Chem. Phys. 116, 8255 (2002). 10.1063/1.1470195
[4] Hu X, Yang W. J. Chem. Phys. 132, 054109 (2010). 10.1063/1.3304922
[5] Garza AJ, Scuseria GE. J. Chem. Phys. 137, 054110 (2012). 10.1063/1.4740249
[6] Harrison RJ. J. Comput. Chem. 25, 328 (2004). 10.1002/jcc.10108
[7] Saunders VR, Hillier IH. Int. J. Quantum Chem. 7, 699 (1973). 10.1002/qua.560070407
[8] Cances E, Le Bris C. Int. J. Quantum Chem. 79, 82 (2000). (DOI not checked: Crossref returned a garbled form)
[9] Rabuck AD, Scuseria GE. J. Chem. Phys. 110, 695 (1999). 10.1063/1.478177
[10] Cances E. J. Chem. Phys. 114, 10616 (2001). 10.1063/1.1373430
[11] Chaban G, Schmidt MW, Gordon MS. Theor. Chem. Acc. 97, 88 (1997). 10.1007/s002140050241
[12] Neese F. Chem. Phys. Lett. 325, 93 (2000). 10.1016/S0009-2614(00)00662-X
[13] Van Voorhis T, Head-Gordon M. Mol. Phys. 100, 1713 (2002). 10.1080/00268970110103642
[14] Host S, Olsen J, Jansik B, Thogersen L, Jorgensen P, Helgaker T. J. Chem. Phys. 129, 124106 (2008). 10.1063/1.2974099
[15] Seeger R, Pople JA. J. Chem. Phys. 66, 3045 (1977). 10.1063/1.434318
[16] Bauernschmitt R, Ahlrichs R. J. Chem. Phys. 104, 9047 (1996). 10.1063/1.471637
[17] Helmich-Paris B. J. Chem. Phys. 154, 164104 (2021). 10.1063/5.0040798 (arXiv 2012.08306)
[18] Lehtola S, Burns LA. J. Phys. Chem. A 129, 5651 (2025). 10.1021/acs.jpca.5c02110 (arXiv 2503.23034)
[19] Lehtola S. J. Chem. Phys. 151, 241102 (2019). 10.1063/1.5139948
[20] ORCA 6.0 manual, "SCF Convergence", faccts.de (web page); ORCA programme papers: Neese F, Wennmohs F, Becker U, Riplinger C. J. Chem. Phys. 152, 224108 (2020), 10.1063/5.0004608 (in Zotero); Neese F. "Software update: The ORCA program system, version 5.0", WIREs Comput. Mol. Sci. 2022 (in Zotero; details not checked); Neese F. WIREs Comput. Mol. Sci. 15, e70019 (2025), 10.1002/wcms.70019 (ORCA 6)
[21] Smith DGA et al. J. Chem. Phys. 152, 184108 (2020). 10.1063/5.0006002 (Psi4 1.4); Psi4 manual, scf__guess options page
[22] Epifanovsky E et al. J. Chem. Phys. 155, 084801 (2021). 10.1063/5.0055522 (Q-Chem 5); Q-Chem manual sections on SCF algorithms
[23] van Lenthe JH, Zwaans R, van Dam HJJ, Guest MF. J. Comput. Chem. 27, 926 (2006). 10.1002/jcc.20393
[24] Lehtola S. J. Chem. Theory Comput. 15, 1593 (2019). 10.1021/acs.jctc.8b01089
[25] Lehtola S, Visscher L, Engel E. J. Chem. Phys. 152, 144105 (2020). 10.1063/5.0004046
[26] Almlof J, Faegri K, Korsell K. J. Comput. Chem. 3, 385 (1982). 10.1002/jcc.540030314
[27] Haser M, Ahlrichs R. J. Comput. Chem. 10, 104 (1989). 10.1002/jcc.540100111
[28] Ochsenfeld C, White CA, Head-Gordon M. J. Chem. Phys. 109, 1663 (1998). 10.1063/1.476741
[29] Whitten JL. J. Chem. Phys. 58, 4496 (1973). 10.1063/1.1679012
[30] Dunlap BI, Connolly JWD, Sabin JR. J. Chem. Phys. 71, 3396 (1979). 10.1063/1.438728
[31] Vahtras O, Almlof J, Feyereisen MW. Chem. Phys. Lett. 213, 514 (1993). 10.1016/0009-2614(93)89151-7
[32] Eichkorn K, Treutler O, Ohm H, Haser M, Ahlrichs R. Chem. Phys. Lett. 240, 283 (1995). 10.1016/0009-2614(95)00621-A
[33] Sierka M, Hogekamp A, Ahlrichs R. J. Chem. Phys. 118, 9136 (2003). 10.1063/1.1567253
[34] Weigend F. Phys. Chem. Chem. Phys. 8, 1057 (2006). 10.1039/b515623h (in Zotero)
[35] Weigend F. Phys. Chem. Chem. Phys. 4, 4285 (2002). 10.1039/b204199p
[36] Helmich-Paris B, de Souza B, Neese F, Izsak R. J. Chem. Phys. 155, 104109 (2021). 10.1063/5.0058766 (in Zotero)
[37] Manzer S, Horn PR, Mardirossian N, Head-Gordon M. J. Chem. Phys. 143, 024113 (2015). 10.1063/1.4923369
[38] Koch H, Sanchez de Meras A, Pedersen TB. J. Chem. Phys. 118, 9481 (2003). 10.1063/1.1578621
[39] Aquilante F, Gagliardi L, Pedersen TB, Lindh R. J. Chem. Phys. 130, 154107 (2009). 10.1063/1.3116784
[40] Merlot P, Kjaergaard T, Helgaker T, et al. J. Comput. Chem. 34, 1486 (2013). 10.1002/jcc.23284
[41] Sodt A, Head-Gordon M. "Hartree-Fock exchange computed using the atomic resolution of the identity approximation", J. Chem. Phys. 2008 (in Zotero; volume/DOI not checked)
[42] Neese F, Wennmohs F, Hansen A, Becker U. Chem. Phys. 356, 98 (2009). 10.1016/j.chemphys.2008.10.036
[43] Izsak R, Neese F. J. Chem. Phys. 135, 144105 (2011). 10.1063/1.3646921
[44] Laqua H, Kussmann J, Ochsenfeld C. J. Chem. Theory Comput. 14, 3451 (2018). 10.1021/acs.jctc.8b00062
[45] Laqua H, Thompson TH, Kussmann J, Ochsenfeld C. J. Chem. Theory Comput. 16, 1456 (2020). 10.1021/acs.jctc.9b00860
[46] Plessow P, Weigend F. J. Comput. Chem. 33, 810 (2012). 10.1002/jcc.22901
[47] Stoychev GL, Auer AA, Neese F. J. Chem. Theory Comput. 13, 554 (2017). 10.1021/acs.jctc.6b01041 (in Zotero)
[48] Lehtola S. J. Chem. Theory Comput. 17, 6886 (2021). 10.1021/acs.jctc.1c00607
[49] Lehtola S. J. Chem. Theory Comput. 19, 6242 (2023). 10.1021/acs.jctc.3c00670 (in Zotero)
[50] Hellweg A, Rappoport D. Phys. Chem. Chem. Phys. 17, 1010 (2015). 10.1039/c4cp04286g
[51] Becke AD. J. Chem. Phys. 88, 2547 (1988). 10.1063/1.454033
[52] Stratmann RE, Scuseria GE, Frisch MJ. Chem. Phys. Lett. 257, 213 (1996). 10.1016/0009-2614(96)00600-8
[53] Treutler O, Ahlrichs R. J. Chem. Phys. 102, 346 (1995). 10.1063/1.469408
[54] Mura ME, Knowles PJ. J. Chem. Phys. 104, 9848 (1996). 10.1063/1.471749
[55] Krack M, Koster AM. J. Chem. Phys. 108, 3226 (1998). 10.1063/1.475719
[56] Gill PMW, Johnson BG, Pople JA. Chem. Phys. Lett. 209, 506 (1993). 10.1016/0009-2614(93)80125-9
[57] Dasgupta S, Herbert JM. J. Comput. Chem. 38, 869 (2017). 10.1002/jcc.24761
[58] Williams-Young DB et al. Parallel Comput. 108, 102829 (2021). 10.1016/j.parco.2021.102829
[59] Williams-Young DB et al. J. Chem. Phys. 158, 234104 (2023). 10.1063/5.0151070
[60] Wheeler SE, Houk KN. J. Chem. Theory Comput. 6, 395 (2010). 10.1021/ct900639j
[61] Lehtola S, Marques MAL. J. Chem. Phys. 157, 174114 (2022). 10.1063/5.0121187
[62] Furness JW, Kaplan AD, Ning J, Perdew JP, Sun J. J. Phys. Chem. Lett. 11, 8208 (2020). 10.1021/acs.jpclett.0c02405
[63] Sun J, Ruzsinszky A, Perdew JP. Phys. Rev. Lett. 115, 036402 (2015). 10.1103/PhysRevLett.115.036402
[64] Lehtola S, Steigemann C, Oliveira MJT, Marques MAL. SoftwareX 7, 1 (2018). 10.1016/j.softx.2017.11.002 (in Zotero)
[65] Gerratt J, Mills IM. J. Chem. Phys. 49, 1719 (1968). 10.1063/1.1670299
[66] Pople JA, Krishnan R, Schlegel HB, Binkley JS. Int. J. Quantum Chem. 16, 225 (1979). 10.1002/qua.560160825
[67] Jayatilaka D. Phys. Rev. Lett. 80, 798 (1998). 10.1103/PhysRevLett.80.798 (in Zotero)
[68] Jayatilaka D, Grimwood DJ. Acta Cryst. A 57, 76 (2001). 10.1107/S0108767300013155 (in Zotero)
[69] Grabowsky S, Genoni A, Burgi H-B. "Quantum crystallography", Chem. Sci. 2017 (in Zotero; volume/pages/DOI not checked)
[70] Genoni A et al. Chem. Eur. J. 24, 10881 (2018). 10.1002/chem.201705952
[71] Genoni A. Acta Cryst. A 78, 302 (2022). 10.1107/S2053273322003746
[72] Davidson ML, Grabowsky S, Jayatilaka D. Acta Cryst. B 78, 312 (2022), Part I. (in Zotero; DOI truncated in my check, resolve before citing)
[73] Davidson ML, Grabowsky S, Jayatilaka D. Acta Cryst. B 78, 397 (2022), Part II. (DOI truncated in my check)
[74] Hupf E et al. J. Chem. Phys. 158, 124103 (2023). 10.1063/5.0138312 (in Zotero)
[75] Genoni A, Martin Pendas A. J. Chem. Phys. 160, 234108 (2024). 10.1063/5.0213247
[76] Genoni A, Sironi M. J. Appl. Cryst. 58, 1106 (2025). 10.1107/S1600576725004765 (in Zotero)
[77] Bucinsky L, Jayatilaka D, Grabowsky S. Acta Cryst. A 75, 705 (2019) (DOI truncated in my check)
[78] Capelli SC, Burgi H-B, Dittrich B, Grabowsky S, Jayatilaka D. IUCrJ 1, 361 (2014). 10.1107/S2052252514014845 (in Zotero)
[79] Kleemiss F et al. Chem. Sci. 12, 1675 (2021). 10.1039/d0sc05526c (in Zotero)
[80] Seifert LM, Brux D, Piel TM, Kleemiss F. (2026-06-19), "Grid-free quantum crystallographic refinement using unbiased analytic atomic form factors from density fitting" (in Zotero; journal/DOI not verified (unverified))
[81] Chu K et al. "Periodic Hirshfeld Atom Refinement" (2026-03-19) (in Zotero; journal/DOI not verified (unverified))
[82] Andrae D, Haussermann U, Dolg M, Stoll H, Preuss H. Theor. Chim. Acta 77, 123 (1990). 10.1007/BF01114537
[83] Weigend F, Ahlrichs R. Phys. Chem. Chem. Phys. 7, 3297 (2005). 10.1039/b508541a
[84] Dyall KG. J. Chem. Phys. 106, 9618 (1997). 10.1063/1.473860
[85] Reiher M. Theor. Chem. Acc. 116, 241 (2006). 10.1007/s00214-005-0003-2
[86] Jansen G, Hess BA. "Revision of the Douglas-Kroll transformation", 1989 (in Zotero; journal details not checked)
[87] Bucinsky L, Jayatilaka D, Grabowsky S. J. Phys. Chem. A 120, 6650 (2016). 10.1021/acs.jpca.6b05769 (in Zotero)

Not verified and not cited as fact: original KDIIS paper; Liu-Peng X2C papers; Sun's co-iterative augmented Hessian (PySCF SOSCF); Laqua 2018 improved quadrature partitioning; Q-Chem default guess and grid; Psi4 AUTO guess mapping; any RI-J/RI-JK per-atom error figure; GauXC screening thresholds; PySCF program papers (Sun et al. 2018 WIREs 8, e1340, 10.1002/wcms.1340 verified; Sun et al. 2020 J. Chem. Phys. 153, 024109, 10.1063/5.0006074 in Zotero).

# Atomic polarisabilities of the CE polarisation term

The numbers are compiled into `src/ce/polarisation.cpp` (`kNeutral`, `kIon`); this file records where each one
comes from. Unit: bohr^3. Nothing was copied from occ (GPL-3), CrystalExplorer or Tonto (LGPL).

The CE model (Turner et al., J. Phys. Chem. Lett. 5, 4249 (2014); Mackenzie et al., IUCrJ 4, 575 (2017)) takes
the isotropic polarisabilities of isolated neutral atoms from

> A. J. Thakkar, C. Lupinetti, "Atomic polarizabilities and hyperpolarizabilities: a critical compilation", in
> G. Maroulis (ed.), Atoms, Molecules and Clusters in Electric Fields, Imperial College Press 2006, pp. 505-529.

That chapter could not be read when the table was typed (2026-12-01; no free copy). The table therefore holds only
the elements whose Thakkar-Lupinetti value could be traced through another text, and the last column says how far
each was checked (B-F were later read in Das and Thakkar 1998 itself). Elements that are missing (He, Ne, Sc-Se, Kr, Y-Te, Xe, everything after Ba) make
`ce_polarisability` throw; the caller can always pass his own values.

## Neutral atoms

| Elements | Values | Taken from | Checked |
|---|---|---|---|
| Li, Na, K, Rb, Cs | 164.0, 162.9, 291.1, 316.2, 396.0 | Mackenzie et al. 2017, Table 1, row "neutral atom (Thakkar & Lupinetti, 2006)" | read in the article (CC-BY) |
| Be, Mg, Ca, Sr, Ba | 37.74, 71.22, 157.9, 199.0, 273.5 | same table | read in the article |
| F, Cl, Br, I | 3.70, 14.57, 21.13, 32.98 | same table | read in the article |
| Al, Si, P, S, Ar | 57.74, 37.17, 24.93, 19.37, 11.085 | C. Lupinetti, A. J. Thakkar, J. Chem. Phys. 122, 044301 (2005), recommended values in the abstract | abstract seen only through a search-engine summary; Cl (14.57) of the same series agrees with the table above; Ar 11.08 is quoted from this paper in arXiv:2408.10513 |
| C | 11.67 | A. K. Das, A. J. Thakkar, J. Phys. B 31, 2215 (1998), CCSD(T) | quoted with this reference in arXiv:2408.10513 (CC-BY 4.0); F (3.70) of the same paper agrees with the table above |
| B, N, O | 20.43, 7.26, 5.24 | A. K. Das, A. J. Thakkar, J. Phys. B 31, 2215 (1998), CCSD(T) mean polarisability (Tables 2, 4, 5) | read in the paper (2026-12-01); C 11.67 (Table 3) and F 3.70 (Table 6) agree as well |
| H | 4.5 | exact non-relativistic value 9/2 for the hydrogen atom (textbook result) | **the digits printed in the 2006 chapter were not seen** (a value with finite-mass or relativistic corrections would differ in the fourth digit) |

That the 2006 compilation adopts the Das-Thakkar (B-F) and Lupinetti-Thakkar (Al-Ar) results is inferred from the
agreement of F and Cl with Mackenzie's Table 1, not read in the chapter.

## Monatomic ions

Mackenzie, Spackman, Jayatilaka, Spackman, IUCrJ 4, 575-587 (2017), doi:10.1107/S205225251700848X, Table 1
(open access, CC-BY); read in the article (PMC5600021).

| Ion | Value | Origin given there |
|---|---|---|
| Li+, Na+, K+, Rb+, Cs+ | 0.190, 0.986, 5.4, 9.1, 15.7 | average of theoretical and experimental values (Mitroy et al. 2010) |
| Be2+, Mg2+, Ca2+, Sr2+, Ba2+ | 0.052, 0.482, 3.2, 5.8, 10.6 | same |
| F-, Cl- | 7.25, 21.2 | average of in-crystal values (Domene et al. 1999; Holka et al. 2014) |
| Br- | 27.9 | average in-crystal value (Domene et al. 1999) |
| I- | 39.6 | estimated from the ion/atom ratios of F, Cl, Br |

Rule of the paper, as implemented in `ce_polarisabilities`: the ion values are used only for a species that is
unambiguously a monatomic ion, here a monomer of one atom with exactly the tabulated charge. The atoms of a charged
molecule keep the neutral-atom values.

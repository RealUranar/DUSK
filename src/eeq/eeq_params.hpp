// Internal: EEQ (D4 charge model) parameter table, see eeq_params.cpp for source and licence.
#pragma once

namespace dusk::eeq {

inline constexpr int kMaxZ = 103;

struct EEQParam {
  double chi;   ///< electronegativity (Eh/e)
  double eta;   ///< chemical hardness (Eh/e^2)
  double kcn;   ///< coordination-number scaling of chi
  double rad;   ///< Gaussian charge width (bohr)
  double rcov;  ///< Pyykko-Atsumi covalent radius (Angstrom), metals already reduced by 10 %
};

/// 1 <= Z <= kMaxZ.
const EEQParam& param(int Z);

}  // namespace dusk::eeq

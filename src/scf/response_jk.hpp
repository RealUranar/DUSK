#pragma once

#include <span>

#include "dusk/response.hpp"

namespace dusk {

/// Internal: response_products without its XC part (fxc stays empty), for a caller that forms that part itself.
/// K[t] is empty (0 x 0) where the model has no exact exchange.
ResponseProducts response_products_jk(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin);

/// Internal: response_products (with_xc) or response_products_jk for trials whose factors are known: trial[t] = Co[s] Y[t]^T +
/// Y[t] Co[s]^T, s = t mod Co.size(), Co the occupied orbitals of the spins (Singlet: one, Unrestricted: two). Where a builder can make
/// the exchange from the factors, that part of it is in KCo[t] = K Co[s] (nbf x nocc_s) and not in K[t]; the exchange times Co[s] is
/// always K[t] Co[s] + KCo[t]. kernel: as in response_products. KCo is empty when no builder did, K[t] is empty (0 x 0) when all did.
ResponseProducts response_products_occ(SCF& scf, const Result& r, std::span<const Matrix> trial, const std::vector<Matrix>& Co,
                                       const std::vector<Matrix>& Y, std::vector<Matrix>& KCo, ResponseSpin spin, bool with_xc,
                                       dft::XC* kernel = nullptr);

}  // namespace dusk

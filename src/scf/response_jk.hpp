#pragma once

#include <span>

#include "dusk/response.hpp"

namespace dusk {

/// Internal: response_products without its XC part (fxc stays empty), for a caller that forms that part itself.
ResponseProducts response_products_jk(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin);

}  // namespace dusk

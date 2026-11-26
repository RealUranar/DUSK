// Internal: the section times (constructor plus all run() calls so far) of the SCF whose run() returned last on this thread.
#pragma once

#include "core/timer.hpp"
#include "dusk/scf.hpp"

namespace dusk {

const TimerTable& scf_last_timers();

}  // namespace dusk

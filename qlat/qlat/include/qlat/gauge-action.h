#pragma once

#include <qlat/core.h>

namespace qlat
{  //

struct API GaugeAction {
  bool initialized;
  RealD beta;
  RealD c1;
  //
  qacc GaugeAction() { init(); }
  qacc GaugeAction(const RealD beta_, const RealD c1_ = 0.0)
  {
    init();
    initialized = true;
    beta = beta_;
    c1 = c1_;
  }
  //
  qacc void init()
  {
    initialized = false;
    beta = 5.5;
    c1 = -0.331;
  }
};

}  // namespace qlat

#ifndef LAGMODEL_H
#define LAGMODEL_H

#include "../common/utils.h"
#include "nlms.h"

class LagModel {
  static constexpr double loss_decay=31.0/32.0;
  static constexpr int nlms_taps=13;
  static constexpr int nlms_radius=nlms_taps/2;
  static_assert(nlms_taps>0 && nlms_taps%2==1);
  public:
    static constexpr int radius=nlms_radius;
    explicit LagModel(int d,double nlms_mu)
    :lag(d),nlms(nlms_taps,nlms_mu)
    {};
    double Predict(const double *src)
    {
      const double p1=nlms.Predict(src-lag);
      return (pred=p1);
    }
    void Update(const double *src,double target)
    {
      mae.Update(std::abs(target-pred));
      nlms.Update(src-lag,target);
    }
    int lag;
    NLMSLag nlms;
    RunSumEMA mae{loss_decay};
    double pred=0.0;
};

#endif


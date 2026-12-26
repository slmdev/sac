#ifndef REFMODEL_H
#define REFMODEL_H

#include "../common/utils.h"
#include "nlms.h"
#include "wls.h"
#include "blend.h"
#include "wscale.h"

class LagModel {
  static constexpr double loss_decay=31.0/32.0;
  static constexpr int nlms_taps=13;
  static constexpr int nlms_radius=nlms_taps/2;
  static_assert(nlms_taps>0 && nlms_taps%2==1);
  public:
    static constexpr int radius=nlms_radius;
    explicit LagModel(int d,double nlms_mu,double wls_lambda)
    :lag(d),
     nlms(nlms_taps,nlms_radius,nlms_mu,NLMSCenter::DecayType::Pow,4.0),
     wls(3,4,wls_lambda,1.5)
    {};
    double Predict(const double *input)
    {
      const double *x=input-lag;
      //value, slope and curvature
      wls.x[0]=x[0];
      wls.x[1]=0.5*(x[1]-x[-1]);
      wls.x[2]=0.5*(x[1]+x[-1])-x[0];
      p_nlms=nlms.Predict({x-nlms_radius,nlms_taps});
      p_wls=wls.Predict();
      std::array<Blend::Input,2> inputs{{
        {p_nlms,mae_nlms.Get()},
        {p_wls,mae_wls.Get()}
      }};
      const double px=Blend::Predict(inputs,weights::Pow6{});
      return pred=px;
    }
    void Update(const double *src,double target)
    {
      mae_nlms.Update(std::abs(target-p_nlms));
      mae_wls.Update(std::abs(target-p_wls));
      mae.Update(std::abs(target-pred));
      nlms.Update({src-lag-nlms_radius,nlms_taps},target);
      wls.Update(target);
    }
    int lag;
    RunSumEMA mae{loss_decay};
private:
    NLMSCenter nlms;
    WLS wls;
    RunSumEMA mae_nlms{loss_decay};
    RunSumEMA mae_wls{loss_decay};
    double p_nlms=0.0;
    double p_wls=0.0;
    double pred=0.0;
};

class StereoModel {
  static constexpr double loss_decay=31.0/32.0;
  public:
    explicit StereoModel(int n,int center,double nlms_mu,double wls_lambda)
    :center(center),
     nlms(n,center,nlms_mu,NLMSCenter::DecayType::Pow,0.2),
     wls(1,1,wls_lambda,1.5)
    {};
    double Predict(span_cf64 x)
    {
      p_nlms = nlms.Predict(x);
      wls.x[0]=x[center];
      p_wls = wls.Predict();
      std::array<Blend::Input,2> inputs{{
        {p_nlms,mae_nlms.Get()},
        {p_wls,mae_wls.Get()}
      }};
      return Blend::Predict(inputs,weights::Pow4{});
    }
    void Update(span_cf64 x,double target)
    {
      mae_nlms.Update(std::abs(target-p_nlms));
      mae_wls.Update(std::abs(target-p_wls));
      nlms.Update(x,target);
      wls.Update(target);
    }
private:
    int center;
    NLMSCenter nlms;
    WLS wls;
    RunSumEMA mae_nlms{loss_decay};
    RunSumEMA mae_wls{loss_decay};
    double p_nlms=0.0;
    double p_wls=0.0;
};

#endif


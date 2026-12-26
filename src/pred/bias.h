#ifndef BIAS_H
#define BIAS_H

#include "../global.h"
#include "../common/utils.h"
#include "mlp.h"

class BiasEstimator {
  static constexpr int order = 8;
  static constexpr int ninputs = order+2;
  static constexpr int nhidden=8;

  MLP::StateMLP<MLP::LinearActivation> net;
  std::array<double,order> previous{};
  std::array<double,order> difference{};
  std::array<double,order> magnitude{};

  double e0=0,e1=0;
  double err_ma=0.0;
  double base=0,scale=1;

  //static double Squash(double v,double s) { return v/(s+std::abs(v)); }
  static void Observe(double &ma,double v) { ma+=(std::abs(v)-ma)/32.0; }

public:
  explicit BiasEstimator(double mu=0.0005,double mdecay=0.99)
  :net(ninputs,nhidden,false,false,MLP::Loss::L1,MLP::RMSProp{mu,mdecay})
  {
  }

  double Correction(double prediction) {
    base=prediction;
    scale=1.0+err_ma;

    std::array<double,ninputs> state;

    // Previous prediction errors
    state[0]=e0/scale;
    state[1]=e1/scale;

    // Successive backward differences
    double d=base;
    for(int i=0;i<order;i++) {
      d-=previous[i];
      difference[i]=d;
      state[i+2]=d/(1.0+magnitude[i]);
    }
    //regularized RMSNorm
    double energy=0.0;
    for (double v:state)
      energy+=v*v;
    const double rms=std::sqrt(1.0+energy/ninputs);
    for (double &v:state)
      v/=rms;
    return scale*net.Predict(state);
  }

  double Predict(double prediction)
  {
    return prediction+Correction(prediction);
  }

  void Update(double sample) {
    const double error=sample-base;
    net.Update(error/scale);

    // Update prediction error history
    e1=e0;
    e0=error;
    Observe(err_ma,error);

    // Update difference history using actual samples
    double d=sample;
    for(int i=0;i<order;i++) {
      const double last=previous[i];
      previous[i]=d;
      d-=last;

      Observe(magnitude[i],difference[i]);
    }
  }
};

#endif


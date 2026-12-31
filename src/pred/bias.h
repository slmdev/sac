#ifndef BIAS_H
#define BIAS_H

#include <span>
#include "../global.h"
#include "../common/utils.h"
#include "mlp.h"

// construct a state vector with n inputs
// Add() either scales by EMA or by a provided scale
// final state is normalized by RMS
class InputLayer {
    int idx=0;
  public:
    InputLayer(int n,double alpha,double rho)
    :n(n),rho(rho),
     scales(n,RunSumEMA(alpha)),
     state(n)
    {}
    void Add(double val,double scale) 
    {
      if (idx>=n)
        throw std::invalid_argument("InputLayer: invalid feature index");
      state[idx]=val/scale;
      idx++;
    }
    void Add(double val) 
    {
      if (idx>=n)
        throw std::invalid_argument("InputLayer: invalid feature index");
      state[idx]=val/(rho+scales[idx].Get());
      scales[idx].Update(std::abs(val));
      idx++;
    }
    void Finalize()
    {
      if (idx!=n)
        throw std::logic_error("InputLayer: feature count mismatch");
      //regularized RMSNorm
      double energy=0.0;
      for (double v:state)
        energy+=v*v;
      const double rms=std::sqrt(rho+energy/n);
      for (double &v:state)
        v/=rms;
      
      idx=0;
    }
    std::span<const double> State() {
      return state;
    }
  private:
    int n;  
    double rho;
    std::vector<RunSumEMA> scales;
    std::vector<double>state;
};

class BiasEstimator {
  static constexpr int order = 8;
  static constexpr int ninputs = order+2+Cascade::num_features;
  static constexpr int nhidden=8;
  static constexpr double scale_decay=31.0/32.0;
  static constexpr double rho=1.0;

  InputLayer layer_in{ninputs,scale_decay,rho};
  RunSumEMA err_ma{scale_decay};

  MLP::StateMLP<MLP::LinearActivation> net;
  std::array<double,order> previous{};
  
  double e0=0,e1=0;
  double base=0,scale=1;

public:
  explicit BiasEstimator(double mu=0.0005,double mdecay=0.99)
  :net(ninputs,nhidden,false,false,MLP::Loss::L1,MLP::RMSProp{mu,mdecay})
  {
  }

  double Correction(double prediction,std::span<const double>features) {
    base=prediction;
    scale=rho+err_ma.Get();

    // Previous prediction errors
    layer_in.Add(e0,scale);
    layer_in.Add(e1,scale);

    // Successive backward differences
    double d=base;
    for(int i=0;i<order;i++) {
      d-=previous[i];
      layer_in.Add(d);
    }
    for (const double v:features)
      layer_in.Add(v);
    
    layer_in.Finalize();
    return scale*net.Predict(layer_in.State());
  }

  double Predict(double prediction,std::span<const double>features={})
  {
    return prediction+Correction(prediction,features);
  }

  void Update(double sample) {
    const double error=sample-base;
    net.Update(error/scale);

    // Update prediction error history
    e1=e0;
    e0=error;
    err_ma.Update(std::abs(error));

    // store backward difference from actual samples
    double d=sample;
    for(int i=0;i<order;i++) {
      const double last=previous[i];
      previous[i]=d;
      d-=last;
    }
  }
};

#endif


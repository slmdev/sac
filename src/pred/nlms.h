#ifndef NLMS_H
#define NLMS_H

#include <cmath>
#include "../global.h"
#include "../common/histbuf.h"
#include "../common/math.h"

class NLMS
{
  public:
    NLMS(int n,double mu,
                double mu_shape=0.0,double pow_decay=0.8)
    :n(n),mu(mu),
    w(n),mutab(n),powtab(n)
    {
      const double r=std::exp(-mu_shape/n);

      sum_powtab=0.0;
      for (int i=0;i<n;i++) {
         powtab[i]=1.0/(pow(1+i,pow_decay));
         sum_powtab+=powtab[i];

         mutab[i]=std::pow(r,i);
      }
    }
    double Predict(span_cf64 x)
    {
      return (pred=slmath::dot(x,w));
    }
    void Update(span_cf64 x,double val)
    {
      const double err=val-pred;
      const double spow=slmath::calc_s2pow(x,powtab);
      const double denom=std::max(spow,err*err)+SACCfg::NLMS_POW_EPS;
      const double wgrad=mu*err*sum_powtab/denom;

      for (int i=0;i<n;i++) {
        w[i]+=mutab[i]*(wgrad*x[i]);
        if constexpr(SACCfg::NLMS_CLAMPW)
          w[i]=std::clamp(w[i],-SACCfg::NLMS_SCALE,SACCfg::NLMS_SCALE);

      }
    };
  protected:
    int n;
    double mu;
    std::vector<double,align_alloc<double>> w,mutab,powtab;
    double sum_powtab;
    double pred=0;
};

//composition
class NLMS_Stream {
  NLMS filter;
  RollBuffer2<double> hist;
public:
  NLMS_Stream(int n,double mu,
              double shape=0.0,
              double pow_decay=0.8)
  :filter(n,mu,shape,pow_decay),
   hist(n)
  {
  }
  double Predict()
  {
    return filter.Predict(hist.get_span());
  }

  void Update(double val)
  {
    filter.Update(hist.get_span(),val);
    hist.push(val);
  }
};

//Centered NLMS for LTP and Stereo
class NLMSCenter {
  public:
    enum class DecayType {Pow,Rat};
    //decay = mu-decay over abs(i-radius)
    //kappa=regularization strength with step=mu*e/(pow+kappa*e*e)
    NLMSCenter(int n,int center,double mu,DecayType decay_type=DecayType::Pow,double mu_shape=0.20,double kappa=0.20,double eps=100.0)
    :n(n),mu(mu),kappa(kappa),eps(eps)
    {
      if (n<=0 || center<0 || center>=n)
        throw std::invalid_argument("require 0 <= center < n");
      w.resize(n);
      gain.resize(n);
      const double r=std::exp(-mu_shape/n);
      for (int i=0;i<n;i++) {
        const int d=std::abs(i-center);
        switch (decay_type)
        {
          case DecayType::Pow:
            gain[i]=std::pow(r,d);
            break;
          case DecayType::Rat:
            gain[i]=1.0/(1.0+mu_shape*d/n);
            break;
        }
      }
    }
    //expects shifted input span
    double Predict(span_cf64 x)
    {
      return (pred=slmath::dot(x,w));
    }
    void Update(span_cf64 x,double target)
    {
      //input power^2
      double pow=slmath::dot(x,x);
      UpdateScaled(x,target-pred,pow,1.0);
    }
    void UpdateScaled(span_cf64 x,double error,double power,double scale)
    {
      //update filter weights
      const double denom=eps+scale*scale*power+kappa*(error*error);
      const double error_step=mu*error*scale/denom;
      for (int i=0;i<n;i++)
        w[i]+=error_step*gain[i]*x[i];
    }
  private:
    int n;
    double mu,kappa,eps;
    double pred=0.0;
    std::vector<double> w,gain;
};

struct VectorSquash {
  static double Gain(double rms,double s)
  {
    return s/(s+rms);
  }
};

struct VectorRMSNorm {
  static double Gain(double rms,double s)
  {
    return s/std::sqrt(s*s+rms*rms);
  }
};

template<class Norm>
class NLMSNormalized {
  NLMSCenter filter;
  RunSumEMA amplitude;

  double power=0.0;
  double scale=1.0;
  double pred=0.0;

public:
  NLMSNormalized(NLMSCenter filter,double alpha)
  :filter(std::move(filter)),
   amplitude(alpha)
  {}

  double Predict(span_cf64 x)
  {
    power=slmath::dot(x,x);

    const double rms=std::sqrt(power/x.size());
    const double s=1.0+amplitude.Get();

    scale=Norm::Gain(rms,s);
    amplitude.Update(rms);
    return (pred=scale*filter.Predict(x));
  }

  void Update(span_cf64 x,double target)
  {
    filter.UpdateScaled(x,target-pred,power,scale);
  }
};

#endif


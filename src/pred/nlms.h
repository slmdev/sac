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

//Centered NLMS for LTP
class NLMSCenter {
  public:
    enum class DecayType {Pow,Rat};
    //decay = mu-decay over abs(i-radius)
    //kappa=regularization strength with step=mu*e/(pow+kappa*e*e)
    NLMSCenter(int n,int center,double mu,DecayType decay_type=DecayType::Pow,double mu_decay=0.70,double kappa=0.20,double eps=100.0)
    :n(n),center(center),
     mu(mu),kappa(kappa),eps(eps)
    {
      if (n<=0 || center<0 || center>=n)
        throw std::invalid_argument("require 0 <= center < n");
      w.resize(n);
      gain.resize(n);
      for (int i=0;i<n;i++) {
        const int d=std::abs(i-center);
        switch (decay_type)
        {
          case DecayType::Pow:
            gain[i]=std::pow(mu_decay,d);
            break;
          case DecayType::Rat:
            gain[i]=1.0/(1.0+mu_decay*d);
            break;
        }
      }
    }
    double Predict(const double *input)
    {
      const span_cf64 x{input-center,w.size()};
      return (pred=slmath::dot(x,w));
    }
    void Update(const double *input,double target)
    {
      const double *x=input-center;
      //input power^2
      double pow=0.0;
      for (int i=0;i<n;i++)
        pow+=x[i]*x[i];
      //update filter weights
      const double error=target-pred;
      const double denom=eps+pow+kappa*(error*error);
      const double error_step=mu*error/denom;
      for (int i=0;i<n;i++)
        w[i]+=error_step*gain[i]*x[i];
    }
  private:
    int n,center;
    double mu,kappa,eps;
    double pred=0.0;
    std::vector<double> w,gain;
};


#endif


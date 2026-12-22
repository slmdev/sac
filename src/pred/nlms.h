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

//Symmetric version for LTP
class NLMSLag {
  static constexpr bool pow_decay=true;
  static constexpr double epsilon=100.0;
  //mu-decay over abs(i-radius)
  static constexpr double g_decay=0.70;
  //regularization step=mu*e/(pow+g_kappa*e*e)
  static constexpr double g_kappa=0.20;
  public:
    NLMSLag(int n,double mu)
    :n(n),radius(n/2),mu(mu)
    {
      if (n%2!=1)
        throw std::invalid_argument("filter length must be odd\n");

      w.resize(n);
      gain.resize(n);

      for (int i=0;i<n;i++) {
        const int d=std::abs(i-radius);
        if constexpr(pow_decay)
          gain[i]=pow(g_decay,d);
        else //linear
          gain[i]=1.0/(1.0+g_decay*d);
      }
    }
    double Predict(const double *input)
    {
      const span_cf64 x{input-radius,w.size()};
      return (pred=slmath::dot(x,w));
    }
    void Update(const double *input,double target)
    {
      const double *x=input-radius;
      //input power^2
      double pow=epsilon;
      for (int i=0;i<n;i++)
        pow+=x[i]*x[i];
      //update filter weights
      const double error=target-pred;
      const double denom=pow+g_kappa*(error*error);
      const double error_step=mu*error/denom;
      for (int i=0;i<n;i++)
        w[i]+=error_step*gain[i]*x[i];
    }
  private:
    int n,radius;
    double mu;
    double pred=0.0;
    std::vector<double> w,gain;
};

#endif


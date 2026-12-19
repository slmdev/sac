#ifndef NLMS_H
#define NLMS_H

#include "../global.h"
#include "../common/histbuf.h"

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
      pred=slmath::dot(x,w);
      return pred;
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

#endif


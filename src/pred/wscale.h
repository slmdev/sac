#ifndef SCALE_H
#define SCALE_H

#include <algorithm>
#include <cmath>

// scale adaption y=a*p
// using 1D weighted least squares + regularization towards unity
// weighting w=(floor + |error|)^beta_pow
class AdaptiveScaleZ {
  static constexpr double floor=0.5;
  static constexpr double max_scale=1.5;
  static constexpr double eps=1E-8;

  double lambda,beta_pow,rho;
  double xx=0.0,xy=0.0,px=0.0,pm=0.0;
  public:
    AdaptiveScaleZ(double lambda,double beta_pow=0.0,double rho=0.0)
    :lambda(lambda),beta_pow(beta_pow),rho(rho)
    {
    }
    void Reset() {
      xx=xy=px=pm=0.0;
    }
    double Predict(double pred)
    {
      px=pred;
      const double scale=std::clamp(
        (xy+rho*xx)/((1.0+rho)*xx+eps),
        0.0,max_scale);
      pm=scale*px;
      return pm;
    }
    void Update(double val) {
      const double error=std::abs(val-pm);
      // generalized IRLS step, beta_pow=0->L2, beta_pow=1->L1
      const double c=std::pow(error+floor,-beta_pow);
      UpdateCov(val,c);
    }
   private:
    //same update as in OLS
    void UpdateCov(double val,double c) {
      const double ff=(1.0-lambda)*c;
      xy=lambda*xy+ff*(px*val);
      xx=lambda*xx+ff*(px*px);
    }
};

#endif


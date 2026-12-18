#ifndef SCALE_H
#define SCALE_H

#include <algorithm>
#include <cmath>
#include "../common/utils.h"

// scale adaption y=a*p
// using 1D weighted least squares + regularization towards unity
// weighting w=(floor + |error|)^beta_pow
class AdaptiveScale {
  static constexpr double max_scale=1.5;
  static constexpr double eps=1E-8;

  double lambda,rho,beta_pow,beta_floor;
  double xx=0.0,xy=0.0,px=0.0,pm=0.0;
  public:
    AdaptiveScale(double lambda,double rho=0.0,double beta_pow=0.0,double beta_floor=0.5)
    :lambda(lambda),rho(rho),
     beta_pow(beta_pow),beta_floor(beta_floor)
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
      const double c=std::pow(error+beta_floor,-beta_pow);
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

class AdaptiveProjection {
  static constexpr double eps=1E-8;

  double saved=0.0;
  double total=0.0;
  double lambda,scale;
public:
  AdaptiveProjection(double lambda,double scale=2.0)
  :lambda(lambda),scale(scale)
  {

  }
  double Predict(double pred) const
  {
    const double gain=std::clamp(
      scale*saved/(total+eps),0.0,1.0);
    return gain*pred;
  }

  void Update(double pred,double target)
  {
    const double improvement=
      std::abs(target)-std::abs(target-pred);

    saved=lambda*saved+improvement;
    total=lambda*total+std::abs(pred);
  }
};

#endif


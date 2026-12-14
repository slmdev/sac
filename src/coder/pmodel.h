#ifndef PMODEL_H
#define PMODEL_H

#include <cmath>
#include "../global.h"
#include "../common/histbuf.h"
#include "../model/bitmodel.h"

//multiplicative correction model for standard laplace
class ScaleModel {
  static constexpr double MAX_LOG_STEP=0.5;
  static constexpr double MAX_BIAS=0.75;
  static constexpr double MAX_CORR=20.0;
  static constexpr double MEAN_EPS=1E-8;
public:
  ScaleModel(double scale_rate=0.001,double bias_rate=1E-4)
  :scale_rate(scale_rate),bias_rate(bias_rate)
  {}
  void Begin(double corr_retention=0.95,double bias_retention=0.5)
  {
    if (corr_retention<1.0)
      corr *= corr_retention;
    if (bias_retention<1.0)
      bias *= bias_retention;
  }
  int Predict(double mean, uint32_t plane)
  {
    const double base_mean=mean+MEAN_EPS;
    const double denom=base_mean*std::exp(corr);
    //r = std::pow(plane / (mean*c+MEAN_EPS),0.75);
    r = static_cast<double>(plane)/denom;
    const double t = std::exp(-r+bias);
    ps = t / (1.0 + t);
    return std::clamp(
      static_cast<int>(std::lround(ps*PSCALE)),1,PSCALEm);
  }
  void Update(int bit)
  {
    const double error = (bit-ps);
    if (scale_rate>0.0) corr = std::clamp(corr+std::clamp(scale_rate*error*r,-MAX_LOG_STEP,MAX_LOG_STEP),-MAX_CORR,MAX_CORR);
    if (bias_rate>0.0) bias = std::clamp(bias+bias_rate*error,-MAX_BIAS,MAX_BIAS);
  }
private:
  double ps=0.0;
  double corr=0.0,r=0.0,bias=0.0;
  double scale_rate,bias_rate;
};

class SignModel {
  static constexpr int N = 4096;
  static constexpr double RATE = 0.015/double(N);
  static constexpr double LOGIT_MAX=6.0;
  static constexpr double AMPLITUDE_MAX=4.0;
  static constexpr double BETA=0.5;
  static constexpr double HALF_BETA=BETA/2.0;
  static constexpr double INV_PSCALE=1.0/BM::PSCALE;

  bool refine = false;
  double amplitude = 0.0;
  int p1 = BM::PSCALEh;
public:
  SignModel():past(N),weights(N){};
  int Predict(int prefix,double mean)
  {
    refine = prefix != 0;
    if (!refine)
      return BM::PSCALEh;

    amplitude = std::min(AMPLITUDE_MAX,
      (2.0*prefix+BETA)/(mean + HALF_BETA));

    const double dot = slmath::dot(weights,past.get_span());
    const double z = std::clamp(amplitude*dot,-LOGIT_MAX,LOGIT_MAX);

    p1 = myDomain.Inv(static_cast<int>(std::lround(z * BM::LSCALE)));
    return p1;
  }
  void Update(int bit)
  {
    double x=0.0;
    if (refine) {
      const double error = bit - double(p1)*INV_PSCALE;
      const double step = RATE * error * amplitude;
      for (int j=0;j<N;j++)
          weights[j] += step * past[j];
      x=double(2*bit-1)*amplitude;
    }
    past.push(x);
  }
private:
  RollBuffer2<double> past;
  std::vector<double,align_alloc<double>> weights{};
};

namespace LaplaceModel
{
    inline int PredictLogit(double mean,uint32_t plane,double rho)
    {
      const double h=static_cast<double>(plane);
      const double z=-h/(mean+rho*h);
      const int zlog=std::lround(std::clamp(z*BM::LSCALE,
      static_cast<double>(BM::DMIN),static_cast<double>(BM::DMAX)));
      return zlog;
    }
};

template <int NBits,int LogitMax=BM::LOGITMAX>
class ProbModel {
  public:
   // x is a fixed-point logit: real logit = x / LSCALE.
    static inline int LaplaceLogitBin(int x)
    {
      constexpr int lo = -LogitMax*BM::LSCALE;
      constexpr int hi = 0; //p_laplace is always <= 0.5
      constexpr int nbins=1<<NBits;
      x = std::clamp(x, lo, hi);
      return std::min(nbins-1,((x-lo)*nbins)/(hi - lo));
    }
    static inline int LogitBin(int x)
    {
      constexpr int kscale=LogitMax*BM::LSCALE;
      constexpr int lo = -kscale;
      constexpr int hi = kscale;
      constexpr int nbins=1<<NBits;
      x = std::clamp(x, lo, hi);
      return std::min(nbins-1,((x-lo)*nbins)/(hi - lo));
    }
};

#endif


#ifndef PMODEL_H
#define PMODEL_H

#include <cmath>
#include "../global.h"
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
  static constexpr int taps = 512;
  static constexpr double rate = 0.000025;
  static constexpr double logit_max=6.0;
  static constexpr double ema_rate=32.0;
  static constexpr double amp_saturation=4.0;

  std::array<double,taps> weights{};
  std::array<double,2*taps> past{};

  int pos = 0;
  bool refine = false;

  double mean = 1.0;
  double amplitude = 0.0;

  int p1 = BM::PSCALEh;

public:

  int Predict(int prefix)
  {
    mean += (2.0*prefix - mean) / ema_rate;
    amplitude = std::min(amp_saturation,(2.0*prefix+0.5)/(mean + 0.5));

    refine = prefix != 0;
    if (!refine)
      return BM::PSCALEh;

    double dot = 0.0;
    for (int j=0; j<taps; j++)
        dot += weights[j] * past[pos+j];
    const double z = std::clamp(amplitude*dot,-logit_max,logit_max);
    p1 = myDomain.Inv(static_cast<int>(std::lround(z * BM::LSCALE)));
    return p1;
  }

  void Update(int bit)
  {
    if (refine) {
      const double error = bit - double(p1)/BM::PSCALE;
      const double step = rate * error * amplitude;
      for (int j=0;j<taps;j++)
          weights[j] += step * past[pos+j];
    }

    const double x = (refine || bit)?(2*bit-1)*amplitude:0.0;
    past[pos] = past[pos+taps] = x;
    pos = (pos+1) % taps;
  }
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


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

  static constexpr std::array<int,3> lengths{16,128,4096};
  static constexpr std::size_t MAX_LENGTH=lengths.back();

  static constexpr double ETA=0.04;
  static constexpr double LOGIT_MAX=6.0;
  static constexpr double AMPLITUDE_MAX=4.0;
  static constexpr double BETA=0.5;

  struct Expert {
    std::vector<double,align_alloc<double>> w;
    double eta=0.0;
  };

  RollBuffer2<double> past{MAX_LENGTH};
  std::array<Expert,lengths.size()> experts;
  LogMixer mixer{int(lengths.size())};
  std::array<int,lengths.size()> p{};

  std::array<double,lengths.size()> sums{};
  double amplitude=0.0;
public:
  SignModel()
  {
    for (std::size_t i=0;i<experts.size();++i) {
      std::size_t flen=lengths[i];
      experts[i].w.resize(flen);
      experts[i].eta = ETA/flen;
    }
  }

  // The filter outputs depend only on previous samples. Reuse them
  // across all hypothetical magnitudes of this sample.
  void Prepare() {
    const auto hist=past.get_span();
    for (std::size_t i=0;i<experts.size();++i)
      sums[i]=slmath::dot(experts[i].w,hist.first(experts[i].w.size()));
  }

  int Predict(int prefix,double mean) {
    if (prefix) Prepare();
    return At(prefix,mean);
  }

  int At(double prefix,double mean) {
    if (!prefix) {
      amplitude=0.0;
      return BM::PSCALEh;
    }
    amplitude=std::min(AMPLITUDE_MAX,(2.0*prefix+BETA)/(mean+BETA/2.0));
    for (std::size_t i=0;i<experts.size();++i) {
      const double sum=sums[i];
      const double z=std::clamp(amplitude*sum,-LOGIT_MAX,LOGIT_MAX);
      p[i]=myDomain.Inv(int(std::lround(z*BM::LSCALE)));
    }
    return mixer.Predict(p);
  }

  void Update(int bit,int mix_rate)
  {

    if (amplitude!=0.0) {

      mixer.Update(bit,mix_rate);

      const double *x=past.data();
      for (std::size_t i=0;i<experts.size();i++)
      {
        auto &e=experts[i];
        //1.0/(1.0+std::exp(-e.z));
        const double prob=p[i]/double(BM::PSCALE);
        const double step=e.eta*(bit-prob)*amplitude;

        double *w=e.w.data();
        const std::size_t n=e.w.size();
        for (std::size_t j=0;j<n;++j)
          w[j]+=step*x[j];
      }
    }
    past.push(bit?amplitude:-amplitude);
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


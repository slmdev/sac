#ifndef LTP_H
#define LTP_H


#include <cstdint>
#include <limits>
#include <span>
#include <vector>
#include <array>
#include "refmodel.h"
#include "lagsearch.h"
#include "wscale.h"

//Long Term Prediction
//candidates are matched using sign-correlations over a window W using a hash-chain
class LTP {
  // Lag detection
  static constexpr int WSIZE=LagSearch::window;
  static constexpr int WMASK=WSIZE-1;

  //candidate selection
  enum class Corr {Waveform,Target,GeoMean};
  static constexpr Corr corr_type=Corr::GeoMean;
  static constexpr int num_filters=4;
  static constexpr double replace_rerank=0.01;

  static constexpr double epsilon=100.0;
  static_assert(num_filters>0);
  static_assert(LagSearch::min_lag>LagModel::radius);

  using Selected=std::array<int,num_filters>;
  public:
    LTP(double nlms_mu,double wls_lambda);
    double Predict();
    void Select(const LagSearch::CandidatesLag &candidates);
    void Update(double val_ref,double val_target);
    std::size_t Size() const
    {
      return src.size();
    }
    Selected ActiveLags() const 
    {
      Selected lags{};
      for (std::size_t i=0;i<active.size();++i)
        lags[i]=active[i].lag;
      return lags;
    }  
  private:
    double DirectScore(int start,int d) const;
    LTP::Selected Rerank(const LagSearch::CandidatesLag &candidates) const;

    std::vector<double> src;
    std::vector<LagModel> active;
    std::array<double,WSIZE> ptarget{};
    AdaptiveScale adapt_scale;

    double mu,lambda;
    int t=0;
};

#endif


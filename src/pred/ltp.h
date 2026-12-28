#ifndef LTP_H
#define LTP_H


#include <cstdint>
#include <limits>
#include <vector>
#include <array>
#include "refmodel.h"
#include "lagindex.h"
#include "wscale.h"

//Long Term Prediction
//candidates are matched using sign-correlations over a window W using a hash-chain
class LTP {
  // Lag detection
  static constexpr int WSIZE=LagIndex::window;
  static constexpr int WMASK=WSIZE-1;
  static constexpr int step=LagIndex::interval; //lag-search interval

  //candidate selection
  enum class Corr {Waveform,Target,GeoMean};
  static constexpr Corr corr_type=Corr::GeoMean;
  static constexpr int num_filters=4;
  static constexpr int num_candidates=4*num_filters;
  static constexpr int exit_margin=WSIZE/8;
  static constexpr int replace_margin=0;
  static constexpr double replace_rerank=0.01;

  static constexpr double epsilon=100.0;

  // Derived constants
  static constexpr int word_bits=
    std::numeric_limits<uint64_t>::digits; //64
  static constexpr int word_mask=word_bits-1;//63
  static constexpr int num_words=WSIZE/word_bits;//16

  static_assert(num_filters>0);
  static_assert(num_candidates>=num_filters);
  static_assert(step>0 && step%word_bits==0);
  static_assert(WSIZE>0 && WSIZE%word_bits==0);
  static_assert(LagIndex::min_lag>LagModel::radius);

  struct Candidate {
    int lag=0;
    int score=0;
  };
  using Candidates=std::array<Candidate, num_candidates>;
  public:
    LTP(double nlms_mu,double wls_lambda,double min_corr);
    double Predict(const LagIndex &index);
    void Update(double val,double val_ref);
  private:
    void SearchLag(const LagIndex& index);
    void TestLag(int d,int start,Candidates& best,bool is_active=false) const;
    double DirectScore(int start,int d) const;
    void Rerank(int start,Candidates &best) const;
    int SignCorrelation(int start,int d) const;

    std::vector<uint64_t> signs;//packed signs
    std::vector<double> src;
    std::vector<LagModel> active;
    std::array<double,WSIZE> ptarget{};
    AdaptiveScale adapt_scale;

    double mu,lambda;
    int min_score;
    int t=0;
};

#endif


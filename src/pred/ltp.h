#ifndef LTP_H
#define LTP_H


#include <cstdint>
#include <limits>
#include <vector>
#include <array>
#include "lagmodel.h"
#include "wscale.h"

//Long Term Prediction
//candidates are matched using sign-correlations over a window W using a hash-chain
class LTP {
  static constexpr bool rotate_anchors=true;

  // Lag detection
  static constexpr int WBITS=10;//correlation and initialization window
  static constexpr int WSIZE=1<<WBITS;
  static constexpr int WMASK=WSIZE-1;
  static constexpr int step=128; //lag-search interval
  static constexpr int hash_bits=15;
  static constexpr int anchor_spacing=16; //distance between queries
  static constexpr int chain_depth=64; //max matches per anchor
  static constexpr int neighbor_depth=4;//max matches for hamming distance 1
  static constexpr int neighbor_depth2=2;//hamming distance 2
  static constexpr int min_lag=32;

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
  static constexpr int hash_size=1<<hash_bits;
  static constexpr int hash_mask=hash_size-1;
  static constexpr int word_bits=
    std::numeric_limits<uint64_t>::digits; //64
  static constexpr int word_mask=word_bits-1;//63
  static constexpr int num_words=WSIZE/word_bits;//16

  static_assert(num_filters>0);
  static_assert(num_candidates>=num_filters);
  static_assert(step%word_bits==0);
  static_assert(WSIZE>0 && WSIZE%word_bits==0);
  static_assert(min_lag>LagModel::radius);
  static_assert(hash_bits>0 && hash_bits<31);
  static_assert(step>0 && anchor_spacing>0);

  struct Candidate {
    int lag=0;
    int score=0;
  };

  public:
    using Candidates=std::array<Candidate, num_candidates>;
    LTP(double nlms_mu,double wls_lambda,double min_corr);
    double Predict();
    void Update(double val,double val_ref);
  private:
    void TestLag(int d,int start,Candidates& best,bool is_active=false) const;
    double DirectScore(int start,int d) const;
    void Rerank(int start,Candidates &best) const;
    void WalkChain(int start,int k,int j,int depth,Candidates& best);
    int SignCorrelation(int start,int d) const;
    void SearchLag();
    std::vector<int> head;
    std::vector<int> prev;

    std::vector<uint64_t> signs;//packed signs
    std::vector<double> src;

    std::vector<LagModel> active;
    std::array<double,WSIZE> ptarget{};
    AdaptiveScale adapt_scale;

    double mu,lambda;
    int min_score;
    uint64_t bits=0;

    int t=0;
};

#endif


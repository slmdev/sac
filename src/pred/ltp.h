#ifndef LTP_H
#define LTP_H


#include <cstdint>
#include <limits>
#include <vector>
#include <array>
#include "wscale.h"
#include "../common/utils.h"

//Long Term Prediction
//candidates are matched using sign-correlations over a window W using a hash-chain
class LTP {
  static constexpr bool rotate_anchors=true;
  static constexpr bool pow_decay=true;

  // Lag detection
  static constexpr int W=1024; //correlation and initialization window
  static constexpr int step=128; //lag-search interval
  static constexpr int hash_bits=14;
  static constexpr int chain_depth=64; //maximum matches per anchor
  static constexpr int anchor_spacing=16; //distance between queries
  static constexpr int neighbor_depth=4;//max sub-chain depth for hamming distance1
  static constexpr int neighbor_depth2=2;//depth for hamming distance2
  static constexpr int min_lag=32;

  //candidate selection
  static constexpr double loss_decay=31.0/32.0;
  static constexpr int num_filters=4;
  static constexpr int exit_margin=W/8;
  static constexpr int replace_margin=0;

  // NLMS filter
  static constexpr int taps=13;
  static constexpr int radius=taps/2;
  static constexpr double epsilon=100.0;
  static constexpr double g_decay=0.70; //mu-decay over abs(i-radius)
  static constexpr double g_kappa=0.20; //regularization step=mu*e/(pow+g_kappa*e*e)

  // Derived constants
  static constexpr int hash_size=1<<hash_bits;
  static constexpr int hash_mask=hash_size-1;
  static constexpr int word_bits=
    std::numeric_limits<uint64_t>::digits; //64
  static constexpr int word_mask=word_bits-1;//63
  static constexpr int num_words=W/word_bits;//16

  static_assert(step%word_bits==0);
  static_assert(taps>0 && taps%2==1);
  static_assert(W>0 && W%word_bits==0);
  static_assert(min_lag>radius);
  static_assert(hash_bits>0 && hash_bits<31);
  static_assert(step>0 && anchor_spacing>0);

  struct Filter {
    int lag;
    std::array<double,taps> w{};
    RunSumEMA mae{loss_decay};
    explicit Filter(int d):lag(d){}
  };

  struct Candidate {
    int lag=0;
    int score=0;
  };

public:
  using Candidates=std::array<Candidate, num_filters>;
  LTP(double mu,double min_corr);
  double Predict();
  void Update(double val,double val_ref);
private:
  void TestLag(int d,int start,Candidates& best,bool is_active=false) const;
  void WalkChain(int start,int k,int j,int depth,Candidates& best);
  int SignCorrelation(int start,int d) const;
  double PredictLMS(const Filter &f,int k) const;
  void UpdateLMS(Filter &f,int k,double target);
  void SearchLag();
  std::vector<int> head;
  std::vector<int> prev;

  std::vector<uint64_t> signs;//packed signs
  std::vector<double> src;
  std::array<double,taps>gain{};

  std::vector<Filter> active;
  std::array<double,W> ptarget{};
  AdaptiveScale adapt_scale;

  double mu;
  int min_score;
  uint64_t bits=0;

  int t=0;
};

#endif


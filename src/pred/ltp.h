#ifndef LTP_H
#define LTP_H

#include <cstdint>
#include <limits>
#include <vector>

class LTP {
  static constexpr bool rotate_anchors=true;
  static constexpr bool mu_decay=true;

  // Lag detection
  static constexpr int W=1024; //correlation and initialization window
  static constexpr int step=128; //lag-search interval
  static constexpr int phases=W/step;
  static constexpr int hash_bits=14;
  static constexpr int chain_depth=64; //maximum matches per anchor
  static constexpr int anchor_spacing=16; //distance between queries
  static constexpr int min_lag=48;
  static constexpr double min_corr=0.17;
  static constexpr int min_score=static_cast<int>(min_corr*W+0.5);

  // NLMS filter
  static constexpr int taps=13;
  static constexpr int radius=taps/2;
  static constexpr double epsilon=100.0;

  // Derived constants
  static constexpr int hash_size=1<<hash_bits;
  static constexpr int hash_mask=hash_size-1;
  static constexpr int word_bits=
    std::numeric_limits<uint64_t>::digits;

  static_assert(taps>0 && taps%2==1);
  static_assert(W>0 && W%word_bits==0);
  static_assert(min_lag>radius);
  static_assert(hash_bits>0 && hash_bits<31);
  static_assert(step>0 && anchor_spacing>0);

public:
  LTP(double mu);
  double Predict();
  void Update(double val);
private:
  double PredictLMS(int k) const;
  void UpdateLMS(int k,double target);
  void SearchLag();
  std::vector<int> head;
  std::vector<int> prev;

  std::vector<uint64_t> signs;
  std::vector<double> src;
  std::vector<double> w;

  double mu;
  uint64_t bits=0;

  int t=0;
  int lag=0;
};


#endif

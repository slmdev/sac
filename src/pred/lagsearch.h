#ifndef LAGSEARCH_H
#define LAGSEARCH_H

#include <vector>
#include <array>
#include <span>
#include <cstdint>
#include <cassert>
#include <limits>

class LagSearch {
  static constexpr bool rotate_anchors=true;
  static constexpr int num_candidates=32;

  static constexpr int WBITS=10;
  static constexpr int WSIZE=1<<WBITS;
  static constexpr int WMASK=WSIZE-1;

  static constexpr int hash_bits=15;
  static constexpr int hash_size=1<<hash_bits;
  static constexpr int hash_mask=hash_size-1;


  static constexpr int anchor_spacing=16;
  static constexpr int chain_depth=64;
  static constexpr int neighbor_depth=4;
  static constexpr int neighbor_depth2=2;

  static constexpr int exit_margin=WSIZE/8;
  static constexpr int replace_margin=0;

  // Derived constants
  static constexpr int word_bits=
    std::numeric_limits<uint64_t>::digits; //64
  static constexpr int word_mask=word_bits-1;//63
  static constexpr int num_words=WSIZE/word_bits;//16

  static_assert(hash_bits>0 && hash_bits<=16);
  static_assert(anchor_spacing>0);
  struct Candidate {
    int lag=0;
    int score=0;
  };
  using Ranked=std::array<Candidate,num_candidates>;
public:
  using CandidatesLag=std::array<int, num_candidates>;

  static constexpr int window=WSIZE;
  static constexpr int interval=128;
  static constexpr int min_lag=32;

  static_assert(interval>0 && interval%word_bits==0);
  static_assert(WSIZE>0 && WSIZE%word_bits==0);

  LagSearch(int max_radius,double min_corr);

  CandidatesLag Search(std::span<const int> active={}) const;

  void Update(double sample);

  bool SearchDue() const
  {
    const auto t=prev.size();
    return t>=WSIZE && t%interval==0;
  }

  std::size_t Size() const
  {
    return prev.size();
  }
private:
  void TestLag(int d,int start,Ranked& best,bool is_active=false) const;
  int SignCorrelation(int start,int d) const;
  void WalkChain(int k,int j,int depth,int start,Ranked &best) const;

  std::vector<int> head,prev;
  // Ring buffer for anchor fingerprints
  std::array<std::uint16_t,WSIZE> keys{};
  std::vector<uint64_t> signs;//packed signs
  int key=0;
  int max_radius,min_score;
};

#endif

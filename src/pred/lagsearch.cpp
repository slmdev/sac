#include <algorithm>
#include <bit>
#include <cmath>
#include "lagsearch.h"

#include <iostream>

LagSearch::LagSearch(int max_radius,double min_corr)
:head(hash_size,-1),
 max_radius(max_radius),
 min_score(static_cast<int>(min_corr*WSIZE+0.5))
{
}

void LagSearch::Update(double sample)
{
  const int t=static_cast<int>(prev.size());
  const uint64_t sign=sample>0;

  key=((key<<1)|sign)&hash_mask;
  keys[t&WMASK]=static_cast<std::uint16_t>(key);

  prev.push_back(head[key]);
  head[key]=t;

  const int shift = t & word_mask;
  if (shift==0)
    signs.push_back(0);
  signs.back()|=sign<<shift;
}

int LagSearch::SignCorrelation(int start,int d) const
{
  const int ia=start/word_bits;
  const int ib=(start-d)/word_bits;
  const int shift=(start-d)&word_mask;

  const uint64_t *a=&signs[ia];
  const uint64_t *b=&signs[ib];

  uint64_t diff=0;
  for (int i=0;i<num_words;i++) {
    const uint64_t v=shift
      ? (b[i]>>shift)|(b[i+1]<<(word_bits-shift))
      : b[i];
    //linear weighted
    diff+=uint64_t(i+1)*std::popcount(a[i]^v);
  }
  constexpr int max_sum = word_bits*num_words*(num_words+1)/2;
  const int sum=max_sum - 2*int(diff);
  return 2*std::abs(sum)/(num_words+1);
}

void LagSearch::TestLag(int d,int start,Ranked& best,bool is_active) const
{
  assert(d>=min_lag && d<=start-max_radius);
  
  int s=SignCorrelation(start,d);

  //lower threshold
  if (s<=min_score-(is_active?exit_margin:0))
    return;
  //and bonus for existing lags
  s+=is_active?replace_margin:0;
  //reject if worse than current worst
  if (s<=best.back().score)
    return;

  //d is already a candidate
  if (std::ranges::any_of(best,
      [d](const auto& c){return c.lag==d;}))
    return;

  //insert into descending order
  int i=num_candidates-1;
  while (i>0 && s>best[i-1].score) {
    best[i]=best[i-1];
    --i;
  }
  best[i]={d,s};
}

void LagSearch::WalkChain(int k,int j,int depth,int start,Ranked &best) const
{
  int max_lag=start-max_radius;
  // Skip entries newer than the minimum lag
  while (j>=0 && k-j<min_lag) {
    j=prev[j];
  }

  while (j>=0 && depth>0)
  {
    const int d=k-j;
    if (d>max_lag)
      break;

    TestLag(d,start,best);

    if (--depth==0)
      break;

    j=prev[j];
  }
}

LagSearch::CandidatesLag LagSearch::Search(std::span<const int> active) const
{
  const int t = static_cast<int>(prev.size());
  const int start = t-WSIZE;

  Ranked best{};

  for (int d:active) {
    if (!d)
      break;
    TestLag(d,start,best,true);      
  }

  int kstart=start+anchor_spacing-1;

  if constexpr(rotate_anchors) {
    const int phase=((t/interval)*7)%anchor_spacing;
    kstart-=phase;
  }

  // Search exact and neighboring fingerprints
  for (int k=kstart;k<t;k+=anchor_spacing)
  {
    // Exact fingerprint
    WalkChain(k,prev[k],chain_depth,start,best);

    if (k<hash_bits-1)
      continue;

    const int anchor=keys[k&WMASK];

    // Hamming distance 1
    for (int i=0;i<hash_bits;i++)
      WalkChain(k,head[anchor^(1<<i)],
                neighbor_depth,start,best);

    // Hamming distance 2
    for (int i=0;i<hash_bits;i++)
      for (int j=i+1;j<hash_bits;j++)
        WalkChain(k,head[anchor^(1<<i)^(1<<j)],
                  neighbor_depth2,start,best);
  }

  CandidatesLag result{};
  for (int i=0;i<num_candidates;i++)
    result[i]=best[i].lag;
  return result;
}


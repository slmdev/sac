#include <algorithm>
#include <bit>
#include <cmath>
#include <iostream>
#include "ltp.h"

LTP::LTP(double mu,double min_corr)
:head(hash_size,-1),
 w(taps),gain(taps),
 mu(mu*taps),
 min_score(static_cast<int>(min_corr*W+0.5))
{
  for (int i=0;i<taps;i++) {
    const int d=std::abs(i-radius);
    if constexpr(pow_decay)
      gain[i]=pow(g_decay,d);
    else //linear
      gain[i]=1.0/(1.0+g_decay*d);
  }
}

double LTP::Predict()
{
  if (t>=W && t%step==0)
    SearchLag();
  return lag ? PredictLMS(t) : 0.0;
}

void LTP::Update(double val)
{
  if (lag)
    UpdateLMS(t,val);

  bits = (bits<<1)|(val>0);
  int key=bits & hash_mask;
  prev.push_back(head[key]);
  head[key]=t++;
  signs.push_back(bits);
  src.push_back(val);
}

double LTP::PredictLMS(int k) const
{
  const double *x=&src[k-lag-radius];
  double sum=0;
  for (int i=0;i<taps;i++)
    sum+=w[i]*x[i];
  return sum;
}

void LTP::UpdateLMS(int k,double target)
{
  const double *x=&src[k-lag-radius];
  double pow=epsilon;
  for (int i=0;i<taps;i++)
    pow+=x[i]*x[i];
  const double error=target-PredictLMS(k);
  double error_step=mu*error/(pow+g_kappa*error*error);
  for (int i=0;i<taps;i++)
    w[i]+=error_step*gain[i]*x[i];
}

void LTP::SearchLag()
{
  int start=t-W;
  int dist=0;
  int score=min_score;

  auto test=[&](int d) {
    if (d<min_lag || d>start-radius)
      return;

    int diff=0;
    for (int k=start+word_bits-1;k<t;k+=word_bits)
      diff+=std::popcount(signs[k]^signs[k-d]);

    int s=std::abs(W-2*diff);
    if (s>score) {
      score=s;
      dist=d;
    }
  };

  //test previous lag
  test(lag);

  int kstart=start+anchor_spacing-1;
  if constexpr(rotate_anchors) {
    const int phase= //use stride coprime
      ((t/step)*7) % anchor_spacing;
    kstart-=phase;
  }

  // Search matching fingerprints
  for(int k=kstart;k<t;k+=anchor_spacing)
  {
    int j = prev[k];
    for (int dept=0;j>=0&&dept<chain_depth;j=prev[j]) {
      int d=k-j;
      if (d<min_lag) continue; //skip
      test(d);
      ++dept;
    }
  }
  //no change
  if (dist==lag)
    return;

  lag=dist;
  std::fill(w.begin(),w.end(),0.0);
  // init new filter from history
  if (lag)
    for (int k=start;k<t;k++)
      UpdateLMS(k,src[k]);
}

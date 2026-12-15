#include <algorithm>
#include <bit>
#include <cmath>
#include <iostream>
#include "ltp.h"

LTP::LTP(double mu)
:head(hash_size,-1),
 w(taps),mu(mu*taps)
{
};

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
  //double error_step=mu*error/(pow+2.0*error*error);
  double error_step=mu*error/(pow);
  for (int i=0;i<taps;i++) {
    if constexpr(mu_decay)
      w[i]+=error_step*x[i]/(1.0+std::abs(i-radius));
    else
      w[i]+=error_step*x[i];
  }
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
    const int phase=
        ((t/step)%phases)*(anchor_spacing/phases);
    kstart-=phase;
  }

  // Search matching fingerprints
  for(int k=kstart;k<t;k+=anchor_spacing)
  {
    int dept=0;
    int j = prev[k];
    while (j>=0 && dept<chain_depth) {
      test(k-j);
      j = prev[j];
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

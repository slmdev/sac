#include <algorithm>
#include <bit>
#include <cmath>
#include <iostream>
#include "ltp.h"
#include "blend.h"

LTP::LTP(double mu,double min_corr)
:head(hash_size,-1),
 mu(mu*taps),
 min_score(static_cast<int>(min_corr*W+0.5))
{
  active.reserve(num_filters);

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

  if (active.empty())
    return 0.0;

  std::vector<Blend4::Input> inputs;
  inputs.reserve(active.size());
  for (const auto &f:active) {
    inputs.push_back({PredictLMS(f,t),f.mae.Get()});
  }
  //return static blended prediction
  return Blend4::Predict(inputs,4.0);
}

void LTP::Update(double val)
{
  for (auto &f:active)
    UpdateLMS(f,t,val);

  bits = (bits<<1)|(val>0);
  int key=bits & hash_mask;
  prev.push_back(head[key]);
  head[key]=t++;
  signs.push_back(bits);
  src.push_back(val);
}

double LTP::PredictLMS(const Filter &f,int k) const
{
  const double *x=&src[k-f.lag-radius];
  double sum=0;
  for (int i=0;i<taps;i++)
    sum+=f.w[i]*x[i];
  return sum;
}

void LTP::UpdateLMS(Filter &f,int k,double target)
{
  const double *x=&src[k-f.lag-radius];
  double pow=epsilon;
  for (int i=0;i<taps;i++)
    pow+=x[i]*x[i];
  const double error=target-PredictLMS(f,k);
  //update filter performance
  f.mae.Update(std::abs(error));
  //update filter weights
  double error_step=mu*error/(pow+g_kappa*error*error);
  for (int i=0;i<taps;i++)
    f.w[i]+=error_step*gain[i]*x[i];
}


static constexpr auto contains = [](const auto& list, int lag) {
  return std::ranges::any_of(list, [lag](const auto& x) {return x.lag == lag;});
};

void LTP::TestLag(int d,int start,std::array<Candidate, num_filters>& best,bool is_active) const
{
  if (d < min_lag)
    return;
  if (d>start-radius)
    return;

  //d is already a candidate
  if (contains(best,d))
    return;

  int diff=0;
  for (int k=start+word_bits-1;k<t;k+=word_bits)
    diff+=std::popcount(signs[k]^signs[k-d]);

  int s=std::abs(W-2*diff);
  //lower threshold
  if (s<=min_score-(is_active?exit_margin:0))
    return;
  //and bonus for existing lags
  s+=is_active?replace_margin:0;
  //reject if worse than current worst
  if (s<=best.back().score)
    return;

  //insert into descending order
  int i=num_filters-1;
  while (i>0 && s>best[i-1].score) {
    best[i]=best[i-1];
    --i;
  }
  best[i]={d,s};
}

void LTP::SearchLag()
{
  int start=t-W;
  std::array<Candidate, num_filters> best{};

  // eval existing lags first
  for (const auto &f:active)
    TestLag(f.lag,start,best,true);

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
      TestLag(d,start,best);
      ++dept;
    }
  }

  //no active lag
  if (!best.front().lag) {
    active.clear(); //could be removed
    return;
  }

  // remove filters whose lag is no longer selected by best
  std::erase_if(active,[&](const Filter &f) {
    return !contains(best,f.lag);
  });

  // Initialize new selected filters
  for (const auto &c:best) {
    if (!c.lag) //lag=0 is invalid
      break;

    if (contains(active,c.lag))
      continue;

    auto &f=active.emplace_back(c.lag);

    for (int k=start;k<t;k++)
      UpdateLMS(f,k,src[k]);
  }
}

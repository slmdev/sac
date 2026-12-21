#include <algorithm>
#include <bit>
#include <cmath>
#include <iostream>
#include "ltp.h"
#include "blend.h"

static constexpr auto contains = [](const auto& list, int lag) {
  return std::ranges::any_of(list, [lag](const auto& x) {return x.lag == lag;});
};

LTP::LTP(double mu,double min_corr)
:head(hash_size,-1),
 adapt_scale(0.99,0.25,0.5),
 mu(mu*taps),
 min_score(static_cast<int>(min_corr*WSIZE+0.5))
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
  if (t>=WSIZE && t%step==0)
    SearchLag();

  if (active.empty())
    return 0.0;

  std::array<Blend::Input,num_filters> inputs{};
  std::size_t n=0;
  for(;n<active.size();n++) {
    const auto &f=active[n];
    inputs[n] = {PredictLMS(f,t),f.mae.Get()};
  }
  //blended prediction over all filters, sum w=1
  double px=Blend::Predict({inputs.data(),n},weights::Pow4{});
  //return a*px
  return adapt_scale.Predict(px);
}

void LTP::Update(double val,double target)
{
  if (!active.empty()) {
    adapt_scale.Update(target);

    for (auto &f:active)
      UpdateLMS(f,t,target);
  }

  //detect periodicity on WLS residual
  const uint64_t sign=val>0;
  bits = (bits<<1)|sign;
  int key=bits & hash_mask;
  prev.push_back(head[key]);
  head[key]=t;
  const int shift = t & word_mask;
  if (shift==0)
    signs.push_back(0);
  signs.back()|=sign<<shift;
  src.push_back(val);
  ptarget[t&WMASK]=target;
  ++t;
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

//score against prediction target
double LTP::DirectScore(int start,int d) const
{
  //src at lag
  const double *x=src.data()+start-d;
  //const double *y=src.data()+start;
  double xx=epsilon;
  double xy=0.0;
  double xs=0.0;
  for (int i=0;i<WSIZE;i++) {
    const double y=ptarget[(start+i)&WMASK];
    const double s=src[start+i];
    const double w=(i+1.0)/WSIZE;
    //const double w=std::exp2(-(WSIZE-1-i)/(WSIZE/4));
    const double wx=w*x[i];
    xx+=wx*x[i];
    xy+=wx*y;
    xs+=wx*s; //current src
  }

  if constexpr(corr_type==Corr::Waveform)
    return xs*xs/xx;
  else if constexpr(corr_type==Corr::Target)
    return xy*xy/xx;
  else //geometric mean of both
    return std::abs(xy*xs)/xx;
}

int LTP::SignCorrelation(int start,int d) const
{
  const uint64_t *a=&signs[start/word_bits];
  const uint64_t *b=&signs[(start-d)/word_bits];

  const int shift=(start-d)&word_mask;

  int sum=0;

  for (int i=0;i<num_words;i++) {
    const uint64_t v=shift
      ? (b[i]>>shift)|(b[i+1]<<(word_bits-shift))
      : b[i];
    //linear weighted
    const int diff = std::popcount(a[i]^v);
    const int corr = word_bits - 2*diff;
    sum+=(i+1)*corr;
  }
  return 2*std::abs(sum)/(num_words+1);
}

void LTP::Rerank(int start,Candidates &best) const
{
  // number of candidates <= num_filters?
  if (std::ranges::count_if(best,
      [](auto c){return c.lag!=0;})<=num_filters)
    return;
  Candidates selected{};

  std::array<double,num_filters> scores{};
  scores.fill(-1.0);
  for (const auto c:best) {
    if (!c.lag)
      break;
    double s=DirectScore(start,c.lag);
    if constexpr(replace_rerank>0.0) {
      if (contains(active,c.lag))
        s*=(1.0+replace_rerank);
    }

    if (s<=scores.back())
      continue;

    int i=num_filters-1;
    while (i>0 && s>scores[i-1]) {
      scores[i]=scores[i-1];
      selected[i]=selected[i-1];
      --i;
    }
    scores[i] = s;
    selected[i]=c;
  }
  best=selected;
}

void LTP::TestLag(int d,int start,Candidates& best,bool is_active) const
{
  if (d < min_lag)
    return;
  if (d>start-radius)
    return;
  //d is already a candidate
  if (contains(best,d))
    return;

  int s=SignCorrelation(start,d);

  //lower threshold
  if (s<=min_score-(is_active?exit_margin:0))
    return;
  //and bonus for existing lags
  s+=is_active?replace_margin:0;
  //reject if worse than current worst
  if (s<=best.back().score)
    return;

  //insert into descending order
  int i=num_candidates-1;
  while (i>0 && s>best[i-1].score) {
    best[i]=best[i-1];
    --i;
  }
  best[i]={d,s};
}

void LTP::WalkChain(int start,int k,int j,int depth,Candidates& best)
{
  const int max_lag=start-radius;
  // skip entries newer than the anchor
  while (j>=k)
    j=prev[j];

  for (;j>=0 && depth>0;j=prev[j],--depth)
  {
    const int d=k-j;
    if (d>max_lag)
      break;

    TestLag(d,start,best);
  }
}

void LTP::SearchLag()
{
  const int start=t-WSIZE;
  Candidates best{};

  // eval existing lags first
  for (const auto &f:active)
    TestLag(f.lag,start,best,true);

  int kstart=start+anchor_spacing-1;
  if constexpr(rotate_anchors) {
    const int phase= //use stride coprime
      ((t/step)*7) % anchor_spacing;
    kstart-=phase;
  }

 // Search exact and neighboring fingerprints
  for (int k=kstart;k<t;k+=anchor_spacing)
  {

    // check exact fingerprint
    WalkChain(start,k,prev[k],chain_depth,best);

    if (k<hash_bits-1)
      continue;

    // reconstruct fingerprint at anchor k
    int key=0;
    for (int q=k-hash_bits+1;q<=k;q++)
      key=(key<<1)|
          int((signs[q/word_bits]>>(q&word_mask))&1);

    // check fingerprints at hamming distance one
    for (int i=0;i<hash_bits;i++) {
      WalkChain(start,k,head[key^(1<<i)],neighbor_depth,best);
    }
    // Hamming distance 2
    for (int i=0;i<hash_bits;i++)
      for (int j=i+1;j<hash_bits;j++)
        WalkChain(start,k,head[key^(1<<i)^(1<<j)],neighbor_depth2,best);
  }

  //select best candidates using sample correlation
  Rerank(start,best);

  //no active lag
  if (!best.front().lag) {
    active.clear();
    adapt_scale.Reset();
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
      UpdateLMS(f,k,ptarget[k&WMASK]);
  }
}

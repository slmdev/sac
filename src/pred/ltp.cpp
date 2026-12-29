#include <algorithm>
#include <cmath>
#include "ltp.h"
#include "blend.h"

static constexpr auto contains = [](const auto& list, int lag) {
  return std::ranges::any_of(list, [lag](const auto& x) {return x.lag == lag;});
};

LTP::LTP(double nlms_mu,double wls_lambda)
:adapt_scale(0.99,0.25,0.5),
 mu(nlms_mu),lambda(wls_lambda)
{
  active.reserve(num_filters);
}

double LTP::Predict()
{
  if (active.empty())
    return 0.0;

  std::array<Blend::Input,num_filters> inputs{};
  std::size_t n=0;
  for(auto &f:active) {

    inputs[n++] = {f.Predict(src.data()+t),f.mae.Get()};
  }
  //blended prediction over all filters, sum w=1
  double px=Blend::Predict({inputs.data(),n},weights::Pow4{});
  //return a*px
  return adapt_scale.Predict(px);
}

void LTP::Update(double val_ref,double val_target)
{
  if (!active.empty()) {
    adapt_scale.Update(val_target);

    for (auto &f:active)
      f.Update(src.data()+t,val_target);
  }
  src.push_back(val_ref);
  ptarget[t&WMASK]=val_target;
  ++t;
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



LTP::Selected LTP::Rerank(const LagSearch::CandidatesLag &candidates) const
{
  const int start=t-WSIZE;
  Selected best{};
  // number of candidates <= num_filters?
  if (!candidates[num_filters]) {
    std::copy_n(candidates.begin(),num_filters,best.begin());
    return best;
  }

  std::array<double,num_filters> scores{};
  scores.fill(-1.0);
  for (const int d:candidates) {
    if (!d) //lag zero
      break;

    double s=DirectScore(start,d);
    if constexpr(replace_rerank>0.0) {
      if (contains(active,d))
        s*=(1.0+replace_rerank);
    }

    if (s<=scores.back())
      continue;

    int i=num_filters-1;
    while (i>0 && s>scores[i-1]) {
      scores[i]=scores[i-1];
      best[i]=best[i-1];
      --i;
    }
    scores[i] = s;
    best[i]=d;
  }
  return best;
}


void LTP::Select(const LagSearch::CandidatesLag &candidates)
{
  const int start=t-WSIZE;
  //select best candidates using sample correlation
  const auto best=Rerank(candidates);
  
  //no active lag
  if (!best.front()) {
    active.clear();
    adapt_scale.Reset();
    return;
  }

  // remove filters whose lag is no longer selected by best
  std::erase_if(active,[&](const LagModel& f) {
    return std::ranges::find(best,f.lag)==best.end();
  });

  // Initialize new selected filters
  for (const int d:best) {
    if (!d) //lag=0 is invalid
      break;

    if (contains(active,d))
      continue;

    auto &f=active.emplace_back(d,mu,lambda);

    for (int k=start;k<t;k++) {
      const double *x=&src[k];

      f.Predict(x);
      f.Update(x,ptarget[k&WMASK]);
    }
  }
}

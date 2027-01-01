#include "sample.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include "../pred/gru.h"
#include <stdexcept>
#include "../common/utils.h"
#include "../model/range.h"
#include "../model/mixer.h"
using BM::PSCALE;
using BM::PSCALEm;
#include "pmodel.h"

namespace {
constexpr int components=5;
static_assert(GRU::outputs==2*components);

double clip(double x) { return std::clamp(x,-3.,3.); }

struct Component {
  bool gaussian=false;
  double scale=1,weight=0;

  double Tail(double a) const {
    if (a<=0) return 1;
    const double z=a/scale;
    if (gaussian) return std::erfc(z*.7071067811865475);
    const double q=std::exp(-z);
    return 2*q/(1+q);
  }

  // Derivative of the survival probability with respect to log(scale).
  double Derivative(double a,double tail) const {
    if (a<=0) return 0;
    const double z=a/scale;
    if (gaussian) return .7978845608028654*z*std::exp(-.5*z*z);
    return z*tail*(1-tail*.5);
  }
};

struct Model {
  GRU gru;
  SignModel sign;
  std::array<Component,components> mixture{};
  double slow=16,mid=16,fast=16,previous=0,older=0,polarity=0;

  Model() {
    mixture[1].gaussian=mixture[2].gaussian=true;
  }

  GRU::Input Features(double ref) const {
    return {
      1,clip(std::log((fast+.5)/(mid+.5))),clip(std::log((mid+.5)/(slow+.5))),
      clip(std::abs(previous)/ref)-1,clip(previous/ref),clip(older/ref),
      polarity,clip(std::log(ref)/4),clip((std::abs(previous)-std::abs(older))/ref)
    };
  }

  void Prepare(double ref) {
    const auto y=gru.Predict(Features(ref));
    constexpr double factors[]={.23,.55,.95,1.8,4.7};
    constexpr double priors[]={.07,.23,.47,.19,.04};
    double sum=0;
    for (int i=0;i<components;i++) {
      auto &c=mixture[i];
      const double factor=c.gaussian?1.2533141373155:.725;
      c.scale=.15+ref*factors[i]*factor*std::exp(clip(y[components+i]));
      c.weight=priors[i]*std::exp(std::clamp(double(y[i]),-7.,7.));
      sum+=c.weight;
    }
    for (auto &c:mixture) c.weight/=sum;
  }

  double Survival(int boundary) const {
    double sum=0;
    for (const auto &c:mixture) sum+=c.weight*c.Tail(boundary-.5);
    return sum;
  }

  void Update(int e) {
    const double a=std::abs(e)-.5,b=a+1;
    double mass[components],ds[components],total=1e-100;
    for (int i=0;i<components;i++) {
      const auto &c=mixture[i];
      const double u=c.Tail(a),v=c.Tail(b);
      mass[i]=c.weight*(u-v);
      total+=mass[i];
      ds[i]=c.weight*(c.Derivative(a,u)-c.Derivative(b,v))*(c.scale-.15)/c.scale;
    }
    GRU::Output dy{};
    for (int i=0;i<components;i++) {
      dy[i]=mass[i]/total-mixture[i].weight;
      dy[components+i]=clip(ds[i]/total);
    }
    gru.Update(dy);
    slow+=(std::abs(e)-slow)/128;
    mid+=(std::abs(e)-mid)/12;
    fast+=(std::abs(e)-fast)/3;
    polarity+=(((e>0)-(e<0))-polarity)/8;
    older=previous;
    previous=e;
  }

  int Code(RangeCoderSH &rc,int max_magnitude,int error,bool decode) {
    const double ref=std::max(.35,.8*mid+.2*slow);
    Prepare(ref);
    int l=0,r=max_magnitude+1;
    double left=1,right=Survival(r);
    for (int i=int(std::bit_width(unsigned(r-1)))-1;i>=0;i--) {
      const int m=l+(1<<i);
      if (m>=r) continue;
      const double center=Survival(m);
      const double p=left>right?(center-right)/(left-right):0;
      const int q=std::clamp(int(32768*std::clamp(p,0.,1.)+.5),1,32767);
      int bit;
      if (decode) bit=rc.DecodeBitOne(q);
      else {
        bit=std::abs(error)>=m;
        rc.EncodeBitOne(q,bit);
      }
      if (bit) { left=center; l=m; }
      else { right=center; r=m; }
    }

    int positive=0;
    const int q=sign.Predict(l,2*ref);
    if (l>0) {
      if (decode) positive=rc.DecodeBitOne(q);
      else {
        positive=error>0;
        rc.EncodeBitOne(q,positive);
      }
    }
    sign.Update(positive,BM::MixerRate(.05));
    const int e=positive?l:-l;
    Update(e);
    return e;
  }
};

} // namespace

SampleCoder::SampleCoder(int maxbpn,int numsamples):numsamples(numsamples)
{
  if (maxbpn<0 || maxbpn>24 || numsamples<0)
    throw std::invalid_argument("invalid sample block parameters");
  // S2U(+m) = 2*m-1, S2U(-m) = 2*m. The positive endpoint is inclusive.
  max_magnitude=1<<maxbpn;
}

void SampleCoder::Encode(RangeCoderSH &rc,const int32_t *errors) const
{
  Model model;
  for (int i=0;i<numsamples;i++) {
    if (errors[i]<-max_magnitude || errors[i]>max_magnitude)
      throw std::invalid_argument("residual exceeds sample block bound");
    model.Code(rc,max_magnitude,errors[i],false);
  }
}

void SampleCoder::Decode(RangeCoderSH &rc,int32_t *errors) const
{
  Model model;
  for (int i=0;i<numsamples;i++)
    errors[i]=model.Code(rc,max_magnitude,0,true);
}

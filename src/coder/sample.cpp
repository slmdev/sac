#include "sample.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include "../pred/gru.h"
#include <stdexcept>
#include "../common/utils.h"
#include "../model/bitmodel.h"
#include "../model/range.h"
#include "../model/mixer.h"
using BM::PSCALE;
using BM::PSCALEm;
#include "pmodel.h"

namespace {
constexpr int inputs=9,components=5;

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

} // namespace

struct SampleCoder::Model {
  GRU gru{inputs,16,2*components,64,0.0024};
  SignModel sign;
  std::array<Component,components> mixture{};
  double slow=16,mid=16,fast=16,previous=0,older=0,polarity=0;

  int low,high;
  Model(int lo,int hi):low(lo),high(hi) {
    if (lo>hi || lo<-(1<<24) || hi>=(1<<24))
      throw std::invalid_argument("invalid PCM range");
    mixture[1].gaussian=mixture[2].gaussian=true;
  }

  std::array<double,inputs> Features(double ref) const {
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
      c.weight=priors[i]*std::exp(std::clamp(y[i],-7.,7.));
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
    std::array<double,2*components> dy{};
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

  // Approximate P(positive | magnitude) as constant within each band.
  // The magnitude mass itself is integrated exactly from the GRU mixture.
  static constexpr bool use_sign=true;
  static constexpr int bands=16;
  struct Band { int first; double mass,positive,prob; };
  std::array<Band,bands+1> table{};
  int count=0;

  void PrepareSign(double ref) {
    sign.Prepare();
    count=0;
    for (int i=0;i<=bands;i++) {
      const int first=std::max(1,int(std::ceil((4*ref+.25)*i/bands)));
      if (count && first==table[count-1].first) continue;
      table[count++]={first,Survival(first),0,0};
    }
    double positive=0;
    for (int i=count-1;i>=0;i--) {
      auto &b=table[i];
      const double m=i+1<count ? .5*(b.first+table[i+1].first-1) : b.first;
      b.prob=sign.At(m,2*ref)/double(PSCALE);
      positive+=b.prob*(b.mass-(i+1<count?table[i+1].mass:0));
      b.positive=positive;
    }
  }

  // P(residual < boundary), leaving the full zero bin at the prediction.
  double CDF(int boundary) const {
    const int m=boundary>0?boundary:1-boundary;
    const double mass=Survival(m);
    double pos=.5*mass;
    if constexpr(use_sign) {
      int i=count-1;
      while (i && table[i].first>m) --i;
      const auto &b=table[i];
      pos=i+1==count ? b.prob*mass : b.positive-b.prob*(b.mass-mass);
    }
    return boundary>0 ? 1-pos : mass-pos;
  }

  int Code(RangeCoderSH &rc,int prediction,int sample,bool decode) {
    const double ref=std::max(.35,.8*mid+.2*slow);
    Prepare(ref);
    if constexpr(use_sign) PrepareSign(ref);
    int l=low,r=high+1;
    double left=CDF(l-prediction),right=CDF(r-prediction);
    // Offset binary PCM, MSB first. Skip bits forced by the frame bounds.
    while (r-l>1) {
      const unsigned diff=unsigned(l)^unsigned(r-1);
      const unsigned bit=std::bit_floor(diff);
      const int mid=std::bit_cast<int>(unsigned(r-1)&~(bit-1));
      const double center=CDF(mid-prediction);
      const double p=right>left?(right-center)/(right-left):.5;
      const int q=std::clamp(int(PSCALE*std::clamp(p,0.,1.)+.5),1,PSCALEm);
      int one;
      if (decode) one=rc.DecodeBitOne(q);
      else {
        one=sample>=mid;
        rc.EncodeBitOne(q,one);
      }
      if (one) {l=mid; left=center;}
      else {r=mid; right=center;}
    }
    const int e=l-prediction;
    if constexpr(use_sign) {
      // Restore the exact input and mixer state for the single update.
      sign.At(std::abs(e),2*ref);
      sign.Update(e>0,BM::MixerRate(.05));
    }
    Update(e);
    return l;
  }
};

SampleCoder::SampleCoder(int lo,int hi):model(std::make_unique<Model>(lo,hi)) {}
SampleCoder::~SampleCoder()=default;
void SampleCoder::Encode(RangeCoderSH &rc,int prediction,int sample) {
  model->Code(rc,prediction,sample,false);
}
int SampleCoder::Decode(RangeCoderSH &rc,int prediction) {
  return model->Code(rc,prediction,0,true);
}

#include "gru.h"
#include <algorithm>
#include <cmath>
#include <random>

namespace {
template<int N> using Vector=std::array<float,N>;

template<int I,int O>
struct Matrix {
  Vector<I*O> w{},grad{},rms{};

  void Init(std::mt19937 &rng) {
    for (auto &v:w)
      v=(float(rng())/2147483648.f-1)*std::sqrt(6.f/(I+O));
  }

  Vector<O> Forward(const Vector<I> &x) const {
    Vector<O> y{};
    for (int i=0;i<I;i++)
      for (int j=0;j<O;j++)
        y[j]+=x[i]*w[i*O+j];
    return y;
  }

  Vector<I> Backward(const Vector<I> &x,const Vector<O> &dy) {
    Vector<I> dx{};
    for (int i=0;i<I;i++)
      for (int j=0;j<O;j++) {
        grad[i*O+j]+=x[i]*dy[j];
        dx[i]+=w[i*O+j]*dy[j];
      }
    return dx;
  }

  void Step() {
    constexpr float rate=0.0024f;
    for (int i=0;i<I*O;i++) {
      const float g=std::clamp(grad[i]/GRU::window,-3.f,3.f);
      grad[i]=0;
      rms[i]=.99f*rms[i]+.01f*g*g;
      w[i]+=rate*g/std::sqrt(rms[i]+1.e-8f);
    }
  }
};

} // namespace

// Truncated BPTT. Each 64-sample update detaches the carried hidden state.
// Both encoder and decoder learn from the same completed residuals.
struct GRU::State {
  static constexpr int H=hidden, offset=inputs+1, I=offset+H;
  Matrix<I,2*H> gates;
  Matrix<I,H> candidate;
  Matrix<H+1,outputs> output;
  struct Frame {
    Vector<I> x{},rx{};
    Vector<2*H> zr{};
    Vector<H> n{};
    Vector<H+1> h{};
    Output dy{};
  };
  std::array<Frame,window> tape{};
  Vector<H> previous{};
  int count=0;

  State() {
    std::mt19937 rng(711);
    gates.Init(rng);
    candidate.Init(rng);
    for (int j=0;j<2*H;j++) gates.w[inputs*2*H+j]=j<H?1:0;
    for (int j=0;j<H;j++) candidate.w[inputs*H+j]=0;
  }

  Output Predict(const Input &v) {
    auto &f=tape[count];
    std::copy(v.begin(),v.end(),f.x.begin());
    f.x[inputs]=1;
    std::copy(previous.begin(),previous.end(),f.x.begin()+offset);
    f.zr=gates.Forward(f.x);
    for (auto &u:f.zr) u=1/(1+std::exp(-u));
    f.rx=f.x;
    for (int j=0;j<H;j++) f.rx[offset+j]*=f.zr[H+j];
    f.n=candidate.Forward(f.rx);
    for (int j=0;j<H;j++) {
      f.n[j]=std::tanh(f.n[j]);
      const float z=f.zr[j];
      previous[j]=f.h[j]=z*previous[j]+(1-z)*f.n[j];
    }
    f.h[H]=1;
    return output.Forward(f.h);
  }

  void Update(const Output &dy) {
    tape[count++].dy=dy;
    if (count<window) return;
    Vector<H> carry{};
    for (int t=window-1;t>=0;t--) {
      auto &f=tape[t];
      auto dh=output.Backward(f.h,f.dy);
      Vector<H> dn{};
      Vector<2*H> dg{};
      for (int j=0;j<H;j++) {
        const float z=f.zr[j],n=f.n[j];
        dh[j]+=carry[j];
        dn[j]=dh[j]*(1-z)*(1-n*n);
        dg[j]=dh[j]*(f.x[offset+j]-n)*z*(1-z);
      }
      const auto dr=candidate.Backward(f.rx,dn);
      for (int j=0;j<H;j++) {
        const float r=f.zr[H+j];
        dg[H+j]=dr[offset+j]*f.x[offset+j]*r*(1-r);
      }
      const auto dx=gates.Backward(f.x,dg);
      for (int j=0;j<H;j++)
        carry[j]=dx[offset+j]+dh[j]*f.zr[j]+dr[offset+j]*f.zr[H+j];
    }
    gates.Step();
    candidate.Step();
    output.Step();
    count=0;
  }
};

GRU::GRU():state(std::make_unique<State>()) {}
GRU::~GRU()=default;

GRU::Output GRU::Predict(const Input &features)
{
  return state->Predict(features);
}

void GRU::Update(const Output &gradient)
{
  state->Update(gradient);
}

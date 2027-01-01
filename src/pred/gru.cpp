#include "gru.h"
#include "../common/math.h"
#include <limits>
#include <random>
#include <stdexcept>

namespace {
using Vector=vec1D;

struct Matrix {
  int rows,cols;
  Vector w,grad,rms;

  Matrix(int in,int out)
    :rows(in),cols(out),w(std::size_t(in)*out),grad(w.size()),rms(w.size()) {}

  void Init(std::mt19937 &rng) {
    for (auto &v:w)
      v=(double(rng())/2147483648.0-1)*std::sqrt(6.0/(rows+cols));
  }

  // Input-major weights. Each row contributes to all output units.
  void Forward(const Vector &x,Vector &y) const {
    std::fill(y.begin(),y.end(),0.0);
    for (int i=0;i<rows;i++) {
      const auto offset=std::size_t(i)*cols;
      slmath::axpy(x[i],std::span(w).subspan(offset,cols),y);
    }
  }

  void Backward(const Vector &x,const Vector &dy,Vector &dx) {
    for (int i=0;i<rows;i++) {
      const auto offset=std::size_t(i)*cols;
      slmath::axpy(x[i],dy,std::span(grad).subspan(offset,cols));
      dx[i]=slmath::dot(std::span(w).subspan(offset,cols),dy);
    }
  }

  void Step(int steps,double rate,double decay,double gain) {
    for (std::size_t i=0;i<w.size();i++) {
      const double g=std::clamp(grad[i]/steps,-3.0,3.0);
      grad[i]=0;
      rms[i]=decay*rms[i]+gain*g*g;
      w[i]+=rate*g/std::sqrt(rms[i]+1.e-8);
    }
  }
};
} // namespace

struct GRU::State {
  const int inputs,H,offset,I,steps;
  const double rate,decay,gain;
  Matrix gates,candidate,output;

  struct Frame {
    Vector x,rx,zr,n,h,dy;
    Frame(int in,int hidden,int out)
      :x(in),rx(in),zr(2*hidden),n(hidden),h(hidden+1),dy(out) {}
  };

  std::vector<Frame> tape;
  Vector previous,y,carry,dh,dn,dg,dr,dx;
  int count=0;
  bool pending=false;

  State(int in,int hidden,int out,int window,double lr,double rho)
    :inputs(in),H(hidden),offset(inputs+1),I(offset+H),steps(window),
     rate(lr),decay(rho),gain(1.0-rho),
     gates(I,2*H),candidate(I,H),output(H+1,out),
     previous(H),y(out),carry(H),dh(H+1),dn(H),dg(2*H),dr(I),dx(I)
  {
    tape.reserve(steps);
    for (int i=0;i<steps;i++) tape.emplace_back(I,H,out);
    std::mt19937 rng(711);
    gates.Init(rng);
    candidate.Init(rng);
    for (int j=0;j<2*H;j++) gates.w[std::size_t(inputs)*2*H+j]=j<H?1:0;
    for (int j=0;j<H;j++) candidate.w[std::size_t(inputs)*H+j]=0;
  }

  std::span<const double> Predict(std::span<const double> v) {
    if (v.size()!=std::size_t(inputs)) throw std::invalid_argument("GRU input size");
    if (pending) throw std::logic_error("GRU expected Update");
    auto &f=tape[count];
    std::copy(v.begin(),v.end(),f.x.begin());
    f.x[inputs]=1;
    std::copy(previous.begin(),previous.end(),f.x.begin()+offset);
    gates.Forward(f.x,f.zr);
    for (auto &u:f.zr) u=1/(1+std::exp(-u));
    f.rx=f.x;
    for (int j=0;j<H;j++) f.rx[offset+j]*=f.zr[H+j];
    candidate.Forward(f.rx,f.n);
    for (int j=0;j<H;j++) {
      f.n[j]=std::tanh(f.n[j]);
      const double z=f.zr[j];
      previous[j]=f.h[j]=z*previous[j]+(1-z)*f.n[j];
    }
    f.h[H]=1;
    output.Forward(f.h,y);
    pending=true;
    return y;
  }

  void Update(std::span<const double> gradient) {
    if (gradient.size()!=y.size()) throw std::invalid_argument("GRU gradient size");
    if (!pending) throw std::logic_error("GRU expected Predict");
    std::copy(gradient.begin(),gradient.end(),tape[count].dy.begin());
    pending=false;
    if (++count<steps) return;

    // Truncate the backward pass here, retaining the forward hidden state.
    std::fill(carry.begin(),carry.end(),0.0);
    for (int t=steps-1;t>=0;t--) {
      const auto &f=tape[t];
      output.Backward(f.h,f.dy,dh);
      for (int j=0;j<H;j++) {
        const double z=f.zr[j],n=f.n[j];
        dh[j]+=carry[j];
        dn[j]=dh[j]*(1-z)*(1-n*n);
        dg[j]=dh[j]*(f.x[offset+j]-n)*z*(1-z);
      }
      candidate.Backward(f.rx,dn,dr);
      for (int j=0;j<H;j++) {
        const double r=f.zr[H+j];
        dg[H+j]=dr[offset+j]*f.x[offset+j]*r*(1-r);
      }
      gates.Backward(f.x,dg,dx);
      for (int j=0;j<H;j++)
        carry[j]=dx[offset+j]+dh[j]*f.zr[j]+dr[offset+j]*f.zr[H+j];
    }
    gates.Step(steps,rate,decay,gain);
    candidate.Step(steps,rate,decay,gain);
    output.Step(steps,rate,decay,gain);
    count=0;
  }
};

GRU::GRU(int in,int hidden,int out,int steps,double rate,double decay)
{
  if (in<=0 || hidden<=0 || out<=0 || steps<=0 ||
      int64_t(in)+1+3LL*hidden>std::numeric_limits<int>::max() ||
      int64_t(hidden)+1+out>std::numeric_limits<int>::max())
    throw std::invalid_argument("invalid GRU dimensions");
  if (!(rate>0 && std::isfinite(rate)) || !(decay>=0 && decay<1))
    throw std::invalid_argument("invalid GRU optimizer parameters");
  state=std::make_unique<State>(in,hidden,out,steps,rate,decay);
}

GRU::~GRU()=default;

std::span<const double> GRU::Predict(std::span<const double> features)
{
  return state->Predict(features);
}

void GRU::Update(std::span<const double> gradient)
{
  state->Update(gradient);
}

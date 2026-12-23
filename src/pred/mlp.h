#ifndef MLP_H
#define MLP_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "../common/rand.h"
#include "../common/math.h"
#include "../global.h"

namespace MLP {

enum class Loss {L1, L2};
enum class InitType {Xavier,He};

struct LinearActivation {
    static double Forward(double x) { return x; }
    static double Derivative(double) { return 1.0; }
};

struct TanhActivation {
    static double Forward(double x) {
        return std::tanh(x);
    }
    static double Derivative(double y) {
        return 1.0-y*y;
    }
};

struct SigmoidActivation {
    static double Forward(double x) {
        const double e=std::exp(-std::abs(x));
        return x>=0.0 ? 1.0/(1.0+e)
                      : e/(1.0+e);
    }
    static double Derivative(double y) {
        return y*(1.0-y);
    }
};

struct LeakyReLUActivation {
    static constexpr double alpha = 0.01;

    static double Forward(double x) {
        return x > 0.0 ? x : alpha * x;
    }
    static double Derivative(double y) {
        return y > 0.0 ? 1.0 : alpha;
    }
};

struct RMSProp {
  double rate=0.0005, mdecay=0.95, eps=1E-8;

  void Step(vec1D &w,vec1D &ms,span_cf64 grad) const {
    for(size_t k=0;k<w.size();++k) {
      const double g=grad[k];
      ms[k]=mdecay*ms[k]+(1.0-mdecay)*g*g;
      w[k]+=rate*g/(std::sqrt(ms[k])+eps);
    }
  }
};

template<class Act>
class Layer {
  std::size_t n,m,stride;
  vec1D w,grad,ms,x,y,dx;

  static size_t Count(size_t n,size_t m,bool bias) {
    if(!n || !m || n>=vec1D{}.max_size() || m>vec1D{}.max_size()/(n+bias))
        throw std::invalid_argument("Invalid MLP dimensions");
    return m*(n+bias);
  }

public:
  Layer(size_t nin,size_t nout,bool bias=true)
      : n(nin),m(nout),stride(n+bias),
        w(Count(n,m,bias)),grad(w.size()),ms(w.size()),x(stride),y(m),dx(n)
  {
    if (bias) x[n]=1.0;
  }

  // Only hidden layers need initialization. Start the linear output at zero.
  void Init(Random &rng, InitType init_type=InitType::Xavier)
  {
    const double limit=init_type==InitType::Xavier
      ? std::sqrt(6.0/static_cast<double>(n+m))
      : std::sqrt(6.0/static_cast<double>(n));

    for (std::size_t j=0;j<m;++j)
      for (std::size_t i=0;i<n;++i)
        w[j*stride+i] = rng.r_int(-limit,limit);
  }

  span_cf64 Forward(span_cf64 input) {
    if(input.size()!=n)
      throw std::invalid_argument("Wrong input size");
    std::copy(input.begin(),input.end(),x.begin());
    for(size_t j=0;j<m;++j)
    {
      const double *row=w.data()+j*stride;
      const double z=slmath::dot(span_cf64{row,stride},x);
      y[j]=Act::Forward(z);
    }
    return y;
  }

  span_cf64 Backward(span_cf64 gradient) {
    if(gradient.size()!=m)
      throw std::invalid_argument("Wrong gradient size");
    std::fill(dx.begin(),dx.end(),0.0);
    for(size_t j=0;j<m;++j)
    {
      double d=gradient[j]*Act::Derivative(y[j]);
      const size_t k=j*stride;
      for(size_t i=0;i<stride;++i) grad[k+i]=d*x[i];
      for(size_t i=0;i<n;++i) dx[i]+=w[k+i]*d;
    }
    return dx;
  }

  void Step(const RMSProp &opt) { opt.Step(w,ms,grad); }
};

// Scalar regression. All storage is allocated at construction.
template<class Act>
class StateMLP {
  std::vector<Layer<Act>> layers;
  Layer<LinearActivation> out;
  Loss loss;
  RMSProp opt;
  double output=0;

public:
  StateMLP(size_t nin,const std::vector<size_t> &hidden,
           bool bias_output=true,bool bias_hidden=true,
           Loss loss=Loss::L1,RMSProp opt={})
  :out(hidden.empty()?nin:hidden.back(),1,bias_output),
   loss(loss),opt(opt)
  {
    Random rng{0};
    constexpr InitType init_type=
      std::is_same_v<Act,LeakyReLUActivation>
      ? InitType::He
      : InitType::Xavier;

    layers.reserve(hidden.size());
    for(size_t width:hidden) {
      layers.emplace_back(nin,width,bias_hidden);
      layers.back().Init(rng,init_type);
      nin=width;
    }
  }

  StateMLP(size_t nin,size_t nhidden,
           bool bias_output=true,bool bias_hidden=true,
           Loss loss=Loss::L1,RMSProp opt={})
  :StateMLP(nin,nhidden ? std::vector<size_t>{nhidden} : std::vector<size_t>{},
   bias_output,bias_hidden,loss,opt)
  {
  }

  double Predict(span_cf64 state) {
    for(auto &layer:layers) state=layer.Forward(state);
    return output=out.Forward(state)[0];
  }

  void Update(double target) {
    const double e=target-output;
    const double g=loss==Loss::L1 ? double((e>0)-(e<0)) : e;
    span_cf64 gradient{&g,1};
    gradient=out.Backward(gradient);
    for(auto it=layers.rbegin();it!=layers.rend();++it)
      gradient=it->Backward(gradient);
    for(auto &layer:layers) layer.Step(opt);
    out.Step(opt);
  }
};

}

#endif

#ifndef BLEND_H
#define BLEND_H

#include "../common/utils.h"

template<class T>
concept StatType = requires(T s, double v) {
    s.Update(v);
    { s.Get() };
};

template <StatType Stats>
class BlendExp
{
  static constexpr double EPS=1E-8;
  public:
    BlendExp(std::size_t n,double alpha,double beta)
    :n(n),beta(beta),px(0.0),
    x(n),w(n),zm(n),
    rsum(n,Stats(alpha))
    {
      if (n==0)
        throw std::invalid_argument("BlendExp: n must be >0");
      else
        std::fill(begin(w),end(w),1.0/n); //init equal weight
    };
    double Predict(const vec1D &input)
    {
      x=input;
      px=slmath::dot(x,w);
      return px;
    }
    void Update(double target)
    {
      UpdateScores(target);
      UpdateWeights();
      //UpdateBeta();
    }
    const vec1D &Weights()const {return w;}
  private:
    /*void UpdateBeta()
    {
      const double Hmax = std::log(n);
      const double Htarget = Hmax*0.3;
      double H = 0.0;
      for (std::size_t i=0;i<n;i++) {
        if (w[i]>1E-8) H-=w[i]*log(w[i]);
      }
      beta += 0.05*(H-Htarget);
      beta = std::clamp(beta,1.0,10.0);
    }*/
    void UpdateScores(double target)
    {
      for (std::size_t i=0;i<n;i++) {
        double loss_pi=std::abs(target-x[i]);
        rsum[i].Update(loss_pi);
      }
    }
    double calculate_z(const Stats &st) const
    {
      if constexpr (std::is_same_v<Stats, RunMeanVar>) {
        auto [mean,var] = st.Get();
        return beta*mean/(std::sqrt(var)+EPS);
      } else {
        return beta*st.Get();
      }
    }
    // softmax w_i = exp(beta*z)
    void UpdateWeights()
    {
      double min_z = std::numeric_limits<double>::infinity();
      for (std::size_t i=0;i<n;i++) {
        zm[i] = calculate_z(rsum[i]);
        min_z = std::min(min_z,zm[i]);
      }
      //best expert has lowest z-score -> weight=exp(0)=1
      double total=0.0;
      for (std::size_t i=0;i<n;i++) {
        w[i] = std::exp(min_z-zm[i]);
        total += w[i];
      }
      //normalize weights, total >= 1 from max-trick
      const double inv_total=1.0/total;
      for (double &val : w) {
          val *= inv_total;
      }
    }
    std::size_t n;
    double beta,px;
    vec1D x,w,zm;
    std::vector <Stats> rsum;
};

namespace weights {
  struct Pow4 {
    double operator()(double r) const noexcept {
      const double r2=r*r;
      const double r4=r2*r2;
      return r4;
    }
  };
  struct Pow6 {
    double operator()(double r) const noexcept {
      const double r2=r*r;
      const double r4=r2*r2;
      const double r6=r4*r2;
      return r6;
    }
  };
}

class Blend {
  static constexpr double eps=1E-8;
  public:
  struct Input {
    double prediction;
    double mae;
  };
template <class W>
  static double Predict(std::span<const Input> inputs,const W& w)
  {
    if (inputs.empty())
      return 0.0;

    double best=inputs.front().mae;

    for (auto x:inputs)
      best=std::min(best,x.mae);

    double sum=0.0;
    double total=0.0;
    for (auto x:inputs) {
      const double r=(best+eps)/(x.mae+eps);
      const double weight=w(r);
      sum+=weight*x.prediction;
      total+=weight;
    }
    return sum/total;
  }
};

#endif


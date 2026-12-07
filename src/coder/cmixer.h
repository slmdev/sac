#ifndef CMIXER_H
#define CMIXER_H

#include <span>
#include <algorithm>
#include "../model/domain.h"

//Bilinear logistic mixer: s(b^T x + x^T B s)
//in predictor logits x and state features s (unconstrained weights)
class ContextLogMixer {
  // calc error from integer prediction
  static constexpr bool use_int_error=true;
  public:
    ContextLogMixer(std::size_t nin,std::size_t nstate,double confidence = 1.0)
    : n(nin),
      ns(nstate),
      stride(ns+1), //+ bias
      w(n*stride),
      state(stride),
      logits(n)
    {
      state[ns] = 1.0;
      SetConfidence(confidence);
    }

    void SetConfidence(double confidence)
    {
      const double value = confidence / double(n);
      for (std::size_t i = 0; i < n; ++i)
          w[i * stride + ns] = value;
    }

    void SetConfidence(std::size_t index, double confidence)
    {
      w[index * stride + ns] = confidence;
    }

    int Predict(std::span<const int> prob,
                std::span<const double> features)
    {
      std::copy(features.begin(),features.end(),state.begin());
      double z = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
          const double* row = w.data() + i * stride;

          double weight = 0.0;
          for (std::size_t j = 0; j < stride; ++j)
              weight += row[j] * state[j];

          logits[i] = myDomain.Fwd(prob[i]) / double(BM::LSCALE);
          z += weight * logits[i];
      }
      // preserve log-saturation, clamp to [1,..,PSCALEm]
      const int q = static_cast<int>(std::lround(
        std::clamp(z*BM::LSCALE,double(BM::DMIN)-1.0,double(BM::DMAX)+1.0)));

      const int pm = myDomain.Inv(q);
      if constexpr(use_int_error) {
        px = pm / double(BM::PSCALE);
      }else {
        px = 1.0/(1.0+std::exp(-z));
      }
      return pm;
    }

    // Exactly one Update after Predict.
    void Update(int bit, double learning_rate)
    {
      const double error = double(bit) - px;

      for (std::size_t i = 0; i < n; ++i) {
          double* row = w.data() + i * stride;

          const double delta = error * logits[i];
          const double step = learning_rate * delta;

          for (std::size_t j = 0; j < stride; ++j)
              row[j] += step * state[j];
      }
    }
  private:
    std::size_t n, ns, stride;
    std::vector<double> w,state,logits;
    double px = 0.5;
};


#endif


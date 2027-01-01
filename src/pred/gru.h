#ifndef SAC_GRU_H
#define SAC_GRU_H

#include <memory>
#include <span>

// Stateful GRU with a linear output layer. The caller owns feature scaling
// and the loss. Pair each Predict with one Update using d(log P)/d(output).
class GRU {
public:
  GRU(int ninputs,int nhidden,int noutputs,int steps,
      double learning_rate,double rms_decay=0.99);
  ~GRU();

  // The returned view remains valid until the next Predict or destruction.
  std::span<const double> Predict(std::span<const double> features);
  void Update(std::span<const double> gradient);

private:
  struct State;
  std::unique_ptr<State> state;
};

#endif

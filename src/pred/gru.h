#ifndef SAC_GRU_H
#define SAC_GRU_H

#include <array>
#include <memory>

// Stateful GRU with a linear output layer. The caller owns feature scaling
// and the loss. Pair each Predict with one Update using d(log P)/d(output).
class GRU {
public:
  static constexpr int inputs=9,hidden=16,outputs=10,window=64;
  using Input=std::array<double,inputs>;
  using Output=std::array<float,outputs>;

  GRU();
  ~GRU();
  Output Predict(const Input &features);
  void Update(const Output &gradient);

private:
  struct State;
  std::unique_ptr<State> state;
};

#endif

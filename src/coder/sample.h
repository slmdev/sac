#ifndef SAC_SAMPLE_H
#define SAC_SAMPLE_H

#include <cstdint>
#include <memory>
class RangeCoderSH;

// Experimental sample stream, one independent model per channel.
class SampleCoder {
public:
  SampleCoder(int minimum,int maximum);
  ~SampleCoder();
  void Encode(RangeCoderSH &rc,int prediction,int sample);
  int Decode(RangeCoderSH &rc,int prediction);
private:
  struct Model;
  std::unique_ptr<Model> model;
};
#endif

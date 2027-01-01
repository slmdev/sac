#ifndef SAC_SAMPLE_H
#define SAC_SAMPLE_H

#include <cstdint>

class RangeCoderSH;

// Same block interface as BitplaneCoder, with signed residuals in both directions.
// maxbpn is the highest bit of the largest S2U value, as stored by FrameCoder.
class SampleCoder {
public:
  SampleCoder(int maxbpn,int numsamples);
  void Encode(RangeCoderSH &rc,const int32_t *errors) const;
  void Decode(RangeCoderSH &rc,int32_t *errors) const;

private:
  int max_magnitude,numsamples;
};

#endif

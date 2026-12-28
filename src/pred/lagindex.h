#ifndef LAGINDEX_H
#define LAGINDEX_H

#include <vector>
#include <array>
#include <cstdint>
#include <cassert>

class LagIndex {
  static constexpr bool rotate_anchors=true;

  static constexpr int WBITS=10;
  static constexpr int WSIZE=1<<WBITS;
  static constexpr int WMASK=WSIZE-1;

  static constexpr int hash_bits=15;
  static constexpr int hash_size=1<<hash_bits;
  static constexpr int hash_mask=hash_size-1;

  static constexpr int anchor_spacing=16;
  static constexpr int chain_depth=64;
  static constexpr int neighbor_depth=4;
  static constexpr int neighbor_depth2=2;

  static_assert(hash_bits>0 && hash_bits<=16);
  static_assert(anchor_spacing>0);

public:
  static constexpr int window=WSIZE;
  static constexpr int interval=128;
  static constexpr int min_lag=32;

  LagIndex()
  :head(hash_size,-1)
  {
  }

  void Update(double sample)
  {
    const int t=static_cast<int>(prev.size());

    key=((key<<1)|(sample>0))&hash_mask;
    keys[t&WMASK]=static_cast<std::uint16_t>(key);

    prev.push_back(head[key]);
    head[key]=t;
  }

  void ForEachLag(int t,int max_lag,
                  const auto& visit) const
  {
    assert(t==static_cast<int>(prev.size()));
    assert(t>=WSIZE);

    const int start=t-WSIZE;

    int kstart=start+anchor_spacing-1;

    if constexpr(rotate_anchors) {
      const int phase=((t/interval)*7)%anchor_spacing;
      kstart-=phase;
    }

    // Search exact and neighboring fingerprints
    for (int k=kstart;k<t;k+=anchor_spacing)
    {
      // Exact fingerprint
      WalkChain(k,prev[k],chain_depth,max_lag,visit);

      if (k<hash_bits-1)
        continue;

      const int anchor=keys[k&WMASK];

      // Hamming distance 1
      for (int i=0;i<hash_bits;i++)
        WalkChain(k,head[anchor^(1<<i)],
                  neighbor_depth,max_lag,visit);

      // Hamming distance 2
      for (int i=0;i<hash_bits;i++)
        for (int j=i+1;j<hash_bits;j++)
          WalkChain(k,head[anchor^(1<<i)^(1<<j)],
                    neighbor_depth2,max_lag,visit);
    }
  }

private:
  void WalkChain(int k,int j,int depth,int max_lag,
                 const auto& visit) const
  {
    // Skip entries newer than the minimum lag
    while (j>=0 && k-j<min_lag)
      j=prev[j];

    while (j>=0 && depth>0)
    {
      const int d=k-j;

      if (d>max_lag)
        break;

      visit(d);

      if (--depth==0)
        break;

      j=prev[j];
    }
  }

  std::vector<int> head,prev;
  // Ring buffer for anchor fingerprints
  std::array<std::uint16_t,WSIZE> keys{};
  int key=0;
};

#endif

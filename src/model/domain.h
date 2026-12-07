#ifndef _DOMAIN_H
#define _DOMAIN_H

#include <cstdint>
#include "bitmodel.h"

class LogDomain {
  public:
    int fmin,fmax;
    LogDomain();
    inline int Fwd(int p) const
    {
       return FwdTbl[p];
    }
    inline int Inv(int x) const
    {
       if (x<BM::DMIN) return 1;
       else if (x>BM::DMAX) return BM::PSCALEm;
       else return InvTbl[x-BM::DMIN];
    }
    void Check();
  private:
    int16_t FwdTbl[BM::PSCALE];
    uint16_t InvTbl[BM::DSCALE];
};

inline LogDomain myDomain;

#endif

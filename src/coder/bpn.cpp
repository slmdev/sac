#include <bit>
#include "../common/utils.h"
#include "bpn.h"

BitplaneCoder::BitplaneCoder(int maxbpn,int numsamples)
:
apm_sig(256,{1<<10,1<<10,1<<10,1<<10},0.5),
apm_ref(256,{1<<10,1<<10,1<<10,1<<10},0.5),
gln_ref(6,{1<<8,1<<8},3,0.05),
gln_sig(5,{1<<8,1<<8},3,0.5),
csig0(1<<20),csig1(1<<20),csig2(1<<20),
cref0(1<<20),cref1(1<<20),cref2(1<<20),chist(1<<20),
sm(4,ScaleModel()),
sigstats(32,2),
rm_q(1.20),
age_q(32,sigstats.get_max_acc()+1,1.0,1.5),
msb(numsamples),
maxbpn(maxbpn),numsamples(numsamples)
{
  bpn=0;
  for (int i=0;i<32;i++)
    bmask[i]=~((uint32_t{1}<<i)-1);

  //set laplace weight higher
  gln_ref.SetConfidence(0,0.65);
  //sign-model starts at p=0.5 and all weights=0
  //so confidence is one
  gln_ref.SetConfidence(5,1.00);

  //quant-table for zero run
  for (int i=0;i<=max_run;i++) {
    //5-bits
    zero_run_q[i] = MathUtils::LogBin(i,1.0,1.25,32);
  }
}

//3-bit context
int EmaCtx1(double mean0, double mean1, uint32_t plane,double rho)
{
  const double floor = rho * static_cast<double>(plane);
  const double base = mean0 + floor;
  const double other = mean1 + floor;
  if (other * 1.50 < base) return 1;
  if (other * 1.25 < base) return 2;
  if (other * 1.05 < base) return 3;
  if (other > base * 1.50) return 4;
  if (other > base * 1.25) return 5;
  if (other > base * 1.05) return 6;
  return 0;
}

//2-bit context
int EmaCtx(double mean0, double mean1, uint32_t plane,double rho)
{
  const double floor = rho * static_cast<double>(plane);
  const double base = mean0 + floor;
  const double other = mean1 + floor;

  if (other * 1.10 < base) return 0;  // below
  if (other > base * 1.35) return 3;  // far above
  if (other > base * 1.10) return 2;  // above
  return 1;                           // agree
}

//symmetric ratio mapped ~ [-1,+1]
double NormSRatio(double v0,double v1,double half_ratio)
{
  const double diff = v0 - v1;
  return diff /
    (std::abs(diff)+(half_ratio-1.0)*std::min(v0,v1));
}

//map uint to [0,1]
double NormUInt(int x,double half)
{
  const double a = static_cast<double>(x);
  return a / (a + half);
}


void BitplaneCoder::GetState(const std::array<double,3> &means,uint32_t plane,int sample,State &s) const
{
  constexpr double rho=0.15;
  constexpr double rho_rm=0.50;

  constexpr int maxr=8;//16 sample range
  constexpr int maxr_age=4;//8 sample range for age sum
  constexpr int maxr_agecap=8;//age cap for local age sum

  //fill 16-bit significance state
  int *x=s.sigst;
  x[0]=msb[sample];
  s.age_sum=0;
  for (int r=1;r<=maxr;r++)
  {
    int &xl=x[2*r-1];
    int &xr=x[2*r];
    xl = sample>=r?msb[sample-r]:0;
    xr = sample<numsamples-r?msb[sample+r]:0;

    if (r<=maxr_age) {
      s.age_sum += xl?std::min(SigAge(xl),maxr_agecap):0;
      s.age_sum += xr?std::min(SigAge(xr),maxr_agecap):0;
    }
  }
  //3-bit local age context
  s.age_ctx = s.age_sum<4?s.age_sum:4+(s.age_sum>=8)+(s.age_sum>=16)+(s.age_sum>=24);

  double floor = 0.10*plane;
  s.nratio1 = NormSRatio(means[0]+floor,means[1]+floor,1.2);
  s.nratio2 = NormSRatio(means[0]+floor,means[2]+floor,1.2);
  s.nage = NormUInt(s.age_sum,4.0);

  //laplace prediction
  s.logit0=LaplaceModel::PredictLogit(means[0],plane,rho);
  s.logit0_q=ProbModel<4,7>::LaplaceLogitBin(s.logit0);
  s.pl_prob=myDomain.Inv(s.logit0);

  //2-bit scale disagreement
  s.ema_ctx1=EmaCtx(means[0],means[1],plane,rho);
  s.ema_ctx2=EmaCtx(means[0],means[2],plane,rho);

  int logit1=LaplaceModel::PredictLogit(means[1],plane,rho);
  int logit2=LaplaceModel::PredictLogit(means[2],plane,rho);

  //5-bit ema logit
  s.logit1_q=ProbModel<5,7>::LaplaceLogitBin(logit1);
  s.logit2_q=ProbModel<5,7>::LaplaceLogitBin(logit2);

  //3-bit scale disagreement
  s.emb_ctx1=EmaCtx1(means[0],means[1],plane,rho);
  s.emb_ctx2=EmaCtx1(means[0],means[2],plane,rho);

  //3-bit relative magnitude context
  s.rm_ctx=0;
  s.npratio=0.0;
  if (s.sigst[0]) {
    const int prefix = pabuf[sample] & bmask[bpn+1];
    const double floor=rho_rm*static_cast<double>(plane);
    const double rel_ratio = static_cast<double>(prefix) /(means[0]+floor);
    s.rm_ctx = rm_q(rel_ratio);

    s.npratio = NormSRatio(prefix+floor,means[0]+floor,2.5);
  }
}

int BitplaneCoder::PredictRef()
{
  int val=pabuf[sample];

  int lval=sample>0?pabuf[sample-1]:0;
  int lval2=sample>1?pabuf[sample-2]:0;
  int nval=sample<(numsamples-1)?pabuf[sample+1]:0;
  int nval2=sample<(numsamples-2)?pabuf[sample+2]:0;

  int shift0=bpn;
  int shift1=bpn+1;

  int b0=val>>shift1;
  int b1=lval>>shift0;
  int b2=nval>>shift1;
  int b3=lval2>>shift0;
  int b4=nval2>>shift1;

  int x0=b0<<1;
  int x1=b1;
  int x2=b2<<1;
  int x3=b3;
  int x4=b4<<1;
  int m0=4*x0>(x1+x2+x3+x4);


  int c0=x0<x1?1:0;
  int c1=x0<x2?1:0;
  int c2=x0<x3?1:0;
  int c3=x0<x4?1:0;

  int ctx0=(s.bhist&7)|((s.rm_ctx|(s.age_ctx<<3)|(s.ema_ctx1<<6)|(s.ema_ctx2<<8))<<3);//13-bit
  int ctx1=(s.bhist&15)|((c0|(c1<<1)|(c2<<2)|(c3<<3)|(m0<<4))<<4); //8-bits

  pc1=&cref0[ctx0];
  pc2=&cref1[ctx1];

  //mixer context
  int dist=std::min(SigAge(msb[sample]),3);
  int mixctx0=dist|(s.rm_ctx<<2)|(m0<<5);
  int mixctx1=dist|(c0<<2)|(c1<<3);

  const int input[] = {s.pl_prob,pl.p1,pc1->p1,pc2->p1,phist->p1,s.sign_prob};
  const int hctx[] = {mixctx0,mixctx1};
  const double state[] = {s.npratio,s.nratio1,s.nratio2};
  return gln_ref.Predict(input,hctx,state);
}

int BitplaneCoder::PredictSig()
{
  int ctx1=0;
  for (int i=0;i<16;i++)
    if (s.sigst[i+1]) ctx1|=1<<i;

  st = sigstats.Counts();
  const int ctx2=(st.n2<<5)|age_q(st.n4);
  const int ctx3=zero_run_q[s.zero_run]|((ctx1&3)<<5);

  pc1=&csig0[ctx1];
  pc2=&csig1[ctx2];
  pc3=&csig2[ctx3];

  //mixer context
  int mixctx0=(std::min(s.sig_run,15)<<4)|((st.n1>=3?3:st.n1)<<2)|((st.n2>0)<<1)|(st.n1-st.n2>1);
  int mixctx1=s.age_ctx|(s.ema_ctx1<<3)|(s.ema_ctx2<<5);

  const int input[]={s.pl_scale,pl.p1,pc1->p1,pc2->p1,pc3->p1};
  const int hctx[]={mixctx0,mixctx1};
  const double state[] = {s.nage,s.nratio1,s.nratio2};
  return gln_sig.Predict(input,hctx,state);
}

void BitplaneCoder::UpdateRef(int bit)
{
  pc1->update(bit,limit_ref);
  pc2->update(bit,limit_ref);
  gln_ref.Update(bit,mix_rate,clm_rate,mix_rate_final);
}

void BitplaneCoder::UpdateSig(int bit)
{
  pc1->update(bit,limit_sig);
  pc2->update(bit,limit_sig);
  pc3->update(bit,limit_sig);
  gln_sig.Update(bit,mix_rate,clm_rate,mix_rate_final);
}

int BitplaneCoder::PredictSSERef(int p1)
{
  const int dist=std::min(SigAge(msb[sample]),3);
  const int ctx0=dist|(s.age_ctx<<2);
  const int ctx1=dist|(s.ema_ctx1<<2)|(s.ema_ctx2<<4)|(s.logit0_q<<6); //10-bit
  const int ctx2=dist|(((s.emb_ctx1)|(s.logit1_q<<3))<<2);
  const int ctx3=dist|(((s.emb_ctx2)|(s.logit2_q<<3))<<2);

  const int logit=myDomain.Fwd(p1);
  const int mctx=ProbModel<4,12>::LogitBin(logit);
  const int input[]={ctx0,ctx1,ctx2,ctx3};

  return apm_ref.Predict(p1,mctx,input);
}

int BitplaneCoder::PredictSSESig(int p1)
{
  const int ctx0=(s.sigst[1]?1:0)|((s.sigst[2]?1:0)<<1)|(s.age_ctx<<3);
  const int ctx1=(s.ema_ctx1)|(s.ema_ctx2<<2)|(s.logit0_q<<4); //10-bit
  const int ctx2=(s.emb_ctx1)|(s.logit1_q<<3);
  const int ctx3=(s.emb_ctx2)|(s.logit2_q<<3);

  const int logit=myDomain.Fwd(p1);
  const int mctx=ProbModel<4,12>::LogitBin(logit);
  const int input[]={ctx0,ctx1,ctx2,ctx3};

  return apm_sig.Predict(p1,mctx,input);
}

void BitplaneCoder::UpdateSSERef(int bit)
{
  apm_ref.Update(bit,limit_sse,mix_rate_msse);
}

void BitplaneCoder::UpdateSSESig(int bit)
{
  apm_sig.Update(bit,limit_sse,mix_rate_msse);
}

template <bool IsDecode,class Coder>
void BitplaneCoder::Run(Coder &&code,int32_t *buf)
{
  pabuf=buf;
  std::array<ExpMean,3> em={
    ExpMean(0.95,numsamples),
    ExpMean(0.99,numsamples),
    ExpMean(0.85,numsamples)
  };

  if constexpr(IsDecode)
    std::fill_n(buf,numsamples,0);

  for (bpn=maxbpn;bpn>=0;bpn--)  {
    const uint32_t plane=uint32_t{1}<<bpn;
    for (auto &m:em)
      m.Begin(pabuf,bpn);

    for (auto& model:sm)
      model.Begin();
    sigstats.Begin(msb,bpn);
    s.sig_run=0;
    s.zero_run=0;
    s.bhist=0;
    for (sample=0;sample<numsamples;sample++) {
      const std::array<double,3>means={
        em[0].Mean(),em[1].Mean(),em[2].Mean()
      };
      GetState(means,plane,sample,s);
      if (sample==0) {
        pl.p1 = s.pl_prob;
        pl.counter = 0;
      }
      phist=&chist[s.bhist&1023];
      s.sign_prob = (bpn==0)
        ?sign_model.Predict(pabuf[sample]>>1,means[0])
        :BM::PSCALEh;

      int bit=0;
      if constexpr(!IsDecode) // input bit
        bit=(pabuf[sample]>>bpn)&1;

      int px=0;
      if (s.sigst[0]) { // coef is significant, refine
        s.sig_run=s.zero_run=0;
        px =PredictSSERef(PredictRef());
        bit = code(px,bit);
        UpdateRef(bit);
        UpdateSSERef(bit);
      } else { // coef is insignificant
        const int sctx=s.sig_run>=12?3:s.sig_run>=4?2:s.sig_run>0?1:0;
        s.pl_scale = sm[sctx].Predict(means[0],plane);
        px = PredictSSESig(PredictSig());
        bit = code(px,bit);
        UpdateSig(bit);
        UpdateSSESig(bit);
        sm[sctx].Update(bit);
        if (bit) {msb[sample]=bpn+1;s.zero_run=0;}
        else if (s.zero_run<max_run) s.zero_run++;
        if (s.sig_run<max_run) s.sig_run++;
      }
      if (bpn==0) sign_model.Update(bit,mix_rate_sign);
      s.bhist=(s.bhist<<1)|bit;
      phist->update(bit,limit_p);
      pl.update(bit,limit_p);

      if constexpr(IsDecode)
        buf[sample] |= bit << bpn;

      if (sample<numsamples-1) {
        for (auto &m:em)
          m.Advance();
        sigstats.Advance();
      }
    }
  }
  if constexpr(IsDecode)
    for (int i=0;i<numsamples;i++)
      buf[i]=MathUtils::U2S(buf[i]);
}

void BitplaneCoder::Encode(RangeCoderSH &rc,int32_t *buf)
{
  Run<false>(
    [&](uint32_t p1, int bit) -> int {
      rc.EncodeBitOne(p1,bit);
      return bit;
    },buf);
}

void BitplaneCoder::Decode(RangeCoderSH &rc,int32_t *buf)
{
  Run<true>(
    [&](uint32_t p1, int) -> int {
      return rc.DecodeBitOne(p1);
    },buf);
}


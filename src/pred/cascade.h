#ifndef CASCADE_H
#define CASCADE_H

#include <memory>
#include <array>
#include <optional>
#include "nlms.h"
#include "blend.h"
#include "ls.h"
#include "rls.h"
#include "ltp.h"
#include "../common/utils.h"

// horizontal blend of arbitrary number of (LS-)experts
class BlendLS {
  public:
    explicit BlendLS(std::vector<std::unique_ptr<LS>> preds,double mv_alpha=0.95,double mv_beta=1.0)
    :expert(std::move(preds)), //pp has ownership of predictors
    np(expert.size()),
    ep(np),ew(np),
    sm(np,mv_alpha,mv_beta)
    {
      if (expert.empty())
            throw std::invalid_argument("BlendLS: preds.size() must be >0");
    }

    //blended contribution of index component over all experts
    double GetWeightRaw(int index) {
        for (std::size_t i=0;i<np;i++)
          ew[i]=expert[i]->GetWeight(index);

        double weight=slmath::dot(ew,sm.Weights());
        return weight;
    }
    //blended contribution of index component over all experts
    double GetWeight(int index) {
        return std::max(GetWeightRaw(index),0.0);
    }
    //prediction using blended predictors over input
    double Predict(span_cf64 input)
    {
      for (std::size_t i=0;i<np;i++) {
        ep[i]=expert[i]->Predict(input); // call expert i
        if (!std::isfinite(ep[i]))
          throw std::invalid_argument("exception in cascade, predictor is not finite");
      }
      return sm.Predict(ep); //blend;
    }
    void Update(span_cf64 input,double target)
    {
      for (std::size_t i=0;i<np;i++)
        expert[i]->Update(input,target-ep[i]);
      sm.Update(target);
    }

private:
    std::vector<std::unique_ptr<LS>> expert;
    std::size_t np;
    vec1D ep,ew;
    BlendExp<RunSumEMA> sm;
};

static std::vector<std::unique_ptr<LS>>
make_mix(int n,double mu_mix,double mu_mix_beta)
{
    std::vector<std::unique_ptr<LS>> p;
    p.push_back(std::make_unique<LS_ADA<Loss::L1,LSInitType::Uniform>>(n,mu_mix,mu_mix_beta));
    p.push_back(std::make_unique<LS_ADA<Loss::L2,LSInitType::Uniform>>(n,mu_mix,mu_mix_beta));
    //p.push_back(std::make_unique<LS_ADA<Loss::HBR<256.0>,LSInitType::Uniform>>(n,mu_mix,mu_mix_beta));
    //p.push_back(std::make_unique<HM::HMix<Loss::L1,HM::Gate1<HM::Tanh>,HM::NoReg,2>>(n,mu_mix,mu_mix_beta));
    //p.push_back(std::make_unique<HM::HMix<Loss::L2,HM::Gate1<HM::Tanh>,HM::NoReg,2>>(n,mu_mix,mu_mix_beta));
    return p;
}

struct Range {
  int32_t lo,hi;
};

class Cascade {
  public:
    static constexpr int stereo_taps=32;

    Cascade(Range r,const std::vector<int> &vn,const std::vector<double>&vmu,
               const std::vector<double>&vmudecay,const std::vector<double> &vpowdecay,
               double mu_mix,double mu_mix_beta,int lm_n,double lm_alpha,double proj_alpha,double ltp_nlms_mu,double ltp_min_corr,bool use_stereo=false)
    :r(r),
     n(vn.size()),
     nstages(n+1+int(use_stereo)),
     p(nstages),bp(nstages),
     mix(make_mix(nstages,mu_mix,mu_mix_beta)),
     lm(lm_n,lm_alpha,0.95),
     ltp(ltp_nlms_mu,0.99,ltp_min_corr),
     adapt_proj(0.999,2.0),
     clms(n),
     p_alpha(proj_alpha)
    {
      for (int i=0;i<n;i++)
        clms[i]=new NLMS_Stream(vn[i],vmu[i],vmudecay[i],vpowdecay[i]);
      if (use_stereo)
        stereo_p.emplace(stereo_taps,
                         0.10/stereo_taps,//mu
                         0.1,//mu-shape
                         0.0);//pow-decay

    }
    double Predict()
    {
      p_ltp=ltp.Predict();

      for (int i=0;i<n;i++)
          p[i]=clms[i]->Predict();
      if (stereo_p)
        p[n]=stereo_p->Predict(stereo_ref);
      p.back()=lm.Predict();
      //return blended prediction
      pred=mix.Predict(p);
      return p_ltp+pred;
    }
    void Update(double target)
    {
      const double ltp_target=target-pred;
      ltp.Update(target,ltp_target);

      const double proj=adapt_proj.Predict(p_ltp);
      adapt_proj.Update(p_ltp,ltp_target);

      //train cascade
      const double train=target-proj;
      //project residuals
      double p_prefix=0;
      for (int i=0;i<nstages;i++)
      {
        //target for stage i
        double px=(1.0-p_alpha)*p_prefix+p_alpha*pred;
        bp[i]=train-std::clamp(px,(double)r.lo,(double)r.hi);
        p_prefix+=mix.GetWeight(i)*p[i];
      }

      for (int i=0;i<n; i++)
        clms[i]->Update(bp[i]);

      if (stereo_p)
          stereo_p->Update(stereo_ref,bp[n]);

      lm.UpdateHist(bp.back());

      mix.Update(p,target-p_ltp);
    }
    void SetStereoRef(span_cf64 sref) {stereo_ref=sref;};
    bool HasStereo() const {return stereo_p.has_value();}
    double StereoTarget() const {return bp.back();};

    ~Cascade()
    {
      for (int i=0;i<n;i++) delete clms[i];
    }
  private:
    Range r;
    int n,nstages;
    vec1D p,bp;
    BlendLS mix;
    RLS lm;
    LTP ltp;
    AdaptiveProjection adapt_proj;
    std::vector<NLMS_Stream*> clms;
    std::optional<NLMS>stereo_p;
    span_cf64 stereo_ref{};
    double p_alpha;
    double pred=0.0,p_ltp=0.0;
};

#endif

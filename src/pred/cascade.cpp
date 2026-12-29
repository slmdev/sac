#include "cascade.h"

static std::vector<std::unique_ptr<LS>>
make_mix(int n,double mu_mix,double mu_mix_beta)
{
  std::vector<std::unique_ptr<LS>> p;
  p.push_back(std::make_unique<LS_ADA<Loss::L1,LSInitType::Uniform>>(n,mu_mix,mu_mix_beta));
  p.push_back(std::make_unique<LS_ADA<Loss::L2,LSInitType::Uniform>>(n,mu_mix,mu_mix_beta));
  return p;
}

Cascade::Cascade(Range r,const std::vector<int> &vn,const std::vector<double>&vmu,
               const std::vector<double>&vmudecay,const std::vector<double> &vpowdecay,
               double mu_mix,double mu_mix_beta,int lm_n,double lm_alpha,double proj_alpha,
               double ltp_nlms_mu,double ltp_min_corr,int stereo_center)
:r(r),
 n(vn.size()),
 nstages(n+1+int(stereo_center>=0)),
 p(nstages),bp(nstages),
 mix(make_mix(nstages,mu_mix,mu_mix_beta)),
 lm(lm_n,lm_alpha,0.95),
 ltp(ltp_nlms_mu,0.99),
 ltp2(ltp_nlms_mu,0.99),
 index(LagModel::radius,ltp_min_corr),
 adapt_proj(0.999,2.0),
 clms(n),
 p_alpha(proj_alpha)
{
  for (int i=0;i<n;i++)
    clms[i]=new NLMS_Stream(vn[i],vmu[i],vmudecay[i],vpowdecay[i]);
  if (stereo_center>=0)
    stereo_p.emplace(stereo_taps,stereo_center,0.10,0.99);
}

double Cascade::Predict()
{
  if (index.SearchDue()) {
    const auto candidates=index.Search(ltp.ActiveLags());
    ltp.Select(candidates);
    ltp2.Select(candidates);
  }
  p_ltp=ltp.Predict();

  for (int i=0;i<n;i++)
      p[i]=clms[i]->Predict();
  if (stereo_p)
    p[n]=stereo_p->Predict(stereo_ref);
  p.back()=lm.Predict();
  //return blended prediction
  pred=mix.Predict(p);
  const double p_ltp2=ltp2.Predict();
  return (p_ltp+pred+p_ltp2);
}

void Cascade::Update(double target)
{
  const double ltp_target=target-pred;
  const double ltp2_target=target-(p_ltp+pred);
  index.Update(target);
  ltp.Update(target,ltp_target);
  ltp2.Update(ltp2_target,ltp2_target);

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

  if (stereo_p) {
    //reference without p_alpha contribution
    const double residual=target-p_ltp-pred;
    const double contribution=mix.GetWeightRaw(n)*p[n];
    stereo_p->Update(stereo_ref,residual+contribution);//leave-one-out
  }
  lm.UpdateHist(bp.back());

  mix.Update(p,target-p_ltp);
}

#ifndef PRED_H
#define PRED_H

#include "../pred/ltp.h"


#include "../pred/ls.h"
#include "../pred/cascade.h"
#include "../pred/wls.h"
#include "../pred/bias.h"

class Predictor {
  public:
    struct tparam {
      int nA,nB,nM0,nS0,nS1,k;
      std::vector <int>vn0,vn1;
      std::vector <double>vmu0,vmu1;
      std::vector <double>vmudecay0,vmudecay1;
      std::vector <double>vpowdecay0,vpowdecay1;
      double lambda0,lambda1,ols_nu0,ols_nu1,mu_mix0,mu_mix1,mu_mix_beta0,mu_mix_beta1;
      double beta_sum0,beta_pow0,beta_add0;
      double beta_sum1,beta_pow1,beta_add1;
      int ch_ref;
      double bias_mu0,bias_mu1;
      double bias_decay0,bias_decay1;
      int lm_n;
      double lm_alpha;
      double proj_alpha0,proj_alpha1;
      double ltp_nlms_mu,ltp_min_corr;
    };
    explicit Predictor(Cascade::Range r0,Cascade::Range r1,const tparam &p,int numsamples);

    double predict(int ch);
    void update(int ch,double val);

    void fillbuf_ch0(const int32_t *src0,int idx0,const int32_t *src1,int idx1);
    void fillbuf_ch1(const int32_t *src0,const int32_t *src1,int idx1,int numsamples);

    tparam p;
    int nA,nB,nM0,nS0,nS1;

    RollBuffer2<double> ref_errors{Cascade::stereo_taps};

    WLS ols[2];
    Cascade lms[2];
    BiasEstimator be[2];
    double p_lpc[2],p_lms[2];
};

#endif // PRED_H

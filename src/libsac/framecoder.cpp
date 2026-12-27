#include <syncstream>
#include <format>
#include <thread>
#include "../coder/bmap.h"
#include "framecoder.h"

FrameCoder::FrameCoder(int numchannels,int framesize,const tsac_cfg &cfg)
:numchannels_(numchannels),framesize_(framesize),cfg(cfg)
{
  profile_size_bytes_=base_profile.LoadBaseProfile()*4;

  framestats.resize(numchannels);
  samples.resize(numchannels);
  error.resize(numchannels);
  s2u_error.resize(numchannels);
  s2u_error_map.resize(numchannels);
  pred.resize(numchannels);
  for (int i=0;i<numchannels;i++) {
    samples[i].resize(framesize);
    error[i].resize(framesize);
    pred[i].resize(framesize);
    s2u_error[i].resize(framesize);
    s2u_error_map[i].resize(framesize);
  }
  encoded.resize(numchannels);
  enc_mapped_tmp.resize(numchannels);
  numsamples_=0;
}

void FrameCoder::SetParam(Predictor::tparam &param,const SacProfile &profile,bool optimize)
{
  if (optimize) param.k=cfg.ocfg.optk;
  else param.k=1;

  param.lambda0=param.lambda1=profile.Get(0);
  param.ols_nu0=param.ols_nu1=profile.Get(1);

  param.vn0={(int)round(profile.Get(28)),(int)round(profile.Get(29)),(int)round(profile.Get(30)),(int)round(profile.Get(37))};
  param.vn1={(int)round(profile.Get(31)),(int)round(profile.Get(32)),(int)round(profile.Get(33)),(int)round(profile.Get(38))};

  param.vmu0={profile.Get(2)/double(param.vn0[0]),profile.Get(3)/double(param.vn0[1]),profile.Get(4)/double(param.vn0[2]),profile.Get(5)/double(param.vn0[3])};
  param.vmudecay0={profile.Get(6),profile.Get(39),profile.Get(46),profile.Get(47)};
  param.vpowdecay0={profile.Get(7),profile.Get(8),profile.Get(50),profile.Get(51)};
  param.mu_mix0=profile.Get(10);
  param.mu_mix_beta0=profile.Get(11);

  param.lambda1=profile.Get(12);
  param.ols_nu1=profile.Get(13);
  param.vmu1={profile.Get(14)/double(param.vn1[0]),profile.Get(15)/double(param.vn1[1]),profile.Get(16)/double(param.vn1[2]),profile.Get(17)/double(param.vn1[3])};
  param.vmudecay1={profile.Get(18),profile.Get(40),profile.Get(48),profile.Get(49)};
  param.vpowdecay1={profile.Get(19),profile.Get(20),profile.Get(21),profile.Get(52)};
  param.mu_mix1=profile.Get(22);
  param.mu_mix_beta1=profile.Get(23);

  param.nA=round(profile.Get(24));
  param.nB=round(profile.Get(25));
  param.nS0=round(profile.Get(26));
  param.nS1=round(profile.Get(27));
  param.nM0=round(profile.Get(9));

  param.beta_sum0=profile.Get(34);
  param.beta_pow0=profile.Get(35);
  param.beta_add0=profile.Get(36);

  param.beta_sum1=profile.Get(53);
  param.beta_pow1=profile.Get(54);
  param.beta_add1=profile.Get(55);

  param.proj_alpha0=profile.Get(56);
  param.proj_alpha1=profile.Get(57);

  param.lm_n=std::round(profile.Get(41));
  param.lm_alpha=profile.Get(42);

  param.bias_mu0=profile.Get(43);
  param.bias_mu1=profile.Get(44);

  param.bias_decay0=param.bias_decay1=profile.Get(45);

  param.ltp_nlms_mu=profile.Get(58);
  param.ltp_min_corr=profile.Get(59);

  param.ch_ref=0;
  if (param.nS1 < 0) {
    param.nS1 = -param.nS1;
    param.ch_ref=1;
  } //else if (param.nS1==0) param.nS1=1;
}

void FrameCoder::PredictFrame(const SacProfile &profile,tch_samples &error,int from,int numsamples,bool optimize)
{

  Predictor::tparam param;
  SetParam(param,profile,optimize);
  Cascade::Range r0{.lo=framestats[0].minval,.hi=framestats[0].maxval};
  Cascade::Range r1=r0;if (numchannels_==2)r1={.lo=framestats[1].minval,.hi=framestats[1].maxval};

  Predictor pr(r0,r1,param);

  auto eprocess=[&](int ch_p,int ch,int32_t val,int idx) {
      double pd=pr.predict(ch_p);
      int32_t pi=std::clamp((int32_t)std::round(pd),framestats[ch].minval,framestats[ch].maxval);
      if (!optimize) pred[ch][idx]=pi+framestats[ch].mean;
      error[ch][idx]=val-pi; // needed for cost-function within optimize
      pr.update(ch_p,val);
  };


  if (numchannels_==1) {
    const auto *src=&samples[0][from];
    for (int idx=0;idx<numsamples;idx++)
    {
      pr.fillbuf_ch0(src,idx,src,idx);
      eprocess(0,0,src[idx],idx);
    }
  } else if (numchannels_==2) {
    int ch0=param.ch_ref;
    int ch1=1-ch0;

    const auto *src0=&samples[ch0][from];
    const auto *src1=&samples[ch1][from];

    const int lookahead = std::min(param.nS1,numsamples);
    int idx0=0,idx1=0;
    while (idx0<numsamples || idx1<numsamples)
    {
      if (idx0<numsamples) {
        pr.fillbuf_ch0(src0,idx0,src1,idx1);
        eprocess(0,ch0,src0[idx0],idx0);
        idx0++;
      }
      if (idx0>=lookahead) {
        pr.fillbuf_ch1(src0,src1,idx1,numsamples);
        eprocess(1,ch1,src1[idx1],idx1);
        idx1++;
      }
    }
  }
}

void FrameCoder::UnpredictFrame(const SacProfile &profile,int numsamples)
{
  Predictor::tparam param;
  SetParam(param,profile,false);
  Cascade::Range r0{.lo=framestats[0].minval,.hi=framestats[0].maxval};
  Cascade::Range r1=r0;if (numchannels_==2)r1={.lo=framestats[1].minval,.hi=framestats[1].maxval};
  Predictor pr(r0,r1,param);

  auto dprocess=[&](int ch_p,int ch,int32_t *dst,int idx) {
    const double pd=pr.predict(ch_p);
    const int32_t pi=std::clamp((int32_t)round(pd),framestats[ch].minval,framestats[ch].maxval);

    if (framestats[ch].enc_mapped) {
      //dst[idx]=pi+framestats[ch].mymap.Unmap(pi+framestats[ch].mean,error[ch][idx]);
      int32_t mval=framestats[ch].pcm_map.Unmap(error[ch][idx],pi+framestats[ch].mean);
      dst[idx]=pi+mval;
    } else
      dst[idx]=pi+error[ch][idx];

    pr.update(ch_p,dst[idx]);
  };

  if (numchannels_==1) {
    auto *dst=&samples[0][0];
    for (int idx=0;idx<numsamples;idx++)
    {
      pr.fillbuf_ch0(dst,idx,dst,idx);
      dprocess(0,0,dst,idx);
    }
  } else if (numchannels_==2) {
    int ch0=param.ch_ref;
    int ch1=1-ch0;

    auto *dst0=&samples[ch0][0];
    auto *dst1=&samples[ch1][0];

    const int lookahead = std::min(param.nS1,numsamples);
    int idx0=0,idx1=0;
    while (idx0<numsamples || idx1<numsamples)
    {
      if (idx0<numsamples) {
        pr.fillbuf_ch0(dst0,idx0,dst1,idx1);
        dprocess(0,ch0,dst0,idx0);
        idx0++;
      }
      if (idx0>=lookahead) {
        pr.fillbuf_ch1(dst0,dst1,idx1,numsamples);
        dprocess(1,ch1,dst1,idx1);
        idx1++;
      }
    }
  }

  // add mean
  for (int ch=0;ch<numchannels_;ch++) {
    if (framestats[ch].mean!=0)
      for (int i=0;i<numsamples;i++) samples[ch][i]+=framestats[ch].mean;
  }
}

int FrameCoder::EncodeMonoFrame_Normal(int ch,int numsamples,BufIO &buf)
{
  buf.Reset();
  RangeCoderSH rc(buf);
  rc.Init();

  BitplaneCoder bc(framestats[ch].maxbpn,numsamples);
  int32_t *psrc=&(s2u_error[ch][0]);
  bc.Encode(rc.encode_p1,psrc);
  rc.Stop();
  return buf.GetBufPos();
}

int FrameCoder::EncodeMonoFrame_Mapped(int ch,int numsamples,BufIO &buf)
{
  buf.Reset();

  RangeCoderSH rc(buf);
  rc.Init();

  BitplaneCoder bc(framestats[ch].maxbpn_map,numsamples);

  BMap bm(rc);
  auto &pcm=framestats[ch].pcm_map;
  BIntMap bmap(pcm.used,pcm.minval,pcm.maxval);
  //fix: check if pcm_map of ch0 is available for ch1
  BIntMap bmap_ref=(ch==0)
    ?BIntMap()
    :BIntMap(); //framestats[0].pcm_map.used,framestats[0].pcm_map.minval,framestats[0].pcm_map.maxval);

  bm.Encode(bmap,bmap_ref);
  if (cfg.verbose_level>0 && std::size(pcm.used)) {
    double r=buf.GetBufPos()*800.0/std::size(pcm.used);
    std::osyncstream(std::cout)
      << "  map_enc ch" << ch << ": " << std::size(pcm.used)
      << " -> " << buf.GetBufPos() << "b (" << std::format("{:0.1f}",r) << "%)\n";
  }

  bc.Encode(rc.encode_p1,s2u_error_map[ch].data());
  rc.Stop();
  return buf.GetBufPos();
}

double FrameCoder::CalcRemapError(int ch, int numsamples)
{
    std::vector<int32_t>emap(numsamples);
    int32_t emax_map=0;
    for (int i=0;i<numsamples;i++) {
      int e=error[ch][i],p=pred[ch][i];
      int32_t map_spcm=framestats[ch].pcm_map.Map(e,p);

      //int32_t unmap_e=framestats[ch].pcm_map.Unmap(map_spcm,p);
      //if (e!=unmap_e)
      //  std::cerr << "error: pcm_map (" << e << ' ' << unmap_e << ")\n";

      emap[i]=map_spcm;

      int32_t map_ue=MathUtils::S2U(map_spcm);
      s2u_error_map[ch][i]=map_ue;
      if (map_ue>emax_map) emax_map=map_ue;
    }
    framestats[ch].maxbpn_map=MathUtils::iLog2(emax_map);

    CostL1 cost;
    double ent1 = cost.Calc(std::span{&error[ch][0],static_cast<unsigned>(numsamples)});
    double ent2 = cost.Calc(std::span{&emap[0],static_cast<unsigned>(numsamples)});
    double r=1.0;
    if (ent2!=0.0) r=ent1/ent2;
    if (cfg.verbose_level>0)
      std::osyncstream(std::cout)
        << "  cost pcm-model ch" << ch << ": "
        << ent1 << ' ' << ent2 << ' ' << r << '\n';
    return r;
}

void FrameCoder::EncodeMonoFrame(int ch,int numsamples)
{
  framestats[ch].enc_mapped=false;
  int size_normal=EncodeMonoFrame_Normal(ch,numsamples,encoded[ch]);

  if (!cfg.sparse_pcm)
    return;

  double r = CalcRemapError(ch,numsamples);
  if (r <= 1.05)
    return;

  int size_mapped=EncodeMonoFrame_Mapped(ch,numsamples,enc_mapped_tmp[ch]);
  if (size_mapped>=size_normal)
    return;

  if (cfg.verbose_level>0) {
    std::osyncstream(std::cout)
    << "  sparse frame ch" << ch << ": "
    << size_normal << " -> " << size_mapped << " (" << (size_mapped-size_normal) << ")\n";
  }
  framestats[ch].enc_mapped=true;
  std::swap(encoded[ch],enc_mapped_tmp[ch]);
}

void FrameCoder::DecodeMonoFrame(int ch,int numsamples)
{
  int32_t *dst=&(error[ch][0]);
  BufIO &buf=encoded[ch];
  buf.Reset();

  RangeCoderSH rc(buf,1);
  rc.Init();
  if (framestats[ch].enc_mapped) {
    int minv=framestats[ch].minval + framestats[ch].mean;
    int maxv=framestats[ch].maxval + framestats[ch].mean;
    framestats[ch].pcm_map.SetRanges(minv,maxv);

    BMap bm(rc);
    auto &pcm=framestats[ch].pcm_map;
    BIntMap bmap(pcm.used,pcm.minval,pcm.maxval);
    BIntMap bmap_ref=(ch==0)
    ?BIntMap()
    :BIntMap(); //framestats[0].pcm_map.used,framestats[0].pcm_map.minval,framestats[0].pcm_map.maxval);

    bm.Decode(bmap,bmap_ref);

    pcm.BuildPrefixSums();
  }
  BitplaneCoder bc(framestats[ch].maxbpn,numsamples);
  bc.Decode(rc.decode_p1,dst);
  rc.Stop();
}


void FrameCoder::PrintProfile(SacProfile &profile)
{
    Predictor::tparam param;
    SetParam(param,profile);

    std::cout << '\n';
    std::cout << "lpc (nA " << std::round(profile.Get(24)) << " nM0 " << std::round(profile.Get(9));
    std::cout << ") (nB " << std::round(profile.Get(25)) << " nS0 " << std::round(profile.Get(26)) << " nS1 " << std::round(profile.Get(27)) << ")\n";
    std::cout << "  nu " << param.ols_nu0 << ' ' << param.ols_nu1 << '\n';
    std::cout << "  cov0 " << param.beta_sum0 << ' ' << param.beta_pow0 << ' ' << param.beta_add0 << "\n";
    std::cout << "  cov1 " << param.beta_sum1 << ' ' << param.beta_pow1 << ' ' << param.beta_add1 << "\n";
    std::cout << "lms0 ";
    for (int i=28;i<=30;i++) std::cout << std::round(profile.Get(i)) << ' ';
    std::cout << std::round(profile.Get(37));
    std::cout << '\n';
    std::cout << "lms1 ";
    for (int i=31;i<=33;i++) std::cout << std::round(profile.Get(i)) << ' ';
    std::cout << std::round(profile.Get(38));
    std::cout << '\n';
    std::cout << "mu ";
    for (std::size_t i=0;i<std::size(param.vmu0);i++)
      std::cout << (param.vmu0[i]*param.vn0[i]) << ' ';
    std::cout << '\n';
    std::cout << "mu_decay ";
    for (const auto &x : param.vmudecay0)
      std::cout << x << ' ';
    std::cout << '\n';
    std::cout << "pow_decay ";
    for (const auto &x : param.vpowdecay0)
      std::cout << x << ' ';
    std::cout << '\n';

    std::cout << "mu mix mu " << param.mu_mix0 << " " << param.mu_mix1 << '\n';
    std::cout << "mu mix beta " << param.mu_mix_beta0 << " " << param.mu_mix_beta1 << '\n';
    std::cout << "ch-ref " << param.ch_ref << "\n";
    std::cout << "bias mu " << param.bias_mu0 << ", " << param.bias_mu1 << " scale " << param.bias_decay0 << ' ' << param.bias_decay1 << '\n';
    std::cout << "lm " << param.lm_n << " gamma " << param.lm_alpha << '\n';
    std::cout << "proj alpha " << param.proj_alpha0 << " " << param.proj_alpha1 << '\n';
    std::cout << "ltp nlms_mu " << param.ltp_nlms_mu << " min_corr " << param.ltp_min_corr << '\n';
}

double FrameCoder::GetCost(const CostFunction *func,const tch_samples &samples,std::size_t samples_to_optimize) const
{
  // capture samples by ref
  const auto span_ch = [&samples,samples_to_optimize](int ch){
    return std::span{samples[ch].data(),samples_to_optimize};
  };

  double cost=0.0;
  if (cfg.mt_mode>1 && numchannels_>1) {

    std::vector <std::future<double>> threads;
    threads.reserve(numchannels_);

    for (int ch=0;ch<numchannels_;ch++) {
      //create span bevor task launch
      threads.emplace_back(std::async(
        std::launch::async,
        [func, src=span_ch(ch)]{
          return func->Calc(src);
        }));
    }
    for (auto &thr : threads)
      cost += thr.get();
  } else {
    for (int ch=0;ch<numchannels_;ch++)
      cost += func->Calc(span_ch(ch));
  }
  return cost;
}

void FrameCoder::Optimize(const FrameCoder::toptim_cfg &ocfg,SacProfile &profile,const std::vector<int>&params_to_optimize)
{
  int samples_to_optimize=std::min(numsamples_,static_cast<int>(std::ceil(framesize_*ocfg.fraction)));
  const int start_pos=(numsamples_-samples_to_optimize)/2;

  CostFunction *CostFunc=nullptr;
  switch (ocfg.optimize_cost)  {
    case FrameCoder::SearchCost::L1:CostFunc=new CostL1();break;
    case FrameCoder::SearchCost::RMS:CostFunc=new CostRMS();break;
    case FrameCoder::SearchCost::Golomb:CostFunc=new CostGolomb();break;
    case FrameCoder::SearchCost::Entropy:CostFunc=new CostEntropy();break;
    case FrameCoder::SearchCost::Bitplane:CostFunc=new CostBitplane();break;
    default:std::cerr << "  error: unknown FramerCoder::CostFunction\n";return;
  }

  const int ndim=params_to_optimize.size();
  vec1D xstart(ndim); // starting vector
  Opt::box_const pb(ndim); // set constraints
  for (int i=0;i<ndim;i++) {
    pb[i].xmin=profile.coefs[params_to_optimize[i]].vmin;
    pb[i].xmax=profile.coefs[params_to_optimize[i]].vmax;
    xstart[i]=profile.coefs[params_to_optimize[i]].vdef;
  }

  auto cost_func=[&](const vec1D &x) {
    // create thread safe copies for error and profile
    tch_samples tmp_error(numchannels_,std::vector<int32_t>(samples_to_optimize));
    SacProfile tmp_profile=profile;

    for (int i=0;i<ndim;i++) tmp_profile.coefs[params_to_optimize[i]].vdef=x[i];
    PredictFrame(tmp_profile,tmp_error,start_pos,samples_to_optimize,true);
    return GetCost(CostFunc,tmp_error,samples_to_optimize);
  };

  if (cfg.verbose_level>0) {
    std::string opt_str="";
    if (ocfg.optimize_search==FrameCoder::SearchMethod::DDS) opt_str="DDS";
    if (ocfg.optimize_search==FrameCoder::SearchMethod::DE) opt_str="DE";
    else if (ocfg.optimize_search==FrameCoder::SearchMethod::CMA) opt_str="CMA";
    std::cout << "\n " << opt_str << " " << ocfg.maxnfunc << "= ";
  }

  std::unique_ptr<Opt> myOpt;

  if (ocfg.optimize_search==FrameCoder::SearchMethod::DDS)
    myOpt = std::make_unique<OptDDS>(ocfg.dds_cfg,pb,cfg.verbose_level);
  else if (ocfg.optimize_search==FrameCoder::SearchMethod::DE)
    myOpt = std::make_unique<OptDE>(ocfg.de_cfg,pb,cfg.verbose_level);
  else if (ocfg.optimize_search==FrameCoder::SearchMethod::CMA)
    myOpt = std::make_unique<OptCMA>(ocfg.cma_cfg,pb,cfg.verbose_level);

  Opt::ppoint ret = myOpt->run(cost_func,xstart);

  // save optimal vector to baseprofile
  for (int i=0;i<ndim;i++)
    profile.coefs[params_to_optimize[i]].vdef=ret.second[i];

  if (cfg.verbose_level>0) {
    PrintProfile(profile);
  }

  delete CostFunc;
}

void FrameCoder::CnvError_S2U(const tch_samples &error,int numsamples)
{
  for (int ch=0;ch<numchannels_;ch++)
  {
    int32_t emax=0;
    for (int i=0;i<numsamples;i++) {
      const int32_t e_s2u=MathUtils::S2U(error[ch][i]);
      if (e_s2u>emax) emax=e_s2u;
      s2u_error[ch][i]=e_s2u;
    }
    framestats[ch].maxbpn=MathUtils::iLog2(emax);
  }
}

void FrameCoder::Predict()
{
  for (int ch=0;ch<numchannels_;ch++)
  {
    AnalyseMonoChannel(ch,numsamples_);
    //analyse sparse before mean removal
    if (cfg.sparse_pcm) {
      framestats[ch].pcm_map.Analyse(span_ci32(samples[ch].data(),numsamples_));
    }
    //remove mean
    if (cfg.zero_mean==0) {
      framestats[ch].mean = 0;
    } else if (framestats[ch].mean!=0) {
      for (int i=0;i<numsamples_;i++) samples[ch][i] -= framestats[ch].mean;
      framestats[ch].minval -= framestats[ch].mean;
      framestats[ch].maxval -= framestats[ch].mean;
    }
  }

  if (cfg.optimize)
  {
    // reset profile params
    // otherwise: starting point for optimization is the best point from the last frame
    if (cfg.ocfg.reset)
      base_profile.LoadBaseProfile();

    // optimize all params
    std::vector<int>lparam_base(base_profile.coefs.size());
    std::iota(std::begin(lparam_base),std::end(lparam_base),0);
    #if 1 //don't optimize p_alpha
      std::erase(lparam_base,56);
      std::erase(lparam_base,57);
    #endif
    #if 1 //don't optimize ltp param
      std::erase(lparam_base,58);
      std::erase(lparam_base,59);
    #endif
    Optimize(cfg.ocfg,base_profile,lparam_base);
  }
  PredictFrame(base_profile,error,0,numsamples_,false);
  CnvError_S2U(error,numsamples_);
}

void FrameCoder::Unpredict()
{
  UnpredictFrame(base_profile,numsamples_);
}

void FrameCoder::Encode()
{
  if (cfg.mt_mode && numchannels_>1)  {
    std::vector <std::jthread> threads;
    for (int ch=0;ch<numchannels_;ch++)
      threads.emplace_back(std::jthread(&FrameCoder::EncodeMonoFrame,this,ch,numsamples_));
  } else
    for (int ch=0;ch<numchannels_;ch++) EncodeMonoFrame(ch,numsamples_);
}

void FrameCoder::Decode()
{
  if (cfg.mt_mode && numchannels_>1) {
    std::vector <std::jthread> threads;
    for (int ch=0;ch<numchannels_;ch++)
      threads.emplace_back(std::jthread(&FrameCoder::DecodeMonoFrame,this,ch,numsamples_));
  } else
    for (int ch=0;ch<numchannels_;ch++)
      DecodeMonoFrame(ch,numsamples_);
}

void FrameCoder::EncodeProfile(const SacProfile &profile,std::vector <uint8_t>&buf)
{
  //assert(sizeof(float)==4);
  //std::cout << "number of coefs: " << profile.coefs.size() << " (" << profile_size_bytes_ << ")" << std::endl;

  uint32_t ix;
  for (int i=0;i<(int)profile.coefs.size();i++) {
     memcpy(&ix,&profile.coefs[i].vdef,4);
     //ix=*((uint32_t*)&profile.coefs[i].vdef);
     BitUtils::put32LH(&buf[4*i],ix);
  }
}

void FrameCoder::DecodeProfile(SacProfile &profile,const std::vector <uint8_t>&buf)
{
  uint32_t ix;
  for (int i=0;i<(int)profile.coefs.size();i++) {
     ix=BitUtils::get32LH(&buf[4*i]);
     memcpy(&profile.coefs[i].vdef,&ix,4);
     //profile.coefs[i].vdef=*((float*)&ix);
  }
}

void FrameCoder::EncodeBlockHeader(BlockHeader &header,const SacProfile::FrameStats &framestats)
{
  uint8_t *buf=header.data();
  BitUtils::put32LH(buf,framestats.blocksize);
  BitUtils::put32LH(buf+4,static_cast<uint32_t>(framestats.mean));
  BitUtils::put32LH(buf+8,static_cast<uint32_t>(framestats.minval));
  BitUtils::put32LH(buf+12,static_cast<uint32_t>(framestats.maxval));
  uint16_t flag=0;
  if (framestats.enc_mapped) {
    flag|=(1<<9);
    flag|=framestats.maxbpn_map;
  } else {
    flag|=framestats.maxbpn;
  }
  BitUtils::put16LH(buf+16,flag);
}

void FrameCoder::DecodeBlockHeader(const BlockHeader &header,SacProfile::FrameStats &framestats)
{
  const uint8_t *buf=header.data();
  framestats.blocksize=BitUtils::get32LH(buf);
  framestats.mean=static_cast<int32_t>(BitUtils::get32LH(buf+4));
  framestats.minval=static_cast<int32_t>(BitUtils::get32LH(buf+8));
  framestats.maxval=static_cast<int32_t>(BitUtils::get32LH(buf+12));

  uint16_t flag=BitUtils::get16LH(buf+16);
  framestats.enc_mapped=(flag>>9)!=0;
  framestats.maxbpn=flag&0xff;
}


EncodedFrame FrameCoder::TakeEncoded()
{
  EncodedFrame result;
  result.numsamples=numsamples_;
  result.profile.resize(profile_size_bytes_);
  EncodeProfile(base_profile,result.profile);
  result.channels.resize(numchannels_);

  for (int ch=0;ch<numchannels_;ch++)
  {
    auto &channel = result.channels[ch];
    framestats[ch].blocksize = encoded[ch].GetBufPos();
    EncodeBlockHeader(channel.header,framestats[ch]);
    std::swap(channel.data,encoded[ch]);
  }
  return result;
}


double FrameCoder::AnalyseStereoChannel(int ch0, int ch1, int numsamples)
{
  int32_t *src0=&(samples[ch0][0]);
  int32_t *src1=&(samples[ch1][0]);
  int64_t sum0=0,sum1=0,sum_m=0,sum_s=0;
  for (int i=0;i<numsamples;i++) {
    sum0+=fabs(src0[i]);
    sum1+=fabs(src1[i]);
    int32_t m=(src0[i]+src1[i]) / 2;
    int32_t s=(src0[i]-src1[i]);

    sum_m+=fabs(m);
    sum_s+=fabs(s);
  }
  int64_t c0 = sum0+sum1;
  int64_t c1 = sum_m+sum_s;
  return double(c0) / double(c1);
}

void FrameCoder::ApplyMs(int ch0, int ch1, int numsamples)
{
  int32_t *src0=&(samples[ch0][0]);
  int32_t *src1=&(samples[ch1][0]);
  for (int i=0;i<numsamples;i++) {
    int32_t m=(src0[i]+src1[i]) / 2;
    int32_t s=(src0[i]-src1[i]);
    src0[i]=m;
    src1[i]=s;
  }
}

void FrameCoder::AnalyseMonoChannel(int ch, int numsamples)
{
  int32_t *src=&(samples[ch][0]);

  if (numsamples) {
    int64_t sum=0;
    for (int i=0;i<numsamples;i++) {
        sum += src[i];
    }
    framestats[ch].mean = (int)std::floor(sum / (double)numsamples);

    int32_t minval = std::numeric_limits<int32_t>::max();
    int32_t maxval = std::numeric_limits<int32_t>::min();
    for (int i=0;i<numsamples;i++) {
      const int32_t val=src[i];
      if (val>maxval) maxval=val;
      if (val<minval) minval=val;
    }
    framestats[ch].minval = minval;
    framestats[ch].maxval = maxval;
    if (cfg.verbose_level>0) {
      std::cout << "  ch" << ch << " samples=" << numsamples;
      std::cout << ",mean=" << framestats[ch].mean << ",min=" << framestats[ch].minval << ",max=" << framestats[ch].maxval << "\n";
    }
  }
}

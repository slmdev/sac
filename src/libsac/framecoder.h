#ifndef FRAMECODER_H
#define FRAMECODER_H

#include "../common/bufio.h"
#include "../opt/dds.h"
#include "../opt/de.h"
#include "../opt/cma.h"
#include "profile.h"
#include "cost.h"

using BlockHeader=std::array<uint8_t,18>;

struct EncodedFrame {
  int numsamples=0;
  std::vector<uint8_t> profile;
  struct Channel {
    BlockHeader header{};
    BufIO data;
  };
  std::vector<Channel> channels;
};

class FrameCoder {
  using ChannelFunction=void (FrameCoder::*)(int,int);
  public:
    enum SearchCost {L1,RMS,Entropy,Golomb,Bitplane};
    enum SearchMethod {DDS,DE,CMA};

    using tch_samples=std::vector <std::vector<int32_t>>;

    struct toptim_cfg {
      OptDDS::DDSCfg dds_cfg;
      OptDE::DECfg de_cfg;
      OptCMA::CMACfg cma_cfg;
      int reset=0;
      double fraction=0;
      int maxnfunc=0;
      int num_threads=0;
      double sigma=0.2;
      int optk=4;
      SearchMethod optimize_search=SearchMethod::DDS;
      SearchCost optimize_cost=SearchCost::Entropy;
    };
    struct tsac_cfg {
      int optimize=0;
      int sparse_pcm=1;
      int zero_mean=1;
      int max_framelen=20;
      int verbose_level=0;
      int stereo_ms=0;
      int mt_mode=2;
      int mt_frames=1;
      int adapt_block=1;

      toptim_cfg ocfg;
      SacProfile profiledata;
    };
    FrameCoder(int numchannels,int framesize,const tsac_cfg &sac_cfg);
    void SetNumSamples(int nsamples){numsamples_=nsamples;};
    int GetNumSamples()const {return numsamples_;};
    void Predict();
    void Unpredict();
    void Encode();
    void Decode();
    EncodedFrame TakeEncoded();
    static void DecodeBlockHeader(const BlockHeader &header,SacProfile::FrameStats &framestats);
    void LoadProfile(const std::vector<uint8_t> &buf) {DecodeProfile(base_profile,buf);};
    int ProfileSize() const {return profile_size_bytes_;};
    tch_samples samples,error,s2u_error,s2u_error_map,pred;
    std::vector <BufIO> encoded,enc_mapped_tmp;
    std::vector <SacProfile::FrameStats> framestats;
  private:
    static int32_t RoundPred(double p_raw,const SacProfile::FrameStats &stats);
    void RunPrediction(const SacProfile &profile,int from,int numsamples,bool optimize,auto process);
    void ProcessChannels(ChannelFunction func);
    void EncodeBlockHeader(BlockHeader &header,const SacProfile::FrameStats &framestats);
    void CnvError_S2U(const tch_samples &error,int numsamples);
    void SetParam(Predictor::tparam &param,const SacProfile &profile,bool optimize=false);
    void PrintProfile(SacProfile &profile);
    void EncodeProfile(const SacProfile &profile,std::vector <uint8_t>&buf);
    void DecodeProfile(SacProfile &profile,const std::vector <uint8_t>&buf);
    void AnalyseMonoChannel(int ch, int numsamples);
    double AnalyseStereoChannel(int ch0, int ch1, int numsamples);
    void ApplyMs(int ch0, int ch1, int numsamples);
    //void InterChannel(int ch0,int ch1,int numsamples);
    int EncodeMonoFrame_Normal(int ch,int numsamples,BufIO &buf);
    int EncodeMonoFrame_Mapped(int ch,int numsamples,BufIO &buf);
    void Optimize(const FrameCoder::toptim_cfg &ocfg,SacProfile &profile,const std::vector<int>&params_to_optimize);
    double GetCost(const CostFunction *func,const tch_samples &samples,std::size_t samples_to_optimize) const;
    void PredictFrame(const SacProfile &profile,tch_samples &error,int from,int numsamples,bool optimize);
    void UnpredictFrame(const SacProfile &profile,int numsamples);
    double CalcRemapError(int ch, int numsamples);
    void EncodeMonoFrame(int ch,int numsamples);
    void DecodeMonoFrame(int ch,int numsamples);
    int numchannels_,framesize_,numsamples_;
    int profile_size_bytes_;
    SacProfile base_profile;
    tsac_cfg cfg;
};

#endif


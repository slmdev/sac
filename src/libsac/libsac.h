#ifndef CODEC_H
#define CODEC_H

#include <vector>
#include "../file/wav.h"
#include "../file/sac.h"
#include "framecoder.h"

class Codec {
  enum ErrorCode {COULD_NOT_WRITE};
  struct tsub_frame {
    int state=-1;
    int start=0;
    int length=0;
  };
  public:
    Codec(){};
    Codec(FrameCoder::tsac_cfg &sac_cfg):cfg(sac_cfg) {};
    int EncodeFile(Wav &myWav,Sac &mySac);
    //void EncodeFile(Wav &myWav,Sac &mySac,int profile,int optimize,int sparse_pcm);
    void DecodeFile(Sac &mySac,Wav &myWav);
    void ScanFrames(Sac &mySac);
  private:
    static void ReadBlockHeader(Sac &file,SacProfile::FrameStats &stats);
    void WriteFrame(Sac &file,EncodedFrame &frame);
    void ReadFrame(Sac &file,FrameCoder &frame);
    std::vector<Codec::tsub_frame> Analyse(const std::vector <std::vector<int32_t>>&samples,int blocksamples,int min_frame_length,int samples_read);
    void PushState(std::vector<Codec::tsub_frame> &sub_frames,Codec::tsub_frame &curframe,int min_frame_length,int block_state,int samples_block);
    std::pair<double,double> AnalyseSparse(std::span<const int32_t> buf);
    void PrintProgress(int samplesprocessed,int totalsamples);
    FrameCoder::tsac_cfg cfg;
    //int framesize;
};

#endif

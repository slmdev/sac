#include <algorithm>

#include <iomanip>
#include <stdexcept>
#include "libsac.h"
#include "framebatch.h"

using sac::detail::FrameBatch;

void Codec::ReadBlockHeader(Sac &file,SacProfile::FrameStats &stats)
{
  BlockHeader header;
  if (!file.file.read(reinterpret_cast<char*>(header.data()),header.size()))
    throw std::runtime_error("incomplete channel header");

  FrameCoder::DecodeBlockHeader(header,stats);
  if ((stats.blocksize<=0) || (stats.blocksize>file.getFileSize()-file.file.tellg()))
    throw std::runtime_error("invalid channel size");
}

void Codec::WriteFrame(Sac &file,EncodedFrame &frame)
{
  uint8_t buf[4];
  BitUtils::put32LH(buf,frame.numsamples);
  file.file.write(reinterpret_cast<char*>(buf),4);
  file.WriteData(frame.profile,frame.profile.size());
  for (auto &channel:frame.channels) {
    file.file.write(
      reinterpret_cast<char*>(channel.header.data()),channel.header.size());
    file.WriteData(channel.data.GetBuf(),channel.data.GetBufPos());
  }
}

void Codec::ReadFrame(Sac &file,FrameCoder &frame)
{
  uint8_t buf[4];
  if (!file.file.read(reinterpret_cast<char*>(buf),4))
    throw std::runtime_error("incomplete frame header");

  uint32_t n=BitUtils::get32LH(buf);//fix validate
  if (!n || n>file.mcfg.max_framesize)
    throw std::runtime_error("invalid frame length");

  frame.SetNumSamples(n);
  std::vector<uint8_t> profile(frame.ProfileSize());
  file.ReadData(profile,profile.size());
  if (!file.file)
    throw std::runtime_error("incomplete profile data");
  frame.LoadProfile(profile);
  for (int ch=0;ch<file.getNumChannels();ch++) {
    auto &stats=frame.framestats[ch];
    ReadBlockHeader(file,stats);
    file.ReadData(frame.encoded[ch].GetBuf(),stats.blocksize);
    if (!file.file)
      throw std::runtime_error("incomplete channel data");
  }
}

void Codec::PrintProgress(int samplesprocessed,int totalsamples)
{
  double r=samplesprocessed*100.0/(double)totalsamples;
  std::cout << "  " << samplesprocessed << "/" << totalsamples << ":" << std::setw(6) << miscUtils::ConvertFixed(r,1) << "%\r";
}

void Codec::ScanFrames(Sac &mySac)
{
  std::vector<SacProfile::FrameStats> framestats(mySac.getNumChannels());
  std::streampos fsize=mySac.getFileSize();

  SacProfile profile_tmp; //create dummy profile
  profile_tmp.LoadBaseProfile();
  const int size_profile_bytes=profile_tmp.coefs.size()*4;

  int frame_num=1;
  int coef_hdr_size=0;
  int block_hdr_size=0;
  while (mySac.file.tellg()<fsize) {
    uint8_t buf[12];
    mySac.file.read(reinterpret_cast<char*>(buf),4);
    int numsamples=BitUtils::get32LH(buf);
    std::cout << "Frame " << frame_num << ": " << numsamples << " samples "<< std::endl;

    mySac.file.seekg(size_profile_bytes,std::ios_base::cur); // skip profile coefs
    coef_hdr_size += size_profile_bytes;


    for (int ch=0;ch<mySac.getNumChannels();ch++) {
      ReadBlockHeader(mySac, framestats[ch]);
      block_hdr_size += BlockHeader{}.size(); //18-bytes
      std::cout << "  Channel " << ch << ": " << framestats[ch].blocksize << " bytes\n";
      std::cout << "    Bpn: " << framestats[ch].maxbpn << ", sparse_pcm: " << (framestats[ch].enc_mapped)
                << ", coder: " << (framestats[ch].enc_sample?"sample":"error") << std::endl;
      std::cout << "    mean: " << framestats[ch].mean << ", min: " << framestats[ch].minval << ", max: " << framestats[ch].maxval << std::endl;
      mySac.file.seekg(framestats[ch].blocksize, std::ios_base::cur);
    }
    frame_num++;
  }
  std::cout << "Frames   " << (frame_num-1) << '\n';
  std::cout << "Hdr_size " << (coef_hdr_size+block_hdr_size) << " (coefs " << coef_hdr_size << ",block " << block_hdr_size << ")\n";
}


std::pair<double,double> Codec::AnalyseSparse(std::span<const int32_t> buf)
{
  SparsePCM spcm;
  spcm.Analyse(buf);

  return {spcm.st.fraction_used,spcm.st.fraction_cost};
}

void Codec::PushState(std::vector<Codec::tsub_frame> &sub_frames,Codec::tsub_frame &curframe,int min_frame_length,int block_state=-1,int samples_block=0)
{
  if (block_state==curframe.state)
    curframe.length+=samples_block;
  else {
    if (curframe.length < min_frame_length && sub_frames.size()) // extend
    {
      sub_frames.back().length+=curframe.length;
    } else {
      if (cfg.verbose_level>1)
        std::cout << "push subframe of length " << curframe.length << " samples\n";
      sub_frames.push_back(curframe);

      if (samples_block) {
        curframe.state=block_state; // set new blockstate
        curframe.start+=curframe.length;
        curframe.length=samples_block;
      }
    }
  }
}

std::vector<Codec::tsub_frame> Codec::Analyse(const std::vector <std::vector<int32_t>>&samples,int blocksamples,int min_frame_length,int samples_read)
{
  std::vector<Codec::tsub_frame> sub_frames;

  int samples_processed=0;
  int nblock=0;

  Codec::tsub_frame curframe;

  while (samples_processed < samples_read)
  {
    int samples_left = samples_read-samples_processed;
    int samples_block = std::min(blocksamples,samples_left);
    double avg_cost=0,avg_used=0;
    for (unsigned ch=0;ch<samples.size();ch++)
    {
      auto [fused,fcost]=AnalyseSparse(std::span{&samples[ch][samples_processed],static_cast<unsigned>(samples_block)});
      avg_cost+=fcost;
      avg_used+=fused;
    }
    avg_cost /= (double)samples.size();
    avg_used /= (double)samples.size();
    int block_state=(avg_cost>1.35); // high threshold
    if (cfg.verbose_level>1) {
      std::cout << "  analyse block " << nblock << ' ' << samples_block << " sparse " << block_state << " (" << avg_cost << "," << avg_used << ")\n";
    }

    if (nblock==0)
    {
      curframe.state = block_state;
      curframe.length=samples_block;
      curframe.start=0;
    } else
      PushState(sub_frames,curframe,min_frame_length,block_state,samples_block);

    samples_processed += samples_block;
    nblock++;
  }

  if (curframe.length)
    PushState(sub_frames,curframe,min_frame_length);

  if (samples_processed != samples_read)
    std::cerr << "  warning: samples_processed != samples_read (" << samples_processed << "," << samples_read << ")\n";

  if (cfg.verbose_level>1) std::cout << "sub_frames\n";
  int64_t nlen=0;
  for (const auto &frame : sub_frames) {
    if (cfg.verbose_level>1) std::cout << "  " << frame.start << ' ' << frame.length << ' ' << frame.state << '\n';
    nlen+=frame.length;
  }
  if (nlen!=samples_read)
    std::cerr << "  warning: nlen != samples_read\n";
  return sub_frames;
}



int Codec::EncodeFile(Wav &myWav,Sac &mySac)
{
  uint32_t max_framesize=static_cast<uint32_t>(cfg.max_framelen)*myWav.getSampleRate();

  const int numchannels=myWav.getNumChannels();

  mySac.mcfg.max_framelen = cfg.max_framelen;

  mySac.WriteSACHeader(myWav);
  auto hdrpos = mySac.file.tellp();
  mySac.WriteMD5(myWav.md5ctx.digest);
  myWav.InitFileBuf(max_framesize);

  int samplescoded=0;
  int samplestocode=myWav.getNumSamples();
  FrameCoder::tch_samples csamples(myWav.getNumChannels(),std::vector<int32_t>(max_framesize));

  FrameBatch batch(numchannels,max_framesize,cfg,
  [&](FrameCoder &coder) {
      auto frame=coder.TakeEncoded();

      WriteFrame(mySac,frame);
      if (!mySac.file)
        throw std::runtime_error("frame write failed");
      samplescoded+=frame.numsamples;
      PrintProgress(samplescoded,myWav.getNumSamples());
    }
  );

  auto encode=[](FrameCoder &frame) {
    frame.Predict();
    frame.Encode();
  };

  while (samplestocode>0) {
      int samplesread=myWav.ReadSamples(csamples,max_framesize);
      if (!samplesread)
        throw std::runtime_error("unexpected EOF");

      std::vector<Codec::tsub_frame> sub_frames;
      if (cfg.adapt_block) {
        int block_len=myWav.getSampleRate()*3;
        int min_frame_len=myWav.getSampleRate()*3;
        sub_frames=Analyse(csamples,block_len,min_frame_len,samplesread);
      } else {
        sub_frames.push_back({0,0,samplesread});
      }

      for (const auto &subframe:sub_frames)
      {
        if (cfg.verbose_level)
          std::cout << "frame " << subframe.start << " state " << subframe.state << " len " << subframe.length << '\n';

        auto &myFrame=batch.next();

        for (int ch=0;ch<myWav.getNumChannels();ch++)
          std::copy_n(
            &csamples[ch][subframe.start],
            subframe.length,
            &myFrame.samples[ch][0]);

        myFrame.SetNumSamples(subframe.length);
        samplestocode-=subframe.length;
        batch.submit(encode);
      }
  }
  batch.flush();

  MD5::Finalize(&myWav.md5ctx);

  std::cout << "  MD5:     ";
  for (auto x : myWav.md5ctx.digest) std::cout << std::hex << (int)x;
  std::cout << std::dec << '\n';

  auto eofpos = mySac.file.tellp();
  mySac.file.seekp(hdrpos);
  mySac.WriteMD5(myWav.md5ctx.digest);
  mySac.file.seekp(eofpos);
  if (!mySac.file.flush())
    throw std::runtime_error("finalization failed");
  return 0;
}

void Codec::DecodeFile(Sac &mySac,Wav &myWav)
{
  const Sac::sac_cfg &file_cfg=mySac.mcfg;

  myWav.InitFileBuf(file_cfg.max_framesize);
  mySac.UnpackMetaData(myWav);
  myWav.WriteHeader();

  cfg.max_framelen=file_cfg.max_framelen;

  //FrameCoder myFrame(mySac.getNumChannels(),file_cfg.max_framesize,cfg);

  int64_t data_nbytes=0;
  int samplestodecode=mySac.getNumSamples();
  int samplesdecoded=0;

  FrameBatch batch(
    mySac.getNumChannels(),
    file_cfg.max_framesize,
    cfg,
    [&](FrameCoder &frame) {
      data_nbytes+=myWav.WriteSamples(
        frame.samples,
        frame.GetNumSamples()
      );

      if (!myWav.file)
        throw std::runtime_error("WAV write failed");
      samplesdecoded+=frame.GetNumSamples();
      PrintProgress(samplesdecoded,myWav.getNumSamples());
    }
  );

  while (samplestodecode>0) {
    auto &frame=batch.next();
    ReadFrame(mySac,frame);

    if (frame.GetNumSamples()>samplestodecode)
      throw std::runtime_error("excess samples");
    samplestodecode-=frame.GetNumSamples();

    batch.submit([](FrameCoder &f) {
      f.Decode();
      f.Unpredict();
    });
  }
  batch.flush();
  // pad odd sized data chunk
  if (data_nbytes&1) myWav.WriteData(std::vector<uint8_t>{0},1);
  myWav.WriteHeader();
}

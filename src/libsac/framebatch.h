#ifndef FRAMEBATCH_H
#define FRAMEBATCH_H

#include <deque>
#include <future>
#include "framecoder.h"

namespace sac::detail {

template<class Write>
class FrameBatch {
  int channels,capacity;
  const FrameCoder::tsac_cfg &cfg;
  Write write;

  std::deque<FrameCoder> frames;
  std::vector<std::future<void>> jobs;

public:
  FrameBatch(int channels,int capacity,
             const FrameCoder::tsac_cfg &cfg,
             Write write)
    :channels(channels),
     capacity(capacity),
     cfg(cfg),
     write(write)
  {
    if (cfg.mt_frames<1)
      throw std::invalid_argument("invalid frame count");
  }

  FrameCoder &next()
  {
    if (frames.size()==jobs.size())
      frames.emplace_back(channels,capacity,cfg);

    return frames[jobs.size()];
  }

  void submit(auto work)
  {
    auto &frame=frames[jobs.size()];

    if (cfg.mt_frames==1) {
      work(frame);
      write(frame);
      return;
    }

    jobs.emplace_back(
      std::async(std::launch::async,work,std::ref(frame))
    );

    if (jobs.size()==static_cast<std::size_t>(cfg.mt_frames))
      flush();
  }

  void flush()
  {
    for (std::size_t i=0;i<jobs.size();++i) {
      jobs[i].get();
      write(frames[i]);
    }

    jobs.clear();
  }
};

}

#endif


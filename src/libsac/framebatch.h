#ifndef FRAMEBATCH_H
#define FRAMEBATCH_H

#include <chrono>
#include <deque>
#include <future>
#include <semaphore>
#include <stdexcept>
#include <utility>
#include "framecoder.h"

namespace sac::detail {

template<class Write>
class FrameBatch {
  int channels,capacity;
  const FrameCoder::tsac_cfg &cfg;
  Write write;

  std::size_t limit,head=0;
  std::counting_semaphore<> workers{0};
  std::deque<FrameCoder> frames;

  // Futures must be destroyed before frames and workers.
  std::deque<std::future<void>> jobs;

  std::size_t tail() const
  {
    return (head+jobs.size())%limit;
  }

  void write_front()
  {
    jobs.front().get();
    write(frames[head]);
    jobs.pop_front();
    head=(head+1)%limit;
  }

public:
  FrameBatch(int channels,int capacity,
             const FrameCoder::tsac_cfg &cfg,
             Write write,int look_ahead=-1)
    :channels(channels),capacity(capacity),cfg(cfg),
     write(std::move(write))
  {
    const int n=cfg.mt_frames;

    if (n<1 || n>workers.max() || look_ahead < -1)
      throw std::invalid_argument(
        "invalid frame count or lookahead");

    if (look_ahead==-1)
      look_ahead=std::min(n/2,4);

    limit=n==1 ? 1 : std::size_t(n)+look_ahead;

    workers.release(n);
  }

  FrameCoder &next()
  {
    using namespace std::chrono_literals;

    // Block only when every frame slot is occupied.
    while (!jobs.empty() && (jobs.size()==limit ||
           jobs.front().wait_for(0s)==std::future_status::ready))
      write_front();

    const auto i=tail();

    if (i==frames.size())
      frames.emplace_back(channels,capacity,cfg);

    return frames[i];
  }

  void submit(auto work)
  {
    auto &frame=frames[tail()];

    if (limit==1) {
      work(frame);
      write(frame);
      return;
    }

    // Reserve a job before acquiring a worker permit.
    jobs.emplace_back();

    workers.acquire();

    try {
      jobs.back()=std::async(std::launch::async,
        [this,&frame,work=std::move(work)]() mutable {
          struct Release {
            std::counting_semaphore<> &s;
            ~Release() { s.release(); }
          } release{workers};

          work(frame);
        });
    } catch (...) {
      jobs.pop_back();
      workers.release();
      throw;
    }
  }

  void flush()
  {
    while (!jobs.empty())
      write_front();
  }
};

}

#endif

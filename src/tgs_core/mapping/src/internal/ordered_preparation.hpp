#pragma once
#include <algorithm>
#include <condition_variable>
#include <exception>
#include <future>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace tgs {
// Bounded read-only preparation, followed by original-order commits. Capacity
// bounds temporary storage only: every model is processed, with no input cap.
template<class Value,class Prepare,class Consume>
void orderedPrepare(size_t count,size_t workers,size_t capacity,Prepare prepare,Consume consume) {
 if(!count)return;
 if(!workers||!capacity)throw std::invalid_argument("Empty preparation pool");
 workers=std::min(workers,count);capacity=std::min(capacity,count);
 std::mutex mutex;std::condition_variable changed;
 size_t next=0,consumed=0;bool stopped=false;
 std::exception_ptr failure;
 std::vector<std::unique_ptr<Value>> ready(capacity);
 std::vector<std::future<void>> tasks;
 auto stop=[&]{std::lock_guard<std::mutex> lock(mutex);stopped=true;changed.notify_all();};
 auto join=[&]{for(auto& task:tasks)task.get();};
 try {
  for(size_t worker=0;worker<workers;++worker)tasks.push_back(std::async(std::launch::async,[&]{
   try {
    for(;;) {
     size_t row;
     {
      std::unique_lock<std::mutex> lock(mutex);
      changed.wait(lock,[&]{return stopped||next==count||next-consumed<capacity;});
      if(stopped||next==count)return;
      row=next++;
     }
     std::unique_ptr<Value> item(new Value(prepare(row)));
     {
      std::lock_guard<std::mutex> lock(mutex);
      if(stopped)return;
      if(ready[row%capacity])throw std::logic_error("Occupied preparation slot");
      ready[row%capacity]=std::move(item);
     }
     changed.notify_all();
    }
   } catch(...) {
    std::lock_guard<std::mutex> lock(mutex);
    if(!failure)failure=std::current_exception();
    stopped=true;changed.notify_all();
   }
  }));
  for(size_t row=0;row<count;++row) {
   std::unique_ptr<Value> item;
   {
    std::unique_lock<std::mutex> lock(mutex);
    changed.wait(lock,[&]{return failure||bool(ready[row%capacity]);});
    if(failure)std::rethrow_exception(failure);
    item=std::move(ready[row%capacity]);++consumed;
   }
   changed.notify_all();
   consume(row,std::move(*item));
  }
 } catch(...) {
  auto error=std::current_exception();stop();join();std::rethrow_exception(error);
 }
 stop();join();
 if(failure)std::rethrow_exception(failure);
}
}

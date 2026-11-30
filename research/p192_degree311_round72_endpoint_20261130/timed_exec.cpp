// Resource receipt for a child command; no curve arithmetic or derived score.
#include <nlohmann/json.hpp>
#include <chrono>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
using J=nlohmann::json;
static long long micros(timeval v){return static_cast<long long>(v.tv_sec)*1000000LL+v.tv_usec;}
int main(int argc,char**argv){
  if(argc<3){std::cerr<<"timed_exec RECEIPT COMMAND [ARGS...]\n";return 2;}
  int fd=open(argv[1],O_WRONLY|O_CREAT|O_EXCL,0600);
  if(fd<0){std::cerr<<"exclusive receipt: "<<std::strerror(errno)<<'\n';return 2;}
  auto start=std::chrono::steady_clock::now();pid_t pid=fork();
  if(pid<0){close(fd);std::cerr<<"fork failed\n";return 2;}
  if(pid==0){close(fd);execvp(argv[2],argv+2);std::cerr<<"exec: "<<std::strerror(errno)<<'\n';_exit(127);}
  int status=0;rusage usage{};pid_t got;
  do{got=wait4(pid,&status,0,&usage);}while(got<0&&errno==EINTR);
  if(got<0){close(fd);std::cerr<<"wait4 failed\n";return 2;}
  int code=WIFEXITED(status)?WEXITSTATUS(status):(WIFSIGNALED(status)?128+WTERMSIG(status):255);
  J args=J::array();for(int i=2;i<argc;++i)args.push_back(argv[i]);
  J r={{"schema","endpoint-command-resource/v1"},{"argv",args},{"exit",code},
    {"wall_ns",std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now()-start).count()},
    {"user_cpu_us",micros(usage.ru_utime)},{"system_cpu_us",micros(usage.ru_stime)},
    {"max_rss_kib",usage.ru_maxrss},{"raw_wait_status",status},
    {"boundary","wait4 child-command resource observation including timeout/taskset wrapper and process startup; descriptive only, not solver online timing"}};
  if(WIFSIGNALED(status))r["signal"]=WTERMSIG(status);
  std::string bytes=r.dump(2)+"\n";size_t done=0;
  while(done<bytes.size()){ssize_t n=write(fd,bytes.data()+done,bytes.size()-done);if(n<0&&errno==EINTR)continue;if(n<=0){close(fd);return 2;}done+=size_t(n);}
  if(fsync(fd)!=0){close(fd);return 2;}close(fd);return code;
}

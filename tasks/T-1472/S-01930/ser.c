// Checkpoint serialization calibration: pack n DP records (32 bytes: x,y,a,b) and (disk) write+fsync to a file, or (mem) memcpy to a buffer.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>
#include <fcntl.h>
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec*1e9+t.tv_nsec;}
int main(int argc,char**argv){
  const char*path=argv[1];int reps=atoi(argv[2]);int sizes[]={250,500,1000,2000,4000,8000,16000,32000};
  uint64_t*src=malloc(32000*32);for(int i=0;i<32000*4;i++)src[i]=0x9E3779B97F4A7C15ULL*(i+1);
  uint64_t*buf=malloc(32000*32);
  for(int s=0;s<8;s++){int n=sizes[s];double td=0,tm=0;
    for(int k=0;k<reps;k++){
      double t0=now();for(int i=0;i<n;i++){memcpy(buf+4*i,src+4*i,32);}volatile uint64_t sink=buf[1];(void)sink;tm+=now()-t0;
      t0=now();int fd=open(path,O_WRONLY|O_CREAT|O_TRUNC,0644);size_t tot=0;while(tot<(size_t)n*32){ssize_t w=write(fd,(char*)buf+tot,(size_t)n*32-tot);if(w<=0)return 1;tot+=w;}
      fsync(fd);close(fd);td+=now()-t0;}
    printf("{\"n\":%d,\"bytes\":%d,\"disk_ns\":%.0f,\"mem_ns\":%.0f,\"reps\":%d}\n",n,n*32,td/reps,tm/reps,reps);}
  unlink(path);return 0;}

#include <zlib.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>
// Preserve coefficient text exactly; change only the proved coordinate and
// block indices. Constant and variable streams were separately certified.
int main(int argc,char**argv){
 try{
  if(argc!=9)throw std::runtime_error("expected output drop newblock oldblock order oldvars const variables");
  int drop=std::stoi(argv[2]),nb=std::stoi(argv[3]),ob=std::stoi(argv[4]),order=std::stoi(argv[5]),nv=std::stoi(argv[6]);
  gzFile out=gzopen(argv[1],"wb1");if(!out)throw std::runtime_error("output open failed");gzbuffer(out,1<<20);
  unsigned long long input=0,lines=0,dropped=0;char buf[8192],prefix[100];
  for(int arg=7;arg<=8;arg++){
   gzFile in=gzopen(argv[arg],"rb");if(!in)throw std::runtime_error("input open failed");gzbuffer(in,1<<20);
   while(gzgets(in,buf,sizeof(buf))){
    std::string line(buf);if(line.empty()||line.back()!='\n')throw std::runtime_error("truncated line");
    char *p=buf,*end;int m=std::strtol(p,&end,10);p=end;int b=std::strtol(p,&end,10);p=end;
    int i=std::strtol(p,&end,10);p=end;int j=std::strtol(p,&end,10);p=end;
    while(*p==' '||*p=='\t')p++;
    if(b!=ob||i<1||j<i||j>order||m<0||m>nv)throw std::runtime_error("source SDPA indices inconsistent");
    if((arg==7&&m!=0)||(arg==8&&m==0))throw std::runtime_error("constant/shared layout inconsistent");
    input++;if(m==drop){dropped++;continue;}if(m>drop)m--;
    int n=std::snprintf(prefix,sizeof(prefix),"%d %d %d %d ",m,nb,i,j);
    if(gzwrite(out,prefix,n)!=n||gzwrite(out,p,std::char_traits<char>::length(p))<=0)throw std::runtime_error("write failed");
    lines++;
   }
   int err=0;gzerror(in,&err);if(err!=Z_OK&&err!=Z_STREAM_END)throw std::runtime_error("gzip read failed");
   if(gzclose(in)!=Z_OK)throw std::runtime_error("gzip close failed");
  }
  if(gzclose(out)!=Z_OK)throw std::runtime_error("output close failed");
  std::printf("{\"Passed\":true,\"InputLines\":%llu,\"Lines\":%llu,\"DroppedGaugeLines\":%llu,\"CoefficientTextUnchanged\":true}\n",input,lines,dropped);
 }catch(const std::exception&e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}

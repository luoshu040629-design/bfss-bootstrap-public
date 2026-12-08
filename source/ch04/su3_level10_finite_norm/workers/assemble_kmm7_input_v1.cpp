#include <zlib.h>
#include <cstdio>
#include <string>
#include <vector>
#include <sstream>
#include <stdexcept>
struct Reader {
 gzFile f;std::string pending;char buf[1<<20];bool eof=false;size_t at=0;
 explicit Reader(const char *p){f=gzopen(p,"rb");if(!f)throw std::runtime_error("open gzip input");gzbuffer(f,1<<20);}
 bool line(std::string &s){for(;;){auto q=pending.find('\n',at);if(q!=std::string::npos){s.assign(pending,at,q-at+1);at=q+1;return true;}if(at){pending.erase(0,at);at=0;}if(eof){if(!pending.empty())throw std::runtime_error("unterminated record");return false;}int n=gzread(f,buf,sizeof(buf));if(n<0)throw std::runtime_error("gzip read");if(!n)eof=true;else pending.append(buf,n);if(pending.size()>32*1024*1024)throw std::runtime_error("oversized record");}}
 ~Reader(){if(f)gzclose(f);}
};
void put(gzFile f,const std::string &s){if(gzwrite(f,s.data(),s.size())!=(int)s.size())throw std::runtime_error("gzip write");}
int main(int argc,char **argv){try{
 if(argc<7||(argc-3)%4)throw std::runtime_error("out header [block order variables constants-or-dash]...");
 std::string s;std::vector<std::string> head;{Reader r(argv[2]);while(r.line(s))head.push_back(s);}
 if(head.size()!=5||head[0]!="* sdpb.objectiveConst 0\n")throw std::runtime_error("unexpected header");int variables=std::stoi(head[1]),blocks=std::stoi(head[2]);if(variables<1||blocks<1)throw std::runtime_error("invalid shape");
 std::vector<int> orders;{std::istringstream r(head[3]);int n;while(r>>n){if(n<1)throw std::runtime_error("nonpositive order");orders.push_back(n);}}if((int)orders.size()!=blocks)throw std::runtime_error("order count");
 int objective_sign=0;{std::istringstream r(head[4]);int v,count=0;while(r>>v){if(!count){if(v!=1&&v!=-1)throw std::runtime_error("objective is not signed K");objective_sign=v;}else if(v!=0)throw std::runtime_error("unexpected non-K objective");count++;}if(count!=variables)throw std::runtime_error("objective length");}
 gzFile out=gzopen(argv[1],"wb1");if(!out)throw std::runtime_error("open gzip output");gzbuffer(out,1<<20);for(auto &h:head)put(out,h);unsigned long long vr=0,cr=0,removed=0;
 for(int a=3;a<argc;a+=4){int block=std::stoi(argv[a]),order=std::stoi(argv[a+1]);if(block<1||block>blocks||orders[block-1]!=order)throw std::runtime_error("invalid requested block");bool split=std::string(argv[a+3])!="-";int tau_count=0;
  for(int mode=0;mode<(split?2:1);mode++){Reader r(argv[a+2+mode]);while(r.line(s)){int k,b,i,j;std::string value,extra;std::istringstream row(s);if(!(row>>k>>b>>i>>j>>value)||(row>>extra)||k<0||k>variables+1||b!=block||i<1||j<i||j>order)throw std::runtime_error("invalid coefficient record");
   if(k==variables+1){if(mode||i!=j||value!="-1")throw std::runtime_error("unexpected auxiliary tau term");tau_count++;removed++;continue;}
   if(split&&mode==0&&k==0)continue;if(mode==1&&k!=0)throw std::runtime_error("constant stream has a variable");if(k)vr++;else cr++;put(out,s);
  }}if(tau_count!=order)throw std::runtime_error("auxiliary diagonal count does not match order");
 }
 if(gzclose(out)!=Z_OK)throw std::runtime_error("gzip close");std::printf("{\"Passed\":true,\"Variables\":%d,\"Blocks\":%d,\"KObjectiveSign\":%d,\"VariableRecords\":%llu,\"ConstantRecords\":%llu,\"RemovedTauRecords\":%llu}\n",variables,blocks,objective_sign,vr,cr,removed);
}catch(const std::exception &e){std::fprintf(stderr,"%s\n",e.what());return 1;}}

#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
constexpr uint64_t P=1000033;
constexpr int N=6654;
using Row=std::vector<std::pair<uint32_t,uint32_t>>;
uint32_t power(uint64_t a,uint64_t b){uint64_t r=1;for(;b;b>>=1,a=a*a%P)if(b&1)r=r*a%P;return r;}
uint32_t get(std::ifstream& f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("truncated modular form");return v;}
int main(int argc,char**argv){try{
 if(argc!=3)throw std::runtime_error("manifest output");
 std::ifstream manifest(argv[1]);std::ofstream out(argv[2]);std::string path;
 std::vector<Row> basis(N);std::vector<uint32_t> v(N);int rank=0,fi=0;uint64_t rows=0;
 while(std::getline(manifest,path)){
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error(path);uint32_t count=get(in);
  for(uint32_t ri=0;ri<count;ri++){
   std::fill(v.begin(),v.end(),0);uint32_t len=get(in);
   for(uint32_t j=0;j<len;j++){uint32_t c=get(in),a=get(in);if(c>=N||a>=P)throw std::runtime_error("bad coefficient");v[c]=a;}
   int pivot=-1;
   for(int c=0;c<N;c++){
    uint64_t a=v[c];if(!a)continue;
    if(basis[c].empty()){pivot=c;break;}
    for(auto e:basis[c])v[e.first]=(v[e.first]+P-(a*e.second)%P)%P;
   }
   if(pivot>=0){uint64_t a=power(v[pivot],P-2);auto& row=basis[pivot];
    for(int c=pivot;c<N;c++)if(v[c])row.emplace_back(c,v[c]*a%P);
    out<<fi<<' '<<ri<<' '<<pivot<<'\n';out.flush();rank++;
   }
   rows++;
  }
  std::cerr<<"file "<<fi<<" rank "<<rank<<" rows "<<rows<<std::endl;fi++;
 }
 std::cerr<<"FINISHED rank "<<rank<<" rows "<<rows<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}

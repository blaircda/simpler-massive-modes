// own sparse row elimination mod P: returns rank. dense accumulator, pivots stored sparse
#include <vector>
#include <cstdint>
#include <algorithm>
#include <numeric>
typedef int64_t i64; typedef std::vector<std::pair<int,int>> Row;
static i64 pw(i64 a,i64 e,i64 P){i64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
extern "C" int rankp(int nr,int nc,const i64*ptr,const int*idx,const i64*val,i64 P){
  std::vector<int> ord(nr); std::iota(ord.begin(),ord.end(),0);
  std::sort(ord.begin(),ord.end(),[&](int a,int b){return ptr[a+1]-ptr[a]<ptr[b+1]-ptr[b];});
  std::vector<Row> piv(nc); std::vector<i64> acc(nc,0); int rk=0;
  for(int q:ord){ int lo=nc;
    for(i64 k=ptr[q];k<ptr[q+1];k++){acc[idx[k]]=(acc[idx[k]]+val[k]%P+P)%P; lo=std::min(lo,idx[k]);}
    int pc=-1;
    for(int c=lo;c<nc;c++){ if(!acc[c])continue;
      if(piv[c].empty()){ if(pc<0)pc=c; continue;}
      i64 f=P-acc[c]; for(auto&e:piv[c]) acc[e.first]=(acc[e.first]+f*e.second)%P; }
    if(pc>=0){ i64 iv=pw(acc[pc],P-2,P); Row r; for(int c=pc;c<nc;c++) if(acc[c]) r.push_back({c,(int)(acc[c]*iv%P)}); piv[pc]=r; rk++; }
    for(int c=lo;c<nc;c++)acc[c]=0;
  } return rk; }

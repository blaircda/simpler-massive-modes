#include <cstdint>
#include <vector>
#include <algorithm>
// One elimination, delayed reduction (p<2^20, so 2^24 updates fit in 64 bits). r[0]=rank of first n1 rows, r[1]=full rank.
extern "C" void rank2(int nr,int n1,int nc,const int64_t*ptr,const int32_t*idx,const int64_t*val,int64_t p,int*r){
  std::vector<std::vector<uint32_t>> D(nc); std::vector<std::vector<std::pair<int,uint32_t>>> S(nc); std::vector<char> has(nc,0);
  int rank=0; r[0]=-1; std::vector<uint64_t> w(nc);
  auto inv=[&](int64_t a){int64_t x=1,e=p-2;a%=p;while(e){if(e&1)x=x*a%p;a=a*a%p;e>>=1;}return x;};
  for(int i=0;i<nr;i++){ if(i==n1) r[0]=rank; if(rank==nc) continue;
    std::fill(w.begin(),w.end(),0); int lo=nc;
    for(int64_t k=ptr[i];k<ptr[i+1];k++){int64_t v=val[k]%p;if(v<0)v+=p;w[idx[k]]+=v;lo=std::min(lo,idx[k]);}
    for(int c=lo;c<nc;c++){ if(!w[c]||!(w[c]%=p))continue;
      if(!has[c]){ int64_t iv=inv(w[c]); int nz=0; for(int d=c;d<nc;d++){w[d]=(w[d]%p)*iv%p; nz+=w[d]!=0;}
        if(nz*6<nc-c){ for(int d=c;d<nc;d++) if(w[d]) S[c].push_back({d,(uint32_t)w[d]}); }
        else { D[c].resize(nc-c); for(int d=c;d<nc;d++) D[c][d-c]=w[d]; }
        has[c]=1; rank++; break; }
      uint64_t m=p-w[c];
      if(!S[c].empty()) for(auto&e:S[c]) w[e.first]+=m*e.second;
      else { const uint32_t*q=D[c].data(); uint64_t*ww=w.data()+c; int L=nc-c; for(int d=0;d<L;d++) ww[d]+=m*q[d]; } } }
  if(r[0]<0) r[0]=rank; r[1]=rank; }

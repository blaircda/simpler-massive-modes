// referee: echelon + nullspace mod p (p<2^20), dense rows with delayed reduction
#include <cstdint>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstring>
typedef uint64_t u64; typedef uint32_t u32; typedef int64_t i64;
static i64 pw(i64 a,i64 e,i64 p){i64 r=1;a%=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
struct Ech{int nc;i64 p;std::vector<std::vector<u32>> R;std::vector<int> piv;int rank;};
static void run(Ech&E,int nr,const i64*ptr,const int*idx,const i64*val){
  int nc=E.nc;i64 p=E.p;std::vector<int> o(nr);std::iota(o.begin(),o.end(),0);
  std::stable_sort(o.begin(),o.end(),[&](int a,int b){return ptr[a+1]-ptr[a]<ptr[b+1]-ptr[b];});
  std::vector<u64> w(nc);
  for(int q:o){ if(E.rank==nc)break; std::fill(w.begin(),w.end(),0);int lo=nc;
    for(i64 k=ptr[q];k<ptr[q+1];k++){i64 v=val[k]%p;if(v<0)v+=p;w[idx[k]]+=v;lo=std::min(lo,idx[k]);}
    for(int c=lo;c<nc;c++){ if(!w[c]||!(w[c]%=p))continue;
      if(E.R[c].empty()){i64 iv=pw(w[c],p-2,p);E.R[c].resize(nc-c);for(int d=c;d<nc;d++)E.R[c][d-c]=(w[d]%p)*iv%p;E.rank++;break;}
      u64 m=p-w[c];const u32*r=E.R[c].data();u64*x=w.data()+c;int L=nc-c;for(int d=0;d<L;d++)x[d]+=m*r[d];}}
}
extern "C" int rk(int nr,int nc,const i64*ptr,const int*idx,const i64*val,i64 p){Ech E;E.nc=nc;E.p=p;E.R.resize(nc);E.rank=0;run(E,nr,ptr,idx,val);return E.rank;}
// nullspace: out has room for maxnull*nc entries; returns nullity
extern "C" int nullsp(int nr,int nc,const i64*ptr,const int*idx,const i64*val,i64 p,i64*out,int maxnull){
  Ech E;E.nc=nc;E.p=p;E.R.resize(nc);E.rank=0;run(E,nr,ptr,idx,val);int k=0;
  for(int f=0;f<nc;f++){ if(!E.R[f].empty())continue; if(k<maxnull){i64*x=out+(i64)k*nc;std::fill(x,x+nc,0);x[f]=1;
      for(int c=f-1;c>=0;c--){ if(E.R[c].empty())continue;u64 s=0;const u32*r=E.R[c].data();for(int d=c+1;d<=f;d++)if(x[d])s=(s+(u64)r[d-c]*x[d])%p;x[c]=(p-s)%p;}}
    k++;}
  return k;}

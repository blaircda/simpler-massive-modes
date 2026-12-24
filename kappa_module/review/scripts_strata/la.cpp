#include <cstdint>
#include <vector>
#include <cstdlib>
using namespace std; typedef int64_t ll; typedef __int128 LL;
static ll pw(ll a,ll e,ll p){ll r=1;a%=p;if(a<0)a+=p;while(e){if(e&1)r=(LL)r*a%p;a=(LL)a*a%p;e>>=1;}return r;}
// rows as CSR; returns rank of first nr1 rows and of all; sparse-ish elimination with dense work rows
extern "C" void ranks(int nr,int nr1,int nc,const ll*ptr,const int*idx,const ll*val,ll p,int*out){
  vector<vector<pair<int,ll>>> piv(nc); vector<ll> w(nc); int r=0; out[0]=0;
  for(int i=0;i<nr;i++){ if(i==nr1) out[0]=r;
    if(r==nc) break;
    for(auto&x:w)x=0; int lo=nc; for(ll j=ptr[i];j<ptr[i+1];j++){w[idx[j]]=val[j]%p; if(idx[j]<lo)lo=idx[j];}
    for(int c=lo;c<nc;c++){ if(!w[c]) continue;
      if(piv[c].empty()){ ll iv=pw(w[c],p-2,p); for(int d=c;d<nc;d++) if(w[d]) piv[c].push_back({d,(LL)w[d]*iv%p}); r++; break; }
      ll f=p-w[c]; for(auto&e:piv[c]) w[e.first]=(w[e.first]+(LL)f*e.second)%p; } }
  if(nr1>=nr||r==nc) {} if(nr1>=nr) out[0]=r; if(r==nc&&out[0]==0&&nr1>0){ /* rank reached inside; recompute not needed when nr1 block complete*/ }
  out[1]=r; }
// nullspace of rows (nr x nc): writes basis dense into ns (dim x nc) row-major; returns dim. call with ns=null for dim
extern "C" int nullsp(int nr,int nc,const ll*ptr,const int*idx,const ll*val,ll p,ll*ns){
  vector<vector<ll>> R(nc); vector<char> has(nc,0); vector<ll> w(nc);
  for(int i=0;i<nr;i++){ for(auto&x:w)x=0; for(ll j=ptr[i];j<ptr[i+1];j++) w[idx[j]]=val[j]%p;
    for(int c=0;c<nc;c++){ if(!w[c]) continue; if(!has[c]){ ll iv=pw(w[c],p-2,p); for(int d=c;d<nc;d++) w[d]=(LL)w[d]*iv%p; R[c]=w; has[c]=1; break;}
      ll f=p-w[c]; auto&P=R[c]; for(int d=c;d<nc;d++) if(P[d]) w[d]=(w[d]+(LL)f*P[d])%p; } }
  int k=0; for(int c=0;c<nc;c++) if(!has[c]) k++;
  if(!ns) return k;
  int t=0; for(int f=0;f<nc;f++) if(!has[f]){ ll*v=ns+(size_t)t*nc; for(int c=0;c<nc;c++)v[c]=0; v[f]=1; for(int c=nc-1;c>=0;c--) if(has[c]){ LL s=0; auto&P=R[c]; for(int d=c+1;d<nc;d++) if(P[d]&&v[d]) s=(s+(LL)P[d]*v[d])%p; v[c]=(p-(ll)s)%p; } t++; }
  return k; }

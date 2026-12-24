// own engine: so(8)-character valued series. factors on monomials X^G nu^v e^w ; output irreps multiplicities
#include <bits/stdc++.h>
using namespace std; typedef uint32_t u32; typedef long long ll;
int k,Gmax,vcap; string mode;
struct Fac{int type; int dG,dv; int s; array<int,4> w;}; // type 0: 1/(1-m), 1: (1+s m)
vector<Fac> fac; int offG=0,offv=0,sg=1;  // offG doubled
vector<array<int,4>> V,S,C;
int W,M;
struct Cell{vector<u32> a[2];};
map<pair<int,int>,Cell> T;
inline int idx(const array<int,4>&w,int c){ // doubled weights parity c
  int r=0; for(int i=0;i<4;i++){int x=w[i]+W; if(x<0||x>2*W) return -1; r=r*M+(x>>1);} return r;}
int main(int ac,char**av){
  mode=av[1]; int X=getenv("VAR")?atoi(getenv("VAR")):0; k=atoi(av[2]); Gmax=atoi(av[3]); vcap=ac>4?atoi(av[4]):1000; // Gmax = doubled grade ABOVE offset
  for(int a=0;a<4;a++)for(int s=1;s>=-1;s-=2){array<int,4>w{};w[a]=2*s;V.push_back(w);}
  for(int m=0;m<16;m++){array<int,4>w;int c=0;for(int a=0;a<4;a++){w[a]=(m>>a&1)?-1:1;c+=(m>>a&1);} (c%2?C:S).push_back(w);}
  bool st=mode=="strata";
  // grade: strata: 2(q-k nu) ; pole: 2q
  auto g2=[&](int q2,int v){return st? q2-2*k*v : q2;};
  auto addmono=[&](int q2,int v,int type,int s,array<int,4> w){ // boson 1/(1-m) or fermion (1+s m), flips if grade<0
    int g=g2(q2,v);
    if(g>0||(g==0&&type==1)) {if(g<=Gmax) fac.push_back({type,g,v,s,w});return;}
    array<int,4> nw; for(int i=0;i<4;i++) nw[i]=-w[i];
    assert(g<0);
    if(type==0){ sg=-sg; offG-=g; offv-=v; for(int i=0;i<4;i++) if(w[i]) {} if(-g<=Gmax) fac.push_back({0,-g,-v,1,nw}); }
    else { if(s<0) sg=-sg; offG+=g; offv+=v; if(-g<=Gmax) fac.push_back({1,-g,-v,s,nw}); }
  };
  if((k-1)%2 && X!=5) sg=-1; offG+=g2(2*(k-1+(X==3?0:k/2)),k-1); offv+=k-1;
  array<int,4> z{};
  for(int n=2;n<=k;n++) { if(X==4) fac.push_back({1,2*n,0,-1,z}); else addmono(2*n,2,1,-1,z);}
  for(int m=1;m<k;m++) if(2*m<=Gmax) fac.push_back({0,2*m,0,1,z});
  for(int j=1;j<=k+Gmax/2+2;j++) if(j!=k) for(auto&w:V) addmono(2*j,1,0,1,w);
  for(int m=1;2*m<k;m++) for(auto&w:(X==1?S:C)) addmono(k-2*m,0,1,1,w);
  for(int i=1;i<=k+Gmax/2+2;i++) for(auto&w:S) addmono(k+2*i,1,1,1,w);
  // bounds: max weight coordinate and v-range by DP
  vector<int> mx(Gmax+1,-1000); mx[0]=(k%2==0)?2:0; 
  sort(fac.begin(),fac.end(),[](const Fac&a,const Fac&b){return a.dG>b.dG;});
  for(auto&f:fac){int w=f.w[0]; if(w<=0) continue;
    if(f.dG==0) {for(int g=0;g<=Gmax;g++) mx[g]+=w;}
    else if(f.type==0) for(int g=f.dG;g<=Gmax;g++) mx[g]=max(mx[g],mx[g-f.dG]+w);
    else for(int g=Gmax;g>=f.dG;g--) mx[g]=max(mx[g],mx[g-f.dG]+w);}
  W=*max_element(mx.begin(),mx.end()); if(W%2) W++; W=max(W,2); M=W+1;  // parity: (w+W)>>1 injective in each class
  size_t SZ=(size_t)M*M*M*M;
  auto alloc=[&](Cell&c,int p){ if(c.a[p].empty()) c.a[p].assign(SZ,0); };
  {Cell&c=T[{0,0}]; if(k%2){alloc(c,0); c.a[0][idx(z,0)]=1;} else {alloc(c,0);alloc(c,1); for(auto&w:V) c.a[0][idx(w,0)]+=1; for(auto&w:(X==2?C:S)) c.a[1][idx(w,1)]+=1;}}
  auto addshift=[&](vector<u32>&D,const vector<u32>&F,const Fac&f,int pc){ // D[x+w]+=s F[x], F parity class pc
    int d[4],lo[4],hi[4]; int nc=pc^(abs(f.w[0])&1);
    // class pc: index i <-> w=2i-W + (pc?1:0)  [since (w+W)>>1]; W even
    for(int i=0;i<4;i++){ int sh=f.w[i]+pc-nc; d[i]=sh/2; lo[i]=max(0,-d[i]); hi[i]=min(M,M-d[i]); }
    u32 s=f.type==0?1u:(u32)f.s; ptrdiff_t off=((ptrdiff_t)((d[0]*M+d[1])*M+d[2])*M+d[3]);
    for(int a=lo[0];a<hi[0];a++)for(int b=lo[1];b<hi[1];b++)for(int c=lo[2];c<hi[2];c++){
      const u32*p=&F[(((size_t)a*M+b)*M+c)*M]; u32*q=D.data()+(((ptrdiff_t)(a*M+b)*M+c)*M)+off;
      if(s==1u) for(int e=lo[3];e<hi[3];e++) q[e]+=p[e]; else for(int e=lo[3];e<hi[3];e++) q[e]-=p[e]; } };
  for(auto&f:fac){
    vector<pair<int,int>> keys; 
    if(f.type==0){ // ascending G
      for(int g=0;g+f.dG<=Gmax;g++){ keys.clear(); for(auto it=T.lower_bound({g,-100000});it!=T.end()&&it->first.first==g;++it) keys.push_back(it->first);
        for(auto&key:keys){ if(key.second+f.dv>vcap) continue; for(int p=0;p<2;p++) if(!T[key].a[p].empty()){Cell&c=T[{g+f.dG,key.second+f.dv}]; int np=p^(abs(f.w[0])&1); alloc(c,np); addshift(c.a[np],T[key].a[p],f,p);} } }
    } else {
      for(int g=Gmax-f.dG;g>=0;g--){ keys.clear(); for(auto it=T.lower_bound({g,-100000});it!=T.end()&&it->first.first==g;++it) keys.push_back(it->first);
        if(f.dv>0) reverse(keys.begin(),keys.end());
        for(auto&key:keys){ if(key.second+f.dv>vcap) continue; for(int p=0;p<2;p++) if(!T[key].a[p].empty()){ int np=p^(abs(f.w[0])&1); if(f.dG==0&&f.dv==0) {cerr<<"bad";return 1;} Cell&c=T[{g+f.dG,key.second+f.dv}]; alloc(c,np); addshift(c.a[np],T[key].a[p],f,p);} } }
    }
  }
  // Weyl numerator: mult(l)=sum_w sgn F[l+rho-w rho]
  vector<pair<array<int,4>,int>> R; {int r[4]={6,4,2,0}; int pm[4]={0,1,2,3}; do{int inv=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)inv+=pm[i]>pm[j];
     for(int m=0;m<16;m++) if(__builtin_popcount(m)%2==0){array<int,4>w;for(int i=0;i<4;i++) w[i]=r[i]-((m>>i&1)?-1:1)*r[pm[i]]; R.push_back({w,inv%2?-1:1});}}while(next_permutation(pm,pm+4));}
  printf("# mode %s k %d offG %d offv %d sign %d W %d factors %zu\n",mode.c_str(),k,offG,offv,sg,W,fac.size());
  for(auto&kv:T) for(int p=0;p<2;p++) if(!kv.second.a[p].empty()){ auto&F=kv.second.a[p];
    for(int a=p;a<=W;a+=2)for(int b=p;b<=a;b+=2)for(int c=p;c<=b;c+=2)for(int d=-c;d<=c;d+=2){ u32 m=0; for(auto&r:R){array<int,4>x{a+r.first[0],b+r.first[1],c+r.first[2],d+r.first[3]}; int i=idx(x,p); if(i>=0) m+=r.second*F[i];}
      if(m) printf("%d %d %d %d %d %d %d\n",kv.first.first+offG,kv.first.second+offv,a,b,c,d,sg*(int)m);} }
}

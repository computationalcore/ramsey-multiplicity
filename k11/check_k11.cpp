// The value of a pattern for T points, exact up to rounding in decimals, or exact modulo a prime.
// MIT License, Copyright (c) 2026 Vin Busquet, see LICENSE in the main folder
// check_k11 PATTERN 16 T THREADS 0                in decimals, with the parts by rank (the number of dimensions of z that the points span)
// check_k11 PATTERN 16 T THREADS PRIME [a/b ...]  modulo a prime under 2^62, compared with the fractions a/b
// 16 is the bit of z on which the chances may depend. The program refuses a pattern that needs more.
// Settings in the environment: RLO and RHI count only ranks RLO to RHI, DONE=file keeps finished parts, so that a stopped count can go on.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <array>
#include <algorithm>
#include <functional>
#include <fstream>
#include <sstream>
#include <iostream>
#include <thread>
#include <mutex>
#include <atomic>
#include <chrono>
#include <unistd.h>
using namespace std; typedef unsigned u32; typedef uint64_t u64; typedef __int128 i128; typedef unsigned __int128 u128;
#define die(...) do{ fprintf(stderr,__VA_ARGS__); fprintf(stderr,"\n"); exit(2);}while(0)
static auto T0=chrono::steady_clock::now(); static double el(){ return chrono::duration<double>(chrono::steady_clock::now()-T0).count(); }
static inline int par(u64 x){ return __builtin_parityll(x); }
// ---- numbers
struct Fp{ u64 v; static u64 P,ni,R2; static u64 red(u128 x){ u64 m=(u64)x*ni; u64 r=(x+(u128)m*P)>>64; return r>=P?r-P:r; }
  static void init(u64 p){ P=p; u64 i=1; for(int k=0;k<6;k++) i*=2-p*i; ni=-i; u128 r=((u128)1<<64)%p; R2=(u64)(r*r%p); }
  Fp():v(0){} Fp(i128 x){ i128 y=x%(i128)P; if(y<0) y+=P; v=red((u128)(u64)y*R2); } u64 get()const{ return red(v); }
  Fp operator*(Fp o)const{ Fp r; r.v=red((u128)v*o.v); return r; } Fp operator+(Fp o)const{ Fp r; r.v=v+o.v; if(r.v>=P) r.v-=P; return r; } Fp operator-(Fp o)const{ Fp r; r.v=v>=o.v?v-o.v:v+P-o.v; return r; }
  string str()const{ return to_string(v); } void rd(const string&t){ v=strtoull(t.c_str(),0,10); } bool zero()const{ return v==0; } Fp inv()const{ Fp b=*this,r((i128)1); for(u64 e=P-2;e;e>>=1){ if(e&1) r=r*b; b=b*b; } return r; } };
u64 Fp::P,Fp::ni,Fp::R2;
struct Db{ double v; Db():v(0){} Db(i128 x):v((double)x){} Db operator*(Db o)const{ Db r; r.v=v*o.v; return r; } Db operator+(Db o)const{ Db r; r.v=v+o.v; return r; } Db operator-(Db o)const{ Db r; r.v=v-o.v; return r; } string str()const{ char b[64]; snprintf(b,64,"%a",v); return b; } void rd(const string&t){ v=strtod(t.c_str(),0); } bool zero()const{ return v==0; } Db inv()const{ Db r; r.v=1/v; return r; } };
template<class N> N pw(N a,long e){ N r((i128)1); for(;e;e>>=1){ if(e&1) r=r*a; a=a*a; } return r; }
template<class N> N dec(const string&s){ N r((i128)0),t((i128)10); for(char c:s){ if(c<'0'||c>'9') die("bad number"); r=r*t+N((i128)(c-'0')); } return r; }
template<class N> N frac(const string&c){ size_t q=c.find('/'); return dec<N>(c.substr(0,q))*dec<N>(c.substr(q+1)).inv(); }
// ---- table
struct Ru{int b;string z,u,t,a,c;}; static string H; static int L=1,MASK,T; static vector<Ru> RU;
static bool inset(const string&s,int v){ if(s=="*") return true; stringstream f(s); string t;
  while(getline(f,t,'&')){ if(t=="!0"){ if(!v) return false; continue; }
    if(t[0]=='p'){ size_t e=t.find('='); int m=stoi(t.substr(1,e-1)),b=stoi(t.substr(e+1)); if(par(v&m)!=b) return false; continue; }
    bool neg=t[0]=='!'; if(neg) t=t.substr(1); if(t[0]!='=') die("bad set"); stringstream g(t.substr(1)); string x; bool hit=false; while(getline(g,x,',')) hit|=stoi(x)==v; if(hit==neg) return false; } return true; }
static void load(const char*fn){ ifstream in(fn); if(!in) die("no table"); string line; while(getline(in,line)){ line=line.substr(0,line.find('#')); stringstream s(line); string k; if(!(s>>k)) continue;
    if(k=="h") s>>H; else if(k=="labels") s>>L; else if(k=="rule"){ Ru r; string b; s>>b>>r.z>>r.u>>r.t>>r.a>>r.c; r.b=b=="blue"; for(string*p:{&r.z,&r.u,&r.t,&r.a}) *p=p->substr(3); RU.push_back(r);} else die("bad line"); } if(H.size()!=128||H[0]!='0') die("bad h"); }
static int cls(int u,int z,int t,int a){ int f=(par(u&z)+(t!=0)+(H[z]-'0'))&1,k=-1; for(size_t i=0;i<RU.size();i++) if(RU[i].b==f&&inset(RU[i].z,z)&&inset(RU[i].u,u)&&inset(RU[i].t,t)&&inset(RU[i].a,a)){ if(k>=0) die("two rules touch one difference"); k=i; } return k; }
// chances: far[f][cut] for dz not 0, [2] = dz 0 and dt not 0 (f=1), in0[a], in1[a] for dz=dt=0 with du 0 / not 0. As rule numbers, -1 = none
static int far[2][2],nearT,in0[16],in1[16];
static void shape(){ for(auto&x:far) for(int&y:x) y=-2; auto put=[](int&x,int k,const char*w){ if(x==-2) x=k; else if(x!=k&&!(x>=0&&k>=0&&RU[x].c==RU[k].c)) die("this table needs more than this program knows: %s",w); };
  nearT=-2; for(int a=0;a<16;a++) in0[a]=in1[a]=-2;
  for(int a=0;a<L;a++) for(int z=0;z<128;z++) for(int t=0;t<4;t++) for(int u=0;u<128;u++){ int k=cls(u,z,t,a); if(z) put(far[(par(u&z)+(t!=0)+(H[z]-'0'))&1][par(z&MASK)],k,"dz not 0"); else if(t) put(nearT,k,"dz 0, dt not 0"); else put(u?in1[a]:in0[a],k,"dz = dt = 0"); }
  printf("rules: far red %d/%d far blue %d/%d (cut 0/1), near %d, inner da0 %d da1 %d, same u %d\n",far[0][0],far[0][1],far[1][0],far[1][1],nearT,in1[0],L>1?in1[1]:-9,in0[0]); }
// ---- configurations of T points in z, by growth
struct Cl{ int r; vector<int> z; i128 w; };
static vector<Cl> classes(){ map<vector<u64>,Cl> cur; Cl a{0,{0},1}; cur[{0}]=a;
  auto key=[](const vector<int>&z,int r){ int k=z.size(); vector<array<array<int,13>,12>> c(k); for(auto&x:c) for(auto&y:x) y.fill(0); vector<int> we(13,0);
    for(int s=0;s<(1<<k);s++){ int p=__builtin_popcount(s); if(p&1) continue; int x=0; for(int i=0;i<k;i++) if(s>>i&1) x^=z[i]; if(x) continue; we[p]++; for(int i=0;i<k;i++) if(s>>i&1) for(int j=0;j<k;j++) if(s>>j&1) c[i][j][p]++; }
    auto mix=[](u64 h,u64 x){ h^=x+0x9e3779b97f4a7c15ull+(h<<6)+(h>>2); h*=0xbf58476d1ce4e5b9ull; return h^(h>>29); }; vector<u64> K{(u64)k,(u64)r}; for(int x:we) K.push_back(x);
    vector<u64> pt; for(int i=0;i<k;i++){ vector<u64> q; for(int j=0;j<k;j++) if(j!=i){ u64 h=7; for(int x:c[i][j]) h=mix(h,x); for(int x:c[j][j]) h=mix(h,x); q.push_back(h);} sort(q.begin(),q.end()); u64 h=11; for(int x:c[i][i]) h=mix(h,x); for(u64 x:q) h=mix(h,x); pt.push_back(h);} sort(pt.begin(),pt.end()); K.insert(K.end(),pt.begin(),pt.end()); return K; };
  for(int k=2;k<=T;k++){ map<vector<u64>,Cl> nx; for(auto&kv:cur){ Cl&c=kv.second; for(int x=0;x<=(1<<c.r);x++){ i128 m=1; int r=c.r; if(x==(1<<c.r)){ if(c.r==7) break; m=128-(1<<c.r); r++; } Cl d{r,c.z,c.w*m}; d.z.push_back(x); auto K=key(d.z,r); auto it=nx.find(K); if(it==nx.end()) nx[K]=d; else it->second.w+=d.w; } } cur.swap(nx); }
  vector<Cl> o; i128 tot=0; int n[8]={0}; for(auto&kv:cur){ o.push_back(kv.second); tot+=kv.second.w; n[kv.second.r]++; } if(tot!=(i128)1<<(7*(T-1))) die("weights wrong"); printf("classes by rank:"); for(int x:n) printf(" %d",x); printf("  total %zu, weights add up\n",o.size()); return o; }
// ---- mean sign of the quartic part, by listing its whole orbit under the maps that keep the form MASK
static vector<int> SUB; static int SID[128]; static vector<int32_t> TH[8]; static vector<int> REP; static vector<int> PGEN; static long ORB; static int GI[42],GJ[42],NG=0;
static u64 pull(u64 f,int i,int j){ u64 o=f; for(u64 g=f;g;g&=g-1){ int U=SUB[__builtin_ctzll(g)]; if((U>>i&1)&&!(U>>j&1)) o^=1ull<<SID[U^(1<<i)^(1<<j)]; } return o; }
static u64 pullT(u64 c,int i,int j){ u64 o=c; for(int k=0;k<35;k++){ int U=SUB[k]; if((U>>i&1)&&!(U>>j&1)&&(c>>SID[U^(1<<i)^(1<<j)]&1)) o^=1ull<<k; } return o; }
static void orbit(){ bool cached=false; memset(SID,-1,sizeof SID); for(int pass=0;pass<2;pass++) for(int U=0;U<128;U++) if(__builtin_popcount(U)==4&&((U&1)==(pass==0))){ SID[U]=SUB.size(); SUB.push_back(U); }
  int p=__builtin_ctz(MASK),col[7],k=1; col[0]=1<<p; for(int b=0;b<7;b++) if(b!=p) col[k++]=(1<<b)|((MASK>>b&1)?1<<p:0); int an[128]; for(int x=0;x<128;x++){ int z=0; for(int b=0;b<7;b++) if(x>>b&1) z^=col[b]; if(par(z&MASK)!=(x&1)) die("basis"); an[x]=H[z]-'0'; }
  for(int b=0;b<7;b++) for(int x=0;x<128;x++) if(x>>b&1) an[x]^=an[x^(1<<b)]; u64 g0=0; for(int x=0;x<128;x++){ if(__builtin_popcount(x)>4&&an[x]) die("h has degree over 4"); if(__builtin_popcount(x)==4&&an[x]) g0|=1ull<<SID[x]; }
  char fn[64]; snprintf(fn,64,"orbit-%09llx.bin",(unsigned long long)g0); if(FILE*f=fopen(fn,"rb")){ int nr=0; bool ok=fread(&ORB,8,1,f)==1&&fread(&nr,4,1,f)==1; for(int r=0;r<nr&&ok;r++){ TH[r].resize(1<<20); ok=fread(TH[r].data(),4,1<<20,f)==(1u<<20); } fclose(f); if(ok) cached=true; }
  int gi[7],gj[7]; for(int q=0;q<6;q++){ gi[q]=1+q; gj[q]=1+(q+1)%6; } gi[6]=1; gj[6]=0; static u64 tab[7][4][512]; for(int q=0;q<7;q++) for(int c=0;c<4;c++) for(u64 x=0;x<512;x++) tab[q][c][x]= (x<<(9*c))>>35 ? 0 : pull(x<<(9*c),gi[q],gj[q]);
  // orbits of the 15 upper bits of a character
  PGEN.assign(1<<15,-2); vector<int> who(1<<15,-1); for(int i=1;i<7;i++) for(int j=1;j<7;j++) if(i!=j){ GI[NG]=i; GJ[NG++]=j; }
  for(int s=0;s<(1<<15);s++) if(PGEN[s]==-2){ PGEN[s]=-1; REP.push_back(s); vector<int> q{s}; for(size_t a=0;a<q.size();a++) for(int g=0;g<NG;g++){ int y=pullT((u64)q[a]<<20,GI[g],GJ[g])>>20; if(PGEN[y]==-2){ PGEN[y]=g; q.push_back(y);} } } if(REP.size()>8) die("reps");
  if(cached){ printf("orbit read from file: %ld forms\n",ORB); return; }
  for(size_t r=0;r<REP.size();r++) TH[r].assign(1<<20,0); vector<u64> seen((size_t)1<<29,0),a{g0},b; seen[g0>>6]|=1ull<<(g0&63); ORB=0;
  while(a.size()){ b.clear(); for(size_t n=0;n<a.size();n++){ u64 f=a[n]; ORB++; for(size_t r=0;r<REP.size();r++) TH[r][f&0xFFFFF]+=par(REP[r]&(f>>20))?-1:1;
      for(int q=0;q<7;q++){ u64 y=tab[q][0][f&511]^tab[q][1][f>>9&511]^tab[q][2][f>>18&511]^tab[q][3][f>>27]; u64&s=seen[y>>6]; u64 bt=1ull<<(y&63); if(!(s&bt)){ s|=bt; b.push_back(y);} } } a.swap(b); }
  for(auto&t:TH) if(t.size()) for(size_t n=1;n<t.size();n*=2) for(size_t i=0;i<t.size();i+=2*n) for(size_t j=i;j<i+n;j++){ int32_t x=t[j],y=t[j+n]; t[j]=x+y; t[j+n]=x-y; }
  { char tn[80]; snprintf(tn,80,"%s.part%d",fn,(int)getpid()); FILE*f=fopen(tn,"wb"); int nr=REP.size(); fwrite(&ORB,8,1,f); fwrite(&nr,4,1,f); for(int r=0;r<nr;r++) fwrite(TH[r].data(),4,1<<20,f); fclose(f); rename(tn,fn); }
  printf("orbit of the quartic part: %ld forms, %zu kinds of upper characters, %.0f s\n",ORB,REP.size(),el()); fflush(stdout); }
static long chr(u64 c){ int guard=0; while(PGEN[c>>20]>=0){ int g=PGEN[c>>20]; c=pullT(c,GI[g],GJ[g]); if(++guard>1000) die("walk"); } for(size_t r=0;r<REP.size();r++) if(REP[r]==(int)(c>>20)) return TH[r][c&0xFFFFF]; die("rep"); }
// ---- helpers on set partitions
typedef vector<int> VI; struct Pt{ VI s; long cnt; int sg; };
static vector<Pt> types(int n){ vector<Pt> o; VI c; function<void(int,int)> go=[&](int l,int m){ if(!l){ long f=1; for(int i=2;i<=n;i++) f*=i; map<int,int> mu; for(int x:c){ for(int i=2;i<=x;i++) f/=i; mu[x]++; } for(auto&k:mu) for(int i=2;i<=k.second;i++) f/=i; o.push_back({c,f,0}); return; } for(int x=min(l,m);x>=1;x--){ c.push_back(x); go(l-x,x); c.pop_back(); } }; go(n,n); return o; }
static vector<Pt> TY[12];
static vector<unsigned char> RK[8]; // rank of symmetric matrices, entries of row j after those of rows < j: M[0][j]..M[j-1][j],M[j][j]
static int rankOf(int m,u32 idx){ int M[8]={0},k=0; for(int j=0;j<m;j++) for(int i=0;i<=j;i++,k++) if(idx>>k&1){ M[i]|=1<<j; M[j]|=1<<i; } int r=0; for(int c=0;c<m;c++){ int p=-1; for(int i=r;i<m;i++) if(M[i]>>c&1){ p=i; break; } if(p<0) continue; swap(M[p],M[r]); for(int i=0;i<m;i++) if(i!=r&&(M[i]>>c&1)) M[i]^=M[r]; r++; } return r; }
template<class N> struct Eng{
  N one,half,gp[2][2],gm[2][2],cdt[2],i0[2][16],i1[2][16],rw[9],io; mutex mu; map<pair<int,VI>,N> WM,KM; map<pair<int,VI>,vector<N>> WH,WT;
  void init(){ one=N((i128)1); half=N((i128)2).inv(); N z; auto ch=[&](int k){ return k<0?z:frac<N>(RU[k].c); };
    for(int e=0;e<2;e++){ N pr=ch(far[0][e]),pb=ch(far[1][e]); gp[0][e]=one-pr; gm[0][e]=pb; gp[1][e]=pr; gm[1][e]=one-pb; } N pn=ch(nearT); cdt[0]=pn; cdt[1]=one-pn; for(int a=0;a<L;a++){ N x=ch(in0[a]),y=ch(in1[a]); i0[0][a]=one-x; i0[1][a]=x; i1[0][a]=one-y; i1[1][a]=y; }
    N q=z-half; rw[0]=one; for(int i=1;i<9;i++) rw[i]=rw[i-1]*q; io=N((i128)ORB).inv(); }
  // points of one (z,t): their u fall into parts of the given sizes. Mean over the extra labels
  N W(int c,VI s){ sort(s.begin(),s.end()); auto k=make_pair(c,s); auto it=WM.find(k); if(it!=WM.end()) return it->second; VI pt; for(size_t i=0;i<s.size();i++) for(int j=0;j<s[i];j++) pt.push_back(i); int n=pt.size(); VI a(n,0); N tot;
    function<void(int,N)> go=[&](int i,N w){ if(w.zero()) return; if(i==n){ tot=tot+w; return; } for(a[i]=0;a[i]<L;a[i]++){ N v=w; for(int j=0;j<i;j++){ int d=(a[i]-a[j]+L)%L; v=v*(pt[i]==pt[j]?i0[c][d]:i1[c][d]); } go(i+1,v); } }; go(0,one); tot=tot*pw(N((i128)L).inv(),n); WM[k]=tot; return tot; }
  // coefficient of "u equal inside these blocks, otherwise free"
  N K(int c,VI s){ sort(s.begin(),s.end()); auto k=make_pair(c,s); auto it=KM.find(k); if(it!=KM.end()) return it->second; N tot; VI r;
    function<void(size_t,N)> go=[&](size_t i,N w){ if(i==s.size()){ tot=tot+w*W(c,r); return; } for(auto&p:TY[s[i]]){ size_t j=p.s.size(); i128 f=p.cnt; for(size_t x=2;x<j;x++) f*=x; if(!(j&1)) f=-f; size_t o=r.size(); r.insert(r.end(),p.s.begin(),p.s.end()); go(i+1,w*N(f)); r.resize(o); } }; go(0,one); KM[k]=tot; return tot; }
  N inner(int c,const VI&s,const VI&cl){ N w=one; int m=0; for(int x:cl) m=max(m,x+1); for(int v=0;v<m;v++){ VI q; for(size_t i=0;i<s.size();i++) if(cl[i]==v) q.push_back(s[i]); if(q.size()) w=w*K(c,q); } for(size_t i=0;i<s.size();i++) for(size_t j=0;j<i;j++) if(cl[i]!=cl[j]) w=w*pw(cdt[c],s[i]*s[j]); return w; }
  const vector<N>& hat(int c,const VI&s){ // signed coefficients over sets of block pairs, pair (i<j) at j(j-1)/2+i
    auto k=make_pair(c,s); auto it=WH.find(k); if(it!=WH.end()) return it->second; int n=s.size(),E=n*(n-1)/2; vector<N> f((size_t)1<<E); VI cl(n,0);
    function<void(int,int)> go=[&](int i,int m){ if(i==n){ u32 X=0; for(int j=0;j<n;j++) for(int a=0;a<j;a++) if(cl[a]==cl[j]) X|=1u<<(j*(j-1)/2+a); f[X]=inner(c,s,cl); return; } for(cl[i]=0;cl[i]<=m;cl[i]++) go(i+1,max(m,cl[i]+1)); }; go(0,0);
    for(size_t b=1;b<f.size();b*=2) for(size_t i=0;i<f.size();i+=2*b) for(size_t j=i;j<i+b;j++){ N x=f[j],y=f[j+b]; f[j]=(x+y)*half; f[j+b]=(y-x)*half; } return WH[k]=f; }
  const vector<N>& tt(int c,const VI&s){ auto k=make_pair(c,s); auto it=WT.find(k); if(it!=WT.end()) return it->second; int n=s.size(); vector<N> f((size_t)1<<(2*n)); for(size_t x=0;x<f.size();x++){ VI cl(n); for(int i=0;i<n;i++) cl[i]=x>>(2*i)&3; f[x]=inner(c,s,cl); } return WT[k]=f; }
  void prep(){ for(int c=0;c<2;c++) for(int n=1;n<=min(T,11);n++) for(auto&p:TY[n]){ K(c,p.s); if(n<=7) hat(c,p.s); if(n<=5) tt(c,p.s); } }
  // ---- road S: sum over symmetric matrices
  N roadS(const Cl&C,const VI&zs,const VI&ns,int l,int c){ N tot; int S=zs.size(),r=C.r; vector<size_t> ch(S,0);
    for(;;){ N co=one; VI bz,bs; vector<const vector<N>*> hs; bool ok=true; int used=0; for(int i=0;i<S;i++){ auto&p=TY[ns[i]][ch[i]]; co=co*N((i128)p.cnt)*pw(half,9*(ns[i]-(int)p.s.size())); auto&h=WH.at({c,p.s}); bool nz=false; for(auto&x:h) if(!x.zero()){ nz=true; break; } if(!nz) ok=false; hs.push_back(&h); for(int x:p.s){ bz.push_back(zs[i]); bs.push_back(x); } used+=p.s.size(); }
      if(ok) tot=tot+co*one_(bz,bs,hs,zs,ns,ch,r,l,c); int i=0; while(i<S&&++ch[i]==TY[ns[i]].size()) ch[i++]=0; if(i==S) break; } return tot; }
  N one_(const VI&bz,const VI&bs,const vector<const vector<N>*>&hs,const VI&zs,const VI&ns,const vector<size_t>&ch,int r,int l,int c){
    int n=bz.size(),m=n-1-r; vector<VI> id(n,VI(n,-1)); int ne=0; vector<vector<N>> tb; vector<pair<int,int>> pos; // chunk tables
    int b0=0; vector<const N*> tp; for(size_t i=0;i<zs.size();i++){ int k=TY[ns[i]][ch[i]].s.size(); int E=k*(k-1)/2; for(int j=0;j<k;j++) for(int a=0;a<j;a++) id[b0+a][b0+j]=ne+j*(j-1)/2+a; if(E){ pos.push_back({ne,E}); tp.push_back(hs[i]->data()); } b0+=k; ne+=E; }
    N pre=one; for(size_t i=0;i<zs.size();i++) if(TY[ns[i]][ch[i]].s.size()==1) pre=pre*(*hs[i])[0];
    vector<N> A,B; int x0=ne; vector<int> x7(n); for(int i=0;i<n;i++){ int z=bz[i],y=0; if(!l) y=z<<1; else { int p=__builtin_ctz(l); y=par(z&l); int q=1; for(int b=0;b<r;b++) if(b!=p) y|=(z>>b&1)<<q++; } if(y>127) die("coordinates"); x7[i]=y; }
    vector<u64> chi(60,0); vector<int> dze(60,0); for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ int d=x7[i]^x7[j]; if(id[i][j]<0){ id[i][j]=ne++; int e=d&1; N p=pw(gp[c][e],bs[i]*bs[j]),q=pw(gm[c][e],bs[i]*bs[j]); A.push_back((p+q)*half); B.push_back((p-q)*half); } int e=id[i][j]; dze[e]=d; for(int k=0;k<35;k++) if((d&SUB[k])==SUB[k]) chi[e]|=1ull<<k; }
    for(int q=x0;q<ne;q+=10){ int w=min(10,ne-q); vector<N> t((size_t)1<<w); for(u32 x=0;x<t.size();x++){ N v=one; for(int b=0;b<w;b++) v=v*((x>>b&1)?B[q-x0+b]:A[q-x0+b]); t[x]=v; } tb.push_back(move(t)); pos.push_back({q,w}); } { size_t g=tp.size(); (void)g; for(auto&t:tb) tp.push_back(t.data()); }
    vector<vector<N>> mg; { vector<const N*> q; vector<pair<int,int>> p2; mg.reserve(60); for(size_t i=0;i<tp.size();i++){ if(q.size()&&p2.back().second+pos[i].second<=11&&p2.back().first+p2.back().second==pos[i].first){ int w=p2.back().second,v=pos[i].second; vector<N> t((size_t)1<<(w+v)); for(size_t y=0;y<t.size();y++) t[y]=q.back()[y&((1u<<w)-1)]*tp[i][y>>w]; mg.push_back(move(t)); q.back()=mg.back().data(); p2.back().second=w+v; } else { q.push_back(tp[i]); p2.push_back(pos[i]); } } tp=q; pos=p2; }
    // dependencies
    vector<u32> la; { VI base{0}; for(int i=1;i<n;i++){ int nb=base.size()-1,hit=-1; for(int s=0;s<(1<<nb);s++){ int x=bz[i]^bz[0]; for(int b=0;b<nb;b++) if(s>>b&1) x^=bz[base[b+1]]^bz[0]; if(!x){ hit=s; break; } } if(hit<0){ base.push_back(i); continue; } u32 v=1u<<i; for(int b=0;b<nb;b++) if(hit>>b&1) v^=1u<<base[b+1]; if(__builtin_popcount(v)&1) v^=1; la.push_back(v); } } if((int)la.size()!=m) die("dimension");
    vector<u64> ms; vector<u64> mc; for(int j=0;j<m;j++) for(int i=0;i<=j;i++){ u64 s=0,q=0; for(int a=0;a<n;a++) for(int b=a+1;b<n;b++){ int v= i==j ? (la[i]>>a&1)&(la[i]>>b&1) : ((la[i]>>a&1)&(la[j]>>b&1))^((la[i]>>b&1)&(la[j]>>a&1)); if(v){ s|=1ull<<id[a][b]; q^=chi[id[a][b]]; } } for(int U=1;U<128;U++) if(__builtin_popcount(U)<4){ int o=0; for(u64 g=s;g;g&=g-1) o^=(dze[__builtin_ctzll(g)]&U)==U; if(o) die("low degree terms do not cancel"); } ms.push_back(s); mc.push_back(q); }
    int s=ms.size(),K=tp.size(); vector<u64> cb; vector<u32> ci(s,0); if(r>=4){ vector<pair<u64,u32>> ech; for(int i=0;i<s;i++){ u64 x=mc[i]; u32 e=0; for(auto&p:ech) if((x^p.first)<x){ x^=p.first; e^=p.second; } if(x){ u32 nb=1u<<cb.size(); cb.push_back(mc[i]); ech.push_back({x,e^nb}); ci[i]=nb; } else ci[i]=e; } }
    vector<N> ct((size_t)1<<cb.size()); for(u32 x=0;x<ct.size();x++){ u64 q=0; for(size_t b=0;b<cb.size();b++) if(x>>b&1) q^=cb[b]; ct[x]=q?N((i128)chr(q))*io:one; }
    auto prod=[&](u64 S){ N v=tp.empty()?one:tp[0][S>>pos[0].first&((1ull<<pos[0].second)-1)]; for(int k=1;k<K;k++) v=v*tp[k][S>>pos[k].first&((1ull<<pos[k].second)-1)]; return v; };
    auto span=[&](int lo,int hi,vector<u64>&X,vector<u32>&Y){ X.assign((size_t)1<<(hi-lo),0); Y.assign(X.size(),0); for(size_t x=1;x<X.size();x++){ int b=__builtin_ctzll(x); X[x]=X[x&(x-1)]^ms[lo+b]; Y[x]=Y[x&(x-1)]^ci[lo+b]; } };
    int mm=min(m,6),s6=mm*(mm+1)/2,h=min(s6,11); vector<u64> X1,X2,X3; vector<u32> Y1,Y2,Y3; span(0,h,X1,Y1); span(h,s6,X2,Y2); N acc[9]; const unsigned char*rk=RK[mm].data();
    if(m<=6){ for(size_t i=0;i<X2.size();i++) for(size_t j=0;j<X1.size();j++){ int q=rk[i<<h|j]; acc[q]=acc[q]+prod(X2[i]^X1[j])*ct[Y2[i]^Y1[j]]; } }
    else if(m==7){ if(cb.size()) die("m 7 with a quartic"); span(21,28,X3,Y3); for(size_t i=0;i<X2.size();i++) for(size_t j=0;j<X1.size();j++){ u32 ix=i<<h|j; int q=rk[ix],M[6]={0},k=0; for(int a=0;a<6;a++) for(int b=0;b<=a;b++,k++) if(ix>>k&1){ M[b]|=1<<a; M[a]|=1<<b; } signed char v[64]; memset(v,-1,64); int y=0,x=0; v[0]=0; for(int g=1;g<64;g++){ int b=__builtin_ctz(g); x^=1<<b; y^=M[b]; v[y]=par(x&y); }
        u64 S=X2[i]^X1[j]; for(int b=0;b<128;b++){ int w=v[b&63]; int rr=w<0?q+2:q+((b>>6)^w); acc[rr]=acc[rr]+prod(S^X3[b]); } } }
    else die("m too large"); N o; for(int i=0;i<9;i++) o=o+acc[i]*rw[i]; return o*pre; }
  // ---- road D: all groups but the largest listed, the largest summed point by point
  N roadD(const Cl&C,const VI&zs,const VI&ns,int l,int c){ int S=zs.size(),big=0,r=C.r; for(int i=1;i<S;i++) if(ns[i]>ns[big]) big=i; int nb=ns[big],Q=1<<r; VI oz,on; for(int i=0;i<S;i++) if(i!=big){ oz.push_back(zs[i]); on.push_back(ns[i]); } N tot; vector<size_t> ch(oz.size(),0);
    vector<vector<N>> g[2]; for(int e=0;e<2;e++){ g[e].assign(2,vector<N>(130)); for(int f=0;f<2;f++) for(int k=0;k<130;k++) g[e][f][k]=pw(f?gm[c][e]:gp[c][e],k); } vector<N> fi(12); { i128 f=1; for(int i=0;i<12;i++){ if(i) f*=i; fi[i]=N(f).inv(); } } i128 nf=1; for(int i=2;i<=nb;i++) nf*=i;
    N iq=pw(half,r),i4=pw(half,2*nb)*N(nf); vector<vector<pair<N,VI>>> KT(nb+1); for(int n=1;n<=nb;n++) for(auto&p:TY[n]){ N k=KM.at({c,[&]{ VI s=p.s; sort(s.begin(),s.end()); return s; }()}); if(!k.zero()) KT[n].push_back({k*N((i128)p.cnt)*pw(half,7*(n-(int)p.s.size()))*fi[n],p.s}); }
    vector<N> cp(130); for(int k=0;k<130;k++) cp[k]=pw(cdt[c],k); vector<array<int,4>> bl; // z,u,t,size of listed blocks
    auto leaf=[&]()->N{ vector<vector<N>> kt(4,vector<N>(nb+1)); for(int t=0;t<4;t++){ vector<N> X(nb+1); for(int u=0;u<Q;u++){ N q=one; for(auto&b:bl){ int d=b[0]^zs[big]; q=q*g[par(d&l)][par((b[1]^u)&d)^(b[2]!=t)][b[3]]; if(q.zero()) break; } if(q.zero()) continue; N y=q; for(int j=1;j<=nb;j++){ X[j]=X[j]+y; y=y*q; } } for(int j=1;j<=nb;j++) X[j]=X[j]*iq; kt[t][0]=one; for(int n=1;n<=nb;n++){ N v; for(auto&p:KT[n]){ N w=p.first; for(int x:p.second) w=w*X[x]; v=v+w; } kt[t][n]=v; } }
      vector<N> a=kt[0]; for(int t=1;t<4;t++){ vector<N> b(nb+1); for(int i=0;i<=nb;i++) if(!a[i].zero()) for(int j=0;i+j<=nb;j++) if(!kt[t][j].zero()) b[i+j]=b[i+j]+a[i]*kt[t][j]*cp[i*j]; a.swap(b); } return a[nb]*i4; };
    if(oz.empty()) return leaf();
    for(;;){ N co=one; int nbk=0; for(size_t i=0;i<oz.size();i++){ auto&p=TY[on[i]][ch[i]]; co=co*N((i128)p.cnt)*pw(half,9*(on[i]-(int)p.s.size())); nbk+=p.s.size(); } co=co*pw(half,(r+2)*(nbk-1)); N sum;
      function<void(size_t,N)> grp=[&](size_t i,N w){ if(i==oz.size()){ sum=sum+w*leaf(); return; } auto&p=TY[on[i]][ch[i]]; auto&tw=WT.at({c,p.s}); int k=p.s.size(); size_t st=bl.size();
        for(u32 x=0;x<tw.size();x++){ if(i==0&&(x&3)) continue; if(tw[x].zero()) continue; function<void(int,N)> us=[&](int j,N v){ if(j==k){ grp(i+1,v); return; } int t=x>>(2*j)&3; for(int u=0;u<Q;u++){ if(i==0&&j==0&&u) break; N y=v; for(size_t b=0;b<st;b++){ int d=bl[b][0]^oz[i]; y=y*g[par(d&l)][par((bl[b][1]^u)&d)^(bl[b][2]!=t)][bl[b][3]*p.s[j]]; if(y.zero()) break; } if(y.zero()) continue; bl.push_back({oz[i],u,t,p.s[j]}); us(j+1,y); bl.pop_back(); } }; us(0,w*tw[x]); } };
      grp(0,one); tot=tot+co*sum; size_t i=0; while(i<oz.size()&&++ch[i]==TY[on[i]].size()) ch[i++]=0; if(i==oz.size()) break; } return tot; }
};
static string DONE; // file with one line for each finished task, read again after a stop
static int D3=0,RLO=0,RHI=7; // settings from the environment: list road for all of rank 3, only ranks RLO to RHI
struct Task{ int ci,l,c,n; double cost; };
template<class N> void run(const vector<Cl>&CL,int th,vector<N>&out){ static Eng<N> E; E.init(); E.prep(); vector<Task> tk;
  for(size_t i=0;i<CL.size();i++){ int r=CL[i].r; if(r<RLO||r>RHI) continue; map<int,int> cnt; int mult[8]={0}; if(r<=3) for(int z:CL[i].z) mult[z]++; for(int l=0;l<(1<<r);l++){ if(r==7&&l==0) continue; int can=l; if(r==3){ for(int g=0;g<512;g++){ int c[3]={g&7,g>>3&7,g>>6}; auto ap=[&](int x){ return (x&1?c[0]:0)^(x&2?c[1]:0)^(x&4?c[2]:0); }; int im=0; for(int x=0;x<8;x++) im|=1<<ap(x); if(im!=255) continue; for(int s=0;s<8;s++){ bool ok=true; for(int x=0;x<8&&ok;x++) ok=mult[x]==mult[ap(x)^s]; if(!ok) continue; int k=0; for(int b=0;b<3;b++) k|=par(ap(1<<b)&l)<<b; can=min(can,k); } } } cnt[can]++; }
    for(auto&k:cnt) for(int c=0;c<2;c++){ int m=T-1-r; tk.push_back({(int)i,k.first,c,k.second,pow(2,m*(m+1)/2.0)}); } }
  stable_sort(tk.begin(),tk.end(),[](const Task&a,const Task&b){ return a.cost>b.cost; }); vector<char> did(tk.size(),0); vector<thread> pool; mutex mu; out.assign(16,N()); if(DONE.size()){ ifstream in(DONE); string line; size_t n=0; while(getline(in,line)){ stringstream g(line); size_t k; int i,l,c; string x,e; if(!(g>>k>>i>>l>>c>>x>>e)||e!="ok") continue; if(k>=tk.size()||tk[k].ci!=i||tk[k].l!=l||tk[k].c!=c) die("the file of finished tasks belongs to another run"); if(did[k]) continue; N y; y.rd(x); did[k]=1; n++; int r=CL[i].r; out[r*2+c]=out[r*2+c]+y; } printf("%zu of %zu tasks read from the file\n",n,tk.size()); } FILE*fd=DONE.size()?fopen(DONE.c_str(),"a"):0; if(DONE.size()&&!fd) die("cannot write the file of finished tasks"); if(fd) fputs("\n",fd); atomic<size_t> nx{0}; double tr[8][2]={{0}};
  for(int t=0;t<th;t++) pool.emplace_back([&]{ for(;;){ size_t k=nx++; if(k>=tk.size()) break; if(did[k]) continue; auto&q=tk[k]; const Cl&C=CL[q.ci]; map<int,int> g; for(int z:C.z) g[z]++; VI zs,ns; int mx=0; for(auto&x:g){ zs.push_back(x.first); ns.push_back(x.second); mx=max(mx,x.second); } double t1=el(); bool d=C.r<=2||(C.r==3&&(mx>=6||D3)); N v=d?E.roadD(C,zs,ns,q.l,q.c):E.roadS(C,zs,ns,q.l,q.c); t1=el()-t1;
      N pl=N((i128)((1<<(7-C.r))-(q.l==0)))*N((i128)127).inv(); int e=T*(T-1)/2-1-7*(T-1); N sc=e>=0?pw(N((i128)2),e):pw(E.half,-e); v=v*pl*N((i128)q.n)*N(C.w)*sc; lock_guard<mutex> lk(mu); out[C.r*2+q.c]=out[C.r*2+q.c]+v; if(fd){ fprintf(fd,"%zu %d %d %d %s ok\n",k,q.ci,q.l,q.c,v.str().c_str()); fflush(fd); } tr[C.r][d]+=t1; if(k%5000==0){ printf("  task %zu of %zu, %.0f s\n",k,tk.size(),el()); fflush(stdout);} } });
  for(auto&t:pool) t.join(); for(int r=0;r<8;r++) printf("rank %d: thread seconds list road %.1f, matrix road %.1f\n",r,tr[r][1],tr[r][0]); }
int main(int n,char**v){ if(n<6) return 2; if(getenv("D3")) D3=1; if(getenv("RLO")) RLO=atoi(getenv("RLO")); if(getenv("RHI")) RHI=atoi(getenv("RHI")); if(RLO>0||RHI<7) printf("ONLY RANKS %d TO %d\n",RLO,RHI); load(v[1]); MASK=atoi(v[2]); T=atoi(v[3]); int th=atoi(v[4]); u64 P=strtoull(v[5],0,10); shape(); for(int i=1;i<=11;i++) TY[i]=types(i); for(int m=0;m<=6;m++){ int s=m*(m+1)/2; RK[m].resize((size_t)1<<s); for(u32 x=0;x<(1u<<s);x++) RK[m][x]=rankOf(m,x); }
  if(getenv("DONE")) { u64 q=1469598103934665603ull; auto ad=[&](const string&t){ for(char c:t+"|"){ q^=(unsigned char)c; q*=1099511628211ull; } }; ad(H); ad(to_string(L)+","+to_string(MASK)+","+to_string(T)+","+to_string(RLO)+","+to_string(RHI)); for(auto&r:RU){ ad(to_string(r.b)); ad(r.z); ad(r.u); ad(r.t); ad(r.a); ad(r.c); } char b[40]; snprintf(b,40,".%016llx.",(unsigned long long)q); DONE=string(getenv("DONE"))+b+to_string(P); } auto CL=classes(); orbit();
  if(!P){ vector<Db> o; run<Db>(CL,th,o); double a=0,b=0; for(int r=0;r<8;r++){ printf("rank %d red %.15f blue %.15f\n",r,o[2*r].v,o[2*r+1].v); a+=o[2*r].v; b+=o[2*r+1].v; } printf("RED %.15f BLUE %.15f\nVALUE %.15f\n",a,b,a+b); }
  else { Fp::init(P); vector<Fp> o; run<Fp>(CL,th,o); Fp t; for(auto&x:o) t=t+x; printf("RESIDUE %llu MOD %llu\n",(unsigned long long)t.get(),(unsigned long long)P); for(int i=6;i<n;i++) printf("fraction %d: %s\n",i-5,frac<Fp>(v[i]).v==t.v?"EQUAL":"different"); }
  printf("%.0f s\n",el()); }

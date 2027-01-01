// A random test from the definition. It grows one-colored groups point by point: each next point is drawn with
// weight = product of the chances of its pairs with the points before it. The product of the mean weights is the value.
// Places with a share of the weight under about 1 in 100,000 are left out, so it is not perfectly unbiased. It is a test and not part of the proof.
// MIT License, Copyright (c) 2026 Vin Busquet, see LICENSE in the main folder
// random_k11 PATTERN T SAMPLES_PER_BATCH SEED THREADS SECONDS [RED_DRAWS_FOR_EACH_BLUE_DRAW]
// It prints value and standard error for red, blue and the sum, times 2^(T(T-1)/2-1)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <thread>
#include <mutex>
#include <map>
#include <chrono>
using namespace std; typedef unsigned u32; typedef uint64_t u64;
static const u32 N=65536; static int L=1; static vector<double> P; // P[da*N+d] chance of red, d=u|z<<7|t<<14
static bool inset(string s,int v){
  if(s=="*") return true; stringstream f(s); string t;
  while(getline(f,t,'&')){
    if(t=="!0"){ if(!v) return false; continue; }
    if(t[0]=='p'){ size_t e=t.find('='); int m=stoi(t.substr(1,e-1)),b=stoi(t.substr(e+1)); if(__builtin_parity(v&m)!=b) return false; continue; }
    bool neg=t[0]=='!'; if(neg) t=t.substr(1); if(t[0]!='='){ fprintf(stderr,"bad set %s\n",s.c_str()); exit(2); }
    stringstream g(t.substr(1)); string x; bool hit=false; while(getline(g,x,',')) hit|=stoi(x)==v; if(hit==neg) return false;
  } return true; }
static void load(const char*fn){
  ifstream in(fn); if(!in){ fprintf(stderr,"no table\n"); exit(2);} string line,h; struct Ru{int b;string z,u,t,a;double c;}; vector<Ru> R;
  while(getline(in,line)){ line=line.substr(0,line.find('#')); stringstream s(line); string k; if(!(s>>k)) continue;
    if(k=="h") s>>h; else if(k=="labels") s>>L; else if(k=="rule"){ Ru r; string b,c; s>>b>>r.z>>r.u>>r.t>>r.a>>c; r.b=b=="blue"; r.z=r.z.substr(3); r.u=r.u.substr(3); r.t=r.t.substr(3); r.a=r.a.substr(3);
      size_t q=c.find('/'); r.c=stod(c.substr(0,q))/stod(c.substr(q+1)); R.push_back(r);} else { fprintf(stderr,"bad line\n"); exit(2);} }
  if(h.size()!=128){ fprintf(stderr,"h needs 128\n"); exit(2);} P.assign((size_t)L*N,0); vector<int> cnt(R.size());
  for(int a=0;a<L;a++) for(u32 d=0;d<N;d++){ int u=d&127,z=d>>7&127,t=d>>14; int f=(__builtin_parity(u&z)+(t!=0)+(h[z]-'0'))&1; double c=0; int n=0;
    for(size_t i=0;i<R.size();i++) if(R[i].b==f&&inset(R[i].z,z)&&inset(R[i].u,u)&&inset(R[i].t,t)&&inset(R[i].a,a)){ c=R[i].c; n++; cnt[i]++; }
    if(n>1){ fprintf(stderr,"two rules touch one difference\n"); exit(2);} P[(size_t)a*N+d]=f?c:1-c; }
  for(size_t i=0;i<R.size();i++) printf("rule %zu: %d differences, chance %.9f\n",i,cnt[i],R[i].c);
  for(int a=0;a<L;a++) for(u32 d=0;d<N;d++) if(P[(size_t)a*N+d]!=P[(size_t)((L-a)%L)*N+d]){ fprintf(stderr,"da set not symmetric\n"); exit(2);} }
struct Rng{ u64 s; u64 next(){ u64 z=(s+=0x9e3779b97f4a7c15ull); z=(z^(z>>30))*0xbf58476d1ce4e5b9ull; z=(z^(z>>27))*0x94d049bb133111ebull; return z^(z>>31);} double u(){ return (next()>>11)*0x1p-53; } };
static vector<float> Q[2]; // Q[c][ (k*L+a)*N + x ] = weight(x ^ k), k<16
// V[c][j][r][q]: guess of the value still to come when j points span r dimensions of z and q of (u,z,t). It only steers the draws, the guess adds no bias.
static double V[2][16][8][17][12];
struct Learn{ double s[2][16][8][17][12]={}, n[2][16][8][17][12]={}; };
static thread_local int ERZ,ERD; static thread_local string HI;
static double grow(int c,int T,Rng&r,vector<float>&w,vector<float>&bs,Learn*le){
  size_t M=(size_t)L*N; u32 xi=0; int ai=0; const int B=128; size_t nb=M/B; bool in[128]={true}; int rk=0; double step[16]; int rz[16],rd[16]; rz[1]=rd[1]=0; vector<u32> sp{0}; int rq=0; vector<u32> pl{0}; int nd=1; int rm[16]; rm[1]=1;
  auto inspan=[&](u32 x){ for(u32 y:sp) if(x==y) return true; return false; };
  for(int j=1;j<T;j++){
    const u32 hi=xi&~15u;
    for(int a=0;a<L;a++){ const float*q=&Q[c][((size_t)(xi&15)*L+(a-ai+L)%L)*N]; float*ww=&w[(size_t)a*N];
      for(u32 b=0;b<N;b+=B){ float acc[16]={0};
        for(u32 y=b;y<b+B;y+=16){ const float*qq=q+(y^hi); float*o=ww+y;
          if(j==1) for(int i=0;i<16;i++){ o[i]=qq[i]; acc[i]+=o[i]; } else for(int i=0;i<16;i++){ o[i]*=qq[i]; acc[i]+=o[i]; } }
        float s=0; for(int i=0;i<16;i++) s+=acc[i]; bs[((size_t)a*N+b)/B]=s; } }
    double Si=0,So=0,Sd=0; for(size_t b=0;b<nb;b++) (in[b&127]?Si:So)+=bs[b];
    if(j==T-1){ step[j]=(Si+So)/M; break; }
    for(int a=0;a<L;a++) for(u32 y:sp) Sd+=w[(size_t)a*N+y]; double Se=0; for(int a=0;a<L;a++) for(u32 y:pl) Se+=w[(size_t)a*N+y]; double Sm=Si-Sd; Sd-=Se; if(Sd<1e-5*Se+1e-12) Sd=0; if(Sm<1e-5*Si+1e-12) Sm=0;
    int n1=min(nd+1,11); double fe=V[c][j+1][rk][rq][nd],fd=V[c][j+1][rk][rq][n1],fi=V[c][j+1][rk][min(rq+1,16)][n1],fo=V[c][j+1][min(rk+1,7)][min(rq+1,16)][n1],W=Se*fe+Sd*fd+Sm*fi+So*fo; if(!(W>0)){ for(int k=j;k<T;k++) step[k]=0, rz[k]=rk, rd[k]=rq, rm[k]=nd; break; }
    double g=r.u()*W; size_t last=0;
    if(g<Se*fe){ double left=g/fe; for(int a=0;a<L;a++) for(u32 y:pl){ size_t i=(size_t)a*N+y; if(w[i]>0&&left>=0){ last=i; left-=w[i]; } } step[j]=W/M/fe; }
    else if((g-=Se*fe)<Sd*fd){ double left=g/fd; auto isp=[&](u32 y){ for(u32 q:pl) if(q==y) return true; return false; }; for(int a=0;a<L;a++) for(u32 y:sp){ size_t i=(size_t)a*N+y; if(w[i]>0&&left>=0&&!isp(y)){ last=i; left-=w[i]; } } step[j]=W/M/fd; }
    else { bool ins=g<Sd*fd+Sm*fi; step[j]=W/M/(ins?fi:fo); do{ double left=r.u()*(ins?Si:So); size_t b=0,lastb=0; for(;b<nb;b++) if((bool)in[b&127]==ins&&bs[b]>0){ lastb=b; if(left<bs[b]) break; left-=bs[b]; } if(b==nb){ b=lastb; left=bs[b]; }
        size_t y=b*B; last=y; for(size_t i=y;i<y+B;i++) if(w[i]>0){ last=i; if(left<w[i]) break; left-=w[i]; } } while(ins&&inspan(last%N)); }
    ai=last/N; xi=last%N; { bool o=false; for(u32 q:pl) o|=q==xi; if(!o){ pl.push_back(xi); nd++; } } if(!inspan(xi)){ size_t k=sp.size(); for(size_t q=0;q<k;q++) sp.push_back(sp[q]^xi); rq++; }
    int z=xi>>7&127; if(!in[z]){ bool o[128]; memcpy(o,in,128); for(int k=0;k<128;k++) if(o[k]) in[k^z]=true; rk++; } rz[j+1]=rk; rd[j+1]=rq; rm[j+1]=nd; }
  ERZ=rz[T-1]; ERD=rd[T-1]; if(getenv("DIAG")){ HI=""; char b[64]; for(int k=1;k<T;k++){ snprintf(b,64," %d/%d:%.2f",rz[k],rd[k],step[k]*ldexp(1.0,k)); HI+=b; } } double rest=1; for(int j=T-1;j>=1;j--){ rest*=step[j]; if(le){ le->s[c][j][rz[j]][rd[j]][rm[j]]+=rest; le->n[c][j][rz[j]][rd[j]][rm[j]]++; } }
  return rest; }
static void fix(Learn&A,int T,int c){ for(int j=1;j<T;j++) for(int r=7;r>=0;r--) for(int q=16;q>=0;q--) for(int m=11;m>=1;m--){ int e=0; for(int i=0;i<T-j;i++) e+=min(m,q+1)+i; double g=ldexp(1.0,-e); V[c][j][r][q][m]=A.n[c][j][r][q][m]>=20&&A.s[c][j][r][q][m]>0?A.s[c][j][r][q][m]/A.n[c][j][r][q][m]:g; } }
int main(int n,char**v){
  if(n<7) return 2; load(v[1]); int T=atoi(v[2]); long S=atol(v[3]); u64 seed=strtoull(v[4],0,10); int th=atoi(v[5]); double sec=atof(v[6]);
  for(int c=0;c<2;c++){ Q[c].resize((size_t)16*L*N); for(int k=0;k<16;k++) for(int a=0;a<L;a++) for(u32 x=0;x<N;x++){ double p=P[(size_t)a*N+(x^k)]; Q[c][((size_t)k*L+a)*N+x]=c?1-p:p; } }
  double RS=n>7?atof(v[7]):1; // red draws for each blue draw
  for(int c=0;c<2;c++) for(auto&x:V[c]) for(auto&z:x) for(auto&q:z) for(double&y:q) y=1;
  { Rng r{seed^0xabcdef}; vector<float> w((size_t)L*N),bs((size_t)L*N/128); for(int c=0;c<2;c++){ static Learn A0,A; fix(A0,T,c); for(int k=0;k<8;k++){ for(int i=0;i<(k<6?1500:8000);i++) grow(c,T,r,w,bs,&A); fix(A,T,c);} } }
  if(getenv("DIAG")){ Rng r{99}; vector<float> w((size_t)L*N),bs((size_t)L*N/128); static double A[8][17],B[8][17],C[8][17]; int n=60000; map<double,string> top; for(int i=0;i<n;i++){ double y=ldexp(grow(0,T,r,w,bs,0),T*(T-1)/2-1); A[ERZ][ERD]+=y/n; B[ERZ][ERD]+=y*y/n; C[ERZ][ERD]++; top[y]=HI; if(top.size()>25) top.erase(top.begin()); } for(auto&k:top) printf("%.1f %s\n",k.first,k.second.c_str()); for(int a=0;a<8;a++) for(int b=0;b<17;b++) if(C[a][b]) printf("rz %d rd %d: draws %.0f mean part %.5f second moment %.5f\n",a,b,C[a][b],A[a][b],B[a][b]); return 0; }
  double F=ldexp(1.0,T*(T-1)/2-1); vector<double> m[2]; double sq[2]={0,0},mx[2]={0,0}; mutex mu; auto t0=chrono::steady_clock::now(); vector<thread> pool;
  auto el=[&]{ return chrono::duration<double>(chrono::steady_clock::now()-t0).count(); };
  for(int i=0;i<th;i++) pool.emplace_back([&,i]{ Rng r{seed*1000003ull+i*0x123456789abcdefull}; for(int k=0;k<5;k++) r.next(); vector<float> w((size_t)L*N),bs((size_t)L*N/128);
    while(el()<sec){ double s[2]={0,0},q[2]={0,0},x[2]={0,0}; for(int c=0;c<2;c++) for(long k=0;k<(c?S:(long)(S*RS));k++){ double y=F*grow(c,T,r,w,bs,0); s[c]+=y; q[c]+=y*y; if(y>x[c]) x[c]=y; }
      lock_guard<mutex> g(mu); for(int c=0;c<2;c++){ m[c].push_back(s[c]/(c?S:(long)(S*RS))); sq[c]+=q[c]; if(x[c]>mx[c]) mx[c]=x[c]; } } });
  for(auto&t:pool) t.join(); double tot=0,ev=0; size_t b=m[0].size();
  for(int c=0;c<2;c++){ double a=0,e=0; for(double x:m[c]) a+=x; a/=b; for(double x:m[c]) e+=(x-a)*(x-a); e=sqrt(e/b/(b-1.0)); double sd=sqrt(sq[c]/(b*(double)(c?S:(long)(S*RS)))-a*a);
    printf("%s %.9f error %.9f   one draw: spread %.4f, largest %.2f\n",c?"blue":"red ",a,e,sd,mx[c]); tot+=a; ev+=e*e; }
  printf("SUM  %.9f error %.9f   T %d blue groups %zu, %.0f s\n",tot,sqrt(ev),T,b*(size_t)S,el()); }

// Exact share of one-colored groups of eight in a table W(u,z) of red chances w / q, u and z of six bits, by equations and whole numbers modulo primes. No pattern is asked for: any table where, for each z, W depends on a few linear forms of u.
// For each z and each color the driver gives: equations form.u = c that must hold for the color to be possible at all, forms that have to be read, and one weight for every value of these forms.
// For a list z_1 = 0, z_2 <= .. <= z_8 with its number of orders: all equations of the 28 pairs are solved for u_2..u_8 (u_1 = 0). The forms to be read then take the values of an affine space, each for the same share 2^-rank of the u.
// The products of weights are added up over that space, either value by value, or pair by pair with the parities of the dependences as the state, whichever is shorter. No signs, no floating point.
// whole THREADS    stdin, again and again: K, K primes under 2^62, Q, q, then for z < Q, for red and blue: dead, number of equations, (form c).., number of forms, forms.., weights (bit j of the place = form j)
// stdout: K sums for red, K for blue, number of lists, seconds.   Sum over all lists of orders x 2^(42 - rank) x product of (weight / q), modulo each prime.
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128; const int KM=12; const u64 RHS=1ull<<42,VAR=RHS-1;
int K,Q; u64 pr[KM],ni[KM],mone[KM],mw[5041][KM],m2[43][KM];
static inline u64 redc(u128 t,int k){ u64 m=(u64)t*ni[k]; u64 r=(u64)((t+(u128)m*pr[k])>>64); return r>=pr[k]?r-pr[k]:r; }
static inline void mul(u64*a,const u64*b){ for(int k=0;k<K;k++) a[k]=redc((u128)a[k]*b[k],k); }
static inline void multo(u64*o,const u64*a,const u64*b){ for(int k=0;k<K;k++) o[k]=redc((u128)a[k]*b[k],k); }
static inline void add(u64*a,const u64*b){ for(int k=0;k<K;k++){ u64 s=a[k]+b[k]; a[k]=s>=pr[k]?s-pr[k]:s; } }
static u64 mont(u64 x,int k){ return (u64)(((u128)(x%pr[k])<<64)%pr[k]); }
static u64 power(u64 a,u64 e,u64 p){ u64 r=1; a%=p; for(;e;e>>=1){ if(e&1) r=(u128)r*a%p; a=(u128)a*a%p; } return r; }
struct Rec{ int dead,ne,nr; u64 e[6]; int ec[6]; u64 r[4]; char ty[16]; u64 w[16][KM],tot[KM]; } rec[64][2]; // ty: 0 = weight 0, 1 = weight 1, 2 = any other
struct Edge{ int x,i,v; };
struct Side{ u64 row[42],used=0; int rank=0,nf=0; bool alive=true; Edge f[28]; };
struct Act{ const Rec*R; int k; bool in[4]; int id[4]; u64 mask[4]; int one[4]; };
struct Job{ Side s[2]; u64 prod[2][9][KM],sum[2][KM],res[KM]; int z[8]; long lists=0; Act act[28]; int na=0; vector<u64>cur,nxt; vector<char>on,on2; Job(){ z[0]=0; memset(sum,0,sizeof sum); for(int c=0;c<2;c++) memcpy(prod[c][1],mone,sizeof mone); }
  static u64 expr(u64 t,int i,int v){ u64 a=t<<(6*(7-v)); if(i) a^=t<<(6*(7-i)); return a; }
  static bool meet(Side&S,u64 a){ while(a&VAR){ int b=__builtin_ctzll(a); if(!(S.used>>b&1)){ S.row[b]=a; S.used|=1ull<<b; S.rank++; return true; } a^=S.row[b]; } return a==0; }
  void pair(int c,int i,int v){ Side&S=s[c]; int x=z[i]^z[v]; const Rec&R=rec[x][c]; if(R.dead){ S.alive=false; return; } for(int j=0;j<R.ne;j++) if(!meet(S,expr(R.e[j],i,v)|(R.ec[j]?RHS:0))){ S.alive=false; return; } if(R.nr) S.f[S.nf++]={x,i,v}; else if(R.ty[0]==2) mul(prod[c][v+1],R.w[0]); }
  void walk(int e,u64 bits,const u64*p){ if(e==na){ add(res,p); return; } const Act&A=act[e]; for(int ch=0;ch<1<<A.k;ch++){ u64 b=bits; int q=0,cell=0; for(int j=0;j<A.R->nr;j++){ int y; if(A.in[j]){ y=ch>>q++&1; b|=(u64)y<<A.id[j]; } else y=__builtin_parityll(A.mask[j]&b)^A.one[j]; cell|=y<<j; } int t=A.R->ty[cell]; if(!t) continue; if(t==1) walk(e+1,b,p); else { u64 o[KM]; multo(o,p,A.R->w[cell]); walk(e+1,b,o); } } }
  void states(int D,const u64*dep,u64 target,const u64*p){ size_t N=(size_t)1<<D; cur.assign(N*K,0); on.assign(N,0); on[0]=1; for(int k=0;k<K;k++) cur[k]=p[k]; // state: for each dependence the parity of the forms read so far
    for(int e=0;e<na;e++){ const Act&A=act[e]; u64 col[4]; for(int j=0;j<A.R->nr;j++){ if(A.in[j]){ col[j]=0; for(int d=0;d<D;d++) col[j]|=(dep[d]>>A.id[j]&1)<<d; } else col[j]=1ull<<A.id[j]; } nxt.assign(N*K,0); on2.assign(N,0);
      for(int c=0;c<1<<A.R->nr;c++){ int t=A.R->ty[c]; if(!t) continue; u64 m=0; for(int j=0;j<A.R->nr;j++) if(c>>j&1) m^=col[j]; for(size_t x=0;x<N;x++) if(on[x]){ size_t y=x^m; on2[y]=1; if(t==1) add(&nxt[y*K],&cur[x*K]); else { u64 o[KM]; multo(o,&cur[x*K],A.R->w[c]); add(&nxt[y*K],o); } } } cur.swap(nxt); on.swap(on2); }
    if(on[target]) add(res,&cur[target*K]); }
  void leaf(int c,int w){ Side&S=s[c]; u64 p[KM]; memcpy(p,prod[c][8],sizeof p); int rank=S.rank; if(S.nf){ u64 piv[42],have=0,comb[42],dep[84],users=0,target=0; int F=0,D=0; static thread_local Act all[28];
      for(int n=0;n<S.nf;n++){ Act&A=all[n]; A.R=&rec[S.f[n].x][c]; A.k=0; for(int j=0;j<A.R->nr;j++){ u64 a=expr(A.R->r[j],S.f[n].i,S.f[n].v),m=0; bool in=false; while(a&VAR){ int b=__builtin_ctzll(a); if(S.used>>b&1) a^=S.row[b]; else if(have>>b&1){ a^=piv[b]; m^=comb[b]; } else { piv[b]=a; comb[b]=m^1ull<<F; have|=1ull<<b; in=true; break; } }
          A.in[j]=in; if(in){ A.id[j]=F++; A.k++; } else { if(D==84){ fprintf(stderr,"exit too many forms\n"); _Exit(1); } A.id[j]=D; A.mask[j]=m; A.one[j]=a!=0; users|=m; dep[D]=m; if(a&&D<64) target|=1ull<<D; D++; } } }
      na=0; int Fa=0; for(int n=0;n<S.nf;n++){ Act&A=all[n]; bool alone=A.k==A.R->nr; for(int j=0;j<A.R->nr&&alone;j++) alone=!(users>>A.id[j]&1); if(alone) mul(p,A.R->tot); else { act[na++]=A; Fa+=A.k; } } rank+=F; // a pair whose forms no other one depends on: all its values are free
      if(na){ memset(res,0,sizeof res); if(D<=20&&Fa>D+3) states(D,dep,target,p); else walk(0,0,p); memcpy(p,res,sizeof p); } }
    mul(p,mw[w]); mul(p,m2[42-rank]); add(sum[c],p); }
  void go(int v,int run,int w){ if(v==8){ lists++; for(int c=0;c<2;c++) if(s[c].alive) leaf(c,w); return; } for(int x=v>1?z[v-1]:0;x<Q;x++) place(v,x,run,w); }
  void place(int v,int x,int run,int w,int next=-1){ int r=(v>1&&x==z[v-1])?run+1:1; z[v]=x; struct{ u64 used; int rank,nf; bool alive; } k[2]; for(int c=0;c<2;c++){ Side&S=s[c]; k[c]={S.used,S.rank,S.nf,S.alive}; if(S.alive) memcpy(prod[c][v+1],prod[c][v],sizeof(u64)*K); for(int i=0;i<v&&S.alive;i++) pair(c,i,v); }
    if(s[0].alive||s[1].alive){ if(next>=0) place(v+1,next,r,w/r); else go(v+1,r,w/r); } for(int c=0;c<2;c++){ Side&S=s[c]; S.used=k[c].used; S.rank=k[c].rank; S.nf=k[c].nf; S.alive=k[c].alive; } } };
int main(int c,char**a){ if(c<2) return 1; int TH=atoi(a[1]); auto stop=[](const char*t){ fprintf(stderr,"exit %s\n",t); exit(1); };
  while(cin>>K){ if(K<1||K>KM) stop("number of primes"); for(int k=0;k<K;k++){ cin>>pr[k]; if(!(pr[k]&1)||pr[k]>>62) stop("prime"); u64 v=1; for(int i=0;i<6;i++) v*=2-pr[k]*v; ni[k]=0-v; mone[k]=mont(1,k); for(int w=0;w<=5040;w++) mw[w][k]=mont(w,k); for(int w=0;w<43;w++) m2[w][k]=mont(1ull<<w,k); }
    u64 q; cin>>Q>>q; if(!cin||Q<2||Q>64||q<1) stop("bad input"); u64 iq[KM]; for(int k=0;k<K;k++) iq[k]=power(q,pr[k]-2,pr[k]);
    for(int x=0;x<Q;x++) for(int s=0;s<2;s++){ Rec&R=rec[x][s]; memset(&R,0,sizeof R); cin>>R.dead>>R.ne; if(!cin||R.ne<0||R.ne>6) stop("bad equations"); for(int j=0;j<R.ne;j++) cin>>R.e[j]>>R.ec[j]; cin>>R.nr; if(!cin||R.nr<0||R.nr>4) stop("more than four forms at one z"); for(int j=0;j<R.nr;j++) cin>>R.r[j]; for(int j=0;j<1<<R.nr;j++){ u64 w; cin>>w; if(!cin||w>q) stop("bad weight"); R.ty[j]=w==0?0:w==q?1:2; for(int k=0;k<K;k++) R.w[j][k]=mont((u128)w*iq[k]%pr[k],k); add(R.tot,R.w[j]); } }
    auto t0=chrono::steady_clock::now(); vector<std::pair<int,int>>todo; for(int x=0;x<Q;x++) for(int y=x;y<Q;y++) todo.push_back({x,y}); atomic<size_t>nx(0); mutex mu; u64 all[2][KM]; memset(all,0,sizeof all); long lists=0; vector<thread>th;
    for(int t=0;t<TH;t++) th.emplace_back([&]{ auto j=make_unique<Job>(); size_t i; while((i=nx++)<todo.size()) j->place(1,todo[i].first,1,5040,todo[i].second); lock_guard<mutex>l(mu); lists+=j->lists; for(int s=0;s<2;s++) add(all[s],j->sum[s]); }); for(auto&x:th) x.join();
    for(int s=0;s<2;s++) for(int k=0;k<K;k++) printf("%llu ",redc(all[s][k],k)); printf("%ld %.1f\n",lists,chrono::duration<double>(chrono::steady_clock::now()-t0).count()); fflush(stdout); } }

// The exact value of a table for groups of 8 points after its random entries were replaced by one more bit.
//
//     g++ -O3 -march=native -std=c++17 -fopenmp exact.cpp -o exact
//     ./exact lower.tab THREADS PRIMES
//
// This is exact_value.cpp of github.com/kingworks-dev/ramsey-multiplicity-k8-bent (MIT, Copyright (c) 2026 King AI, see LICENSE-KING)
// with one addition: "circle" and "extra", the change of the value when every part gets one more bit and a random pair is
// random, at twice the chance, only where the two bits differ. If the random pairs of a branch form no circle, nothing
// changes. So only branches with a circle of random pairs are corrected.
//
// Points (u,z) in F2^6 x F2^6. For each z the chances as a function of u are a small decision tree on linear forms of u.
// It runs over the lists of z (first point 0) and walks the 28 trees keeping one system of equations in the 42 bits of u2..u8.
// PRIMES = 0: decimals only. PRIMES > 0: also modulo that many primes below 2^61, for fraction.py. It goes on after a stop.
// The decimals here add billions of small numbers to a large one and are right to about 9 digits. The fraction is exact.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;typedef unsigned long long u64;typedef unsigned __int128 u128;
const int n=6,Z=64;const u64 MASK=(1ull<<42)-1,RH=1ull<<62;int s,NP;
struct Nd{int form,rh,k0,k1,val;};vector<Nd> nd;int root_[2][Z];int nval;vector<double> vd;const int MP=8;vector<array<u64,MP>> vm;
u64 P[MP],PI[MP],R2[MP],ONE[MP];
u64 pw(u64 b,u64 e,u64 p){u64 r=1;b%=p;for(;e;e>>=1,b=(u128)b*b%p)if(e&1)r=(u128)r*b%p;return r;}
bool prime(u64 p){for(u64 a:{2,3,5,7,11,13,17,19,23,29,31,37}){if(p%a==0)return p==a;u64 d=p-1;int k=0;while(d%2==0)d/=2,k++;u64 x=pw(a,d,p);if(x==1||x==p-1)continue;bool ok=false;for(int i=1;i<k&&!ok;i++){x=(u128)x*x%p;ok=x==p-1;}if(!ok)return false;}return true;}
inline u64 mm(u64 a,u64 b,int k){u128 t=(u128)a*b;u64 m=(u64)t*PI[k];u64 r=(t+(u128)m*P[k])>>64;return r>=P[k]?r-P[k]:r;}
map<int,int> vid;
int vals(int w){auto it=vid.find(w);if(it!=vid.end())return it->second;int i=vd.size();vid[w]=i;vd.push_back((double)w/s);array<u64,MP>a{};for(int k=0;k<NP;k++){u64 q=(u128)(w%P[k])*pw(s,P[k]-2,P[k])%P[k];a[k]=mm(q,R2[k],k);}vm.push_back(a);return i;}
double ent(const vector<int>&S,const vector<int>&w){map<int,int>c;for(int u:S)c[w[u]]++;double e=0;for(auto&x:c)e+=x.second*log2((double)S.size()/x.second);return e+1e-9*c.size();}
int build(const vector<int>&S,const vector<int>&w){bool same=true;for(int u:S)same&=w[u]==w[S[0]];if(same){nd.push_back({0,0,0,0,w[S[0]]==0?-1:w[S[0]]==s?-2:vals(w[S[0]])});return nd.size()-1;}
 double b=1e18;int bf=0;for(int f=1;f<Z;f++){vector<int>A,B;for(int u:S)(__builtin_parity(u&f)?B:A).push_back(u);if(A.empty()||B.empty())continue;double e=ent(A,w)+ent(B,w);if(e<b-1e-7)b=e,bf=f;}
 vector<int>A,B;for(int u:S)(__builtin_parity(u&bf)?B:A).push_back(u);int i=nd.size();nd.push_back({bf,0,0,0,0});int a=build(A,w),c=build(B,w);nd[i].k0=a;nd[i].k1=c;return i;}
struct W{double d;u64 m[MP];};
vector<double> xd;vector<array<u64,MP>> xm;vector<char> maj;   // the factor of a mixed pair where the bits differ. Where they are equal: 1 for the main color, 0 for the other
void extra(int s){for(auto&p:vector<pair<int,int>>(vid.begin(),vid.end())){int w=p.first,i=p.second;if((int)xd.size()<=i){xd.resize(i+1);xm.resize(i+1);maj.resize(i+1);}
 maj[i]=2*w>s;int y=maj[i]?2*w-s:2*w;xd[i]=(double)y/s;for(int k=0;k<NP;k++)xm[i][k]=mm((u128)(y%P[k])*pw(s,P[k]-2,P[k])%P[k],R2[k],k);}}
struct Run{int ea[30],eb[30],ev[30];double cor=0;u128 cm[MP]={};u64 circ=0;
 void circle(int w,u64 c){int f[8];for(int i=0;i<8;i++)f[i]=i;auto root=[&](int x){while(f[x]!=x)x=f[x];return x;};bool cy=false;for(int j=0;j<w;j++){int a=root(ea[j]),b=root(eb[j]);if(a==b)cy=true;else f[a]=b;}if(!cy)return;circ++;
  double t=0;u64 tm[MP]={};for(int x=0;x<256;x+=2){double y=1;bool z=false;int l[30],n=0;for(int j=0;j<w;j++){if((x>>ea[j]^x>>eb[j])&1){y*=xd[ev[j]];l[n++]=ev[j];}else if(!maj[ev[j]]){z=true;break;}}if(z)continue;t+=y;
   for(int k=0;k<NP;k++){u64 q=ONE[k];for(int j=0;j<n;j++)q=mm(q,xm[l[j]][k],k);tm[k]=(tm[k]+q)%P[k];}}
  cor+=(t/128-st[w].d)*(double)c;for(int k=0;k<NP;k++){u64 a=(tm[k]+P[k]-(u64)((u128)128*st[w].m[k]%P[k]))%P[k];cm[k]+=(u128)a*(c%P[k])%P[k];}}
 int col;u64 pv[42];int z[8];W st[30];double acc=0;u128 am[MP]={};u64 leaves=0;double mult;u64 imult;
 // add the edges i..m-1 of vertex m, w = index in weight stack
 void edge(int m,int i,int node,u64 used,int w,int run,int ord){const Nd&q=nd[node];
  if(q.val){int nw=w;if(q.val==-1)return;if(q.val>=0||0){}
   if(q.val>0){ea[w]=i;eb[w]=m;ev[w]=q.val;st[w+1].d=st[w].d*vd[q.val];for(int k=0;k<NP;k++)st[w+1].m[k]=mm(st[w].m[k],vm[q.val][k],k);nw=w+1;}
   if(i+1<m){edge(m,i+1,root_[col][z[i+1]^z[m]],used,nw,run,ord);return;}
   next(m+1,used,nw,run,ord);return;}
  u64 f=q.form,r=(f<<(6*(m-1)))^(i?f<<(6*(i-1)):0);while(u64 l=r&MASK&used)r^=pv[__builtin_ctzll(l)];
  if(!(r&MASK)){edge(m,i,(r&RH)?q.k1:q.k0,used,w,run,ord);return;}
  int b=__builtin_ctzll(r&MASK);u64 keep=pv[b];
  // system row: r.u = value ; form value v => row rhs = v ^ rhs(r)
  if(nd[q.k0].val!=-1){pv[b]=r;edge(m,i,q.k0,used|1ull<<b,w,run,ord);}
  if(nd[q.k1].val!=-1){pv[b]=r^RH;edge(m,i,q.k1,used|1ull<<b,w,run,ord);}
  pv[b]=keep;}
 void next(int m,u64 used,int w,int run,int ord){if(m==8){leaves++;u64 c=(u64)ord<<(42-__builtin_popcountll(used));acc+=st[w].d*(double)c;if(w>2)circle(w,c);for(int k=0;k<NP;k++){am[k]+=(u128)st[w].m[k]*(c%P[k])%P[k];}return;}
  for(int x=z[m-1];x<Z;x++){int r=x==z[m-1]?run+1:1;z[m]=x;edge(m,0,root_[col][x],used,w,r,ord/r);}}
};
int main(int c,char**v){setvbuf(stdout,0,_IOLBF,0);ifstream f(v[1]);int e,d,t;f>>e>>s>>d;for(int i=0;i<d;i++)f>>t;vector<int>T(4096);for(int&x:T)f>>x;if(!f||e!=8||d!=12)return puts("format"),1;
 omp_set_num_threads(atoi(v[2]));NP=atoi(v[3]);u64 p=(1ull<<61)-1;for(int k=0;k<NP;p-=2)if(prime(p)){P[k]=p;u64 i=1;for(int j=0;j<6;j++)i*=2-p*i;PI[k]=-i;u64 r=(u64)(((u128)1<<64)%p);R2[k]=(u128)r*r%p;ONE[k]=r;k++;}
 vd.push_back(0);vm.push_back({});vector<vector<int>>all;nd.push_back({});
 for(int col=0;col<2;col++)for(int z=0;z<Z;z++){vector<int>w(64),S(64);iota(S.begin(),S.end(),0);for(int u=0;u<64;u++)w[u]=col?s-T[u+64*z]:T[u+64*z];root_[col][z]=build(S,w);}
 extra(s);double t0=omp_get_wtime();string ck=string(v[1])+".ck"+v[3];struct Rc{bool ok=false;double d,c;u64 L;u64 m[MP],n[MP];};vector<Rc> rc(2*Z*Z);int had=0;
 {ifstream g(ck);string l;while(getline(g,l)){stringstream q(l);int col,a,b;string ds,cs,end;Rc r;q>>col>>a>>b>>r.L>>ds>>cs;for(int k=0;k<NP;k++)q>>r.m[k]>>r.n[k];q>>end;if(!q||end!="e")continue;r.d=strtod(ds.c_str(),0);r.c=strtod(cs.c_str(),0);r.ok=true;had+=!rc[(col*Z+a)*Z+b].ok;rc[(col*Z+a)*Z+b]=r;}}
 FILE*o=fopen(ck.c_str(),"a");fprintf(o,"\n");fprintf(stderr,"%s: %d parts already done\n",v[1],had);
 auto C5=[](double k){return k*(k+1)*(k+2)*(k+3)*(k+4)/120;};vector<array<int,3>>job;double all_=0,dn=0,last=t0;
 for(int col=1;col>=0;col--)for(int a=0;a<Z;a++)for(int b=a;b<Z;b++){double q=C5(Z-b);all_+=q;if(rc[(col*Z+a)*Z+b].ok)dn+=q;else job.push_back({col,a,b});}double dn0=dn;
 stable_sort(job.begin(),job.end(),[](auto&x,auto&y){return x[2]<y[2];});
 #pragma omp parallel for schedule(dynamic,1)
 for(size_t j=0;j<job.size();j++){int col=job[j][0],a=job[j][1],b=job[j][2];static thread_local Run R;R.acc=0;R.cor=0;R.leaves=0;for(int k=0;k<MP;k++)R.am[k]=R.cm[k]=0;R.col=col;R.z[0]=0;R.z[1]=a;R.z[2]=b;R.st[0].d=1;for(int k=0;k<NP;k++)R.st[0].m[k]=ONE[k];
   struct Two{Run&R;int b;void e(int m,int i,int node,u64 used,int w){const Nd&q=nd[node];if(q.val){if(q.val==-1)return;int nw=w;if(q.val>0){R.ea[w]=i;R.eb[w]=m;R.ev[w]=q.val;R.st[w+1].d=R.st[w].d*vd[q.val];for(int k=0;k<NP;k++)R.st[w+1].m[k]=mm(R.st[w].m[k],vm[q.val][k],k);nw=w+1;}
      if(i+1<m){e(m,i+1,root_[R.col][R.z[i+1]^R.z[m]],used,nw);return;}
      if(m==1){e(2,0,root_[R.col][R.z[2]],used,nw);return;}int run=R.z[1]==R.z[2]?2:1;R.next(3,used,nw,run,5040/run);return;}
     u64 f=q.form,r=(f<<(6*(m-1)))^(i?f<<(6*(i-1)):0);while(u64 l=r&MASK&used)r^=R.pv[__builtin_ctzll(l)];
     if(!(r&MASK)){e(m,i,(r&RH)?q.k1:q.k0,used,w);return;}int B=__builtin_ctzll(r&MASK);R.pv[B]=r;e(m,i,q.k0,used|1ull<<B,w);R.pv[B]=r^RH;e(m,i,q.k1,used|1ull<<B,w);}} tw{R,b};
   tw.e(1,0,root_[col][a],0,0);
  #pragma omp critical
  {Rc&r=rc[(col*Z+a)*Z+b];r.ok=true;r.d=R.acc;r.c=R.cor;r.L=R.leaves;fprintf(o,"%d %d %d %llu %a %a",col,a,b,r.L,r.d,r.c);for(int k=0;k<NP;k++)r.m[k]=(u64)(R.am[k]%P[k]),r.n[k]=(u64)(R.cm[k]%P[k]),fprintf(o," %llu %llu",r.m[k],r.n[k]);fprintf(o," e\n");fflush(o);
   dn+=C5(Z-b);double t=omp_get_wtime();if(t-last>30){last=t;fprintf(stderr,"%s: %.2f%% of the multisets, %.0f s\n",v[1],100*dn/all_,t-t0);}}}
 double tot=0,cor=0;vector<u64>tm(NP,0),tn(NP,0);for(int col=0;col<2;col++){double ct=0;u64 L=0;for(int a=0;a<Z;a++)for(int b=a;b<Z;b++){Rc&r=rc[(col*Z+a)*Z+b];if(!r.ok)return puts("missing part"),1;ct+=r.d;cor+=r.c;L+=r.L;for(int k=0;k<NP;k++)tm[k]=(tm[k]+r.m[k])%P[k],tn[k]=(tn[k]+r.n[k])%P[k];}tot+=ct;fprintf(stderr,"%s %.15f, %llu leaves\n",col?"blue":"red",ct*ldexp(1,27-84),L);}
 printf("value %.16f\nchange %.12e\nwith the bit %.16f\n",tot*ldexp(1,27-84),cor*ldexp(1,27-84),(tot+cor)*ldexp(1,27-84));for(int k=0;k<NP;k++){u64 x=mm(tn[k],1,k);printf("change times 128: %llu %llu\n",P[k],(u64)((u128)x*pw(s,28,P[k])%P[k]));}for(int k=0;k<NP;k++){u64 x=mm(tm[k],1,k);printf("%llu %llu\n",P[k],(u64)((u128)x*pw(s,28,P[k])%P[k]));} if(NP){u64 x=mm(tm[0],1,0),y=mm(tn[0],1,0),q=pw(s,28,P[0]);x=(u128)x*q%P[0];y=(u128)y*q%P[0];printf("rest of 128 * 2^84 * q^28 * share modulo %llu: coins %llu, bit %llu\n",P[0],(u64)((u128)128*x%P[0]),(u64)(((u128)128*x+y)%P[0]));}}

/* hb3d.c -- 3D SU(2) Wilson lattice, periodic N^3 torus, heat bath (Kennedy-Pendleton / rejection) + overrelaxation.
   Action weight exp(beta * sum_p 1/2 tr U_p).  Output: block means of p = <1/2 tr U_p> (one JSON line per block).
   usage: hb3d beta N seed nblocks B therm nor out.jsonl ckpt.bin
   Restart: if ckpt.bin exists the run continues from the saved links+RNG (the wrapper run_job.py truncates the jsonl to the ckpt block count).
   Build: gcc -O3 -march=native -o hb3d hb3d.c -lm        [numerico] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct { double a0,a1,a2,a3; } Q;           /* a0 + i a.sigma */
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static inline double U01(void){return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0);}  /* (0,1) */
static void seedrng(uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}}
static inline double gauss(void){return sqrt(-2*log(U01()))*cos(6.283185307179586*U01());}
static inline Q qm(Q a,Q b){Q c;
 c.a0=a.a0*b.a0-a.a1*b.a1-a.a2*b.a2-a.a3*b.a3;
 c.a1=a.a0*b.a1+b.a0*a.a1-(a.a2*b.a3-a.a3*b.a2);
 c.a2=a.a0*b.a2+b.a0*a.a2-(a.a3*b.a1-a.a1*b.a3);
 c.a3=a.a0*b.a3+b.a0*a.a3-(a.a1*b.a2-a.a2*b.a1);return c;}
static inline Q qd(Q a){Q c={a.a0,-a.a1,-a.a2,-a.a3};return c;}
static inline Q qadd(Q a,Q b){Q c={a.a0+b.a0,a.a1+b.a1,a.a2+b.a2,a.a3+b.a3};return c;}
static inline Q qrand(void){double x=gauss(),y=gauss(),z=gauss(),w=gauss(),n=1/sqrt(x*x+y*y+z*z+w*w);Q c={x*n,y*n,z*n,w*n};return c;}
static int N,V; static double *L; static int *nb; /* nb[8*x + 2*mu+{0:+,1:-}] */
#define LK(x,mu) (*(Q*)(L+4*(3*(size_t)(x)+(mu))))
static inline Q staple(int x,int mu){
 Q S={0,0,0,0};
 for(int nu=0;nu<3;nu++){ if(nu==mu)continue;
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu], xN=nb[8*x+2*nu+1], xmN=nb[8*xm+2*nu+1];
  Q s1=qm(qm(LK(xm,nu),qd(LK(xn,mu))),qd(LK(x,nu)));
  Q s2=qm(qm(qd(LK(xmN,nu)),qd(LK(xN,mu))),LK(xN,nu));
  S=qadd(S,qadd(s1,s2)); }
 return S;}
static double draw_a0(double al){ /* density ~ sqrt(1-a^2) exp(al a) on [-1,1] */
 if(al<2.0){ for(;;){ double a=qrand().a0; if(U01()<=exp(al*(a-1)))return a; } }
 for(;;){ double c=cos(6.283185307179586*U01());
   double d=-(log(U01())+c*c*log(U01()))/al;
   double r4=U01(); if(r4*r4<=1-0.5*d && d<=2.0) return 1-d; } }
static void heatbath_link(int x,int mu,double beta){
 Q S=staple(x,mu); double k=sqrt(S.a0*S.a0+S.a1*S.a1+S.a2*S.a2+S.a3*S.a3);
 if(k<1e-12){LK(x,mu)=qrand();return;}
 Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
 double a0=draw_a0(beta*k); double r=sqrt(fmax(0,1-a0*a0));
 double x1=gauss(),x2=gauss(),x3=gauss(),n=r/sqrt(x1*x1+x2*x2+x3*x3);
 Q W={a0,x1*n,x2*n,x3*n}; LK(x,mu)=qm(W,qd(Vv)); }
static void or_link(int x,int mu){
 Q S=staple(x,mu); double k=sqrt(S.a0*S.a0+S.a1*S.a1+S.a2*S.a2+S.a3*S.a3);
 if(k<1e-12)return; Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
 Q Vd=qd(Vv); Q Ud=qd(LK(x,mu)); Q R=qm(qm(Vd,Ud),Vd);
 double n=1/sqrt(R.a0*R.a0+R.a1*R.a1+R.a2*R.a2+R.a3*R.a3); R.a0*=n;R.a1*=n;R.a2*=n;R.a3*=n; LK(x,mu)=R; }
static double plaq(void){ double t=0;
 for(int x=0;x<V;x++) for(int mu=0;mu<3;mu++) for(int nu=mu+1;nu<3;nu++){
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu];
  Q p=qm(qm(LK(x,mu),LK(xm,nu)),qm(qd(LK(xn,mu)),qd(LK(x,nu)))); t+=p.a0; }
 return t/(3.0*V); }
static void sweep(double beta,int nor){
 for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)heatbath_link(x,mu,beta);
 for(int r=0;r<nor;r++)for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)or_link(x,mu);
 for(size_t i=0;i<(size_t)3*V;i++){Q*q=(Q*)(L+4*i);double n=1/sqrt(q->a0*q->a0+q->a1*q->a1+q->a2*q->a2+q->a3*q->a3);q->a0*=n;q->a1*=n;q->a2*=n;q->a3*=n;}}
int main(int argc,char**argv){
 if(argc<10){fprintf(stderr,"usage: %s beta N seed nblocks B therm nor out.jsonl ckpt.bin\n",argv[0]);return 2;}
 double beta=atof(argv[1]); N=atoi(argv[2]); uint64_t seed=strtoull(argv[3],0,10); int nblocks=atoi(argv[4]),B=atoi(argv[5]),therm=atoi(argv[6]),nor=atoi(argv[7]);
 const char*out=argv[8],*ck=argv[9];
 V=N*N*N; L=malloc(sizeof(double)*12*(size_t)V); nb=malloc(sizeof(int)*8*(size_t)V);
 for(int z=0;z<N;z++)for(int y=0;y<N;y++)for(int x=0;x<N;x++){int i=(z*N+y)*N+x,c[3]={x,y,z};
  for(int mu=0;mu<3;mu++){int d[3]={c[0],c[1],c[2]};d[mu]=(c[mu]+1)%N;nb[8*i+2*mu]=(d[2]*N+d[1])*N+d[0];d[mu]=(c[mu]+N-1)%N;nb[8*i+2*mu+1]=(d[2]*N+d[1])*N+d[0];}}
 int done=-1; FILE*f=fopen(ck,"rb");
 if(f){ int hdr[3]; if(fread(hdr,sizeof(int),3,f)==3&&hdr[0]==N&&hdr[1]==B&&fread(s,8,4,f)==4&&fread(L,sizeof(double),12*(size_t)V,f)==(size_t)12*V) done=hdr[2]; fclose(f);}
 if(done<0){ done=0; seedrng(seed*1000003ULL+(uint64_t)N);
   for(size_t i=0;i<(size_t)3*V;i++){Q q=qrand();memcpy(L+4*i,&q,sizeof q);}
   for(int t=0;t<therm;t++)sweep(beta,nor); }
 for(int b=done;b<nblocks;b++){ double sp=0,sp2=0;
   for(int t=0;t<B;t++){sweep(beta,nor);double p=plaq();sp+=p;sp2+=p*p;}
   FILE*g=fopen(out,"a"); fprintf(g,"{\"beta\":%.6f,\"N\":%d,\"seed\":%llu,\"blk\":%d,\"B\":%d,\"p\":%.12f,\"p2\":%.12f}\n",beta,N,(unsigned long long)seed,b,B,sp/B,sp2/B); fclose(g);
   char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ck); FILE*h=fopen(tmp,"wb"); int hdr[3]={N,B,b+1};
   fwrite(hdr,sizeof(int),3,h);fwrite(s,8,4,h);fwrite(L,sizeof(double),12*(size_t)V,h);fclose(h);rename(tmp,ck); }
 return 0; }

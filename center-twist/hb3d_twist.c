/* hb3d_twist.c -- 3D SU(2) Wilson lattice on an anisotropic periodic torus Lx x Ly x Lt (axes 0,1,2 = x,y,t), heat bath
   (Kennedy-Pendleton / rejection) + overrelaxation: copy of delta-map/hb3d.c (same RNG, same updates, same U*staple convention)
   with a coefficient lambda on the plaquettes of a centre-twist stack.
   Weight: exp( beta * sum_p c_p * 1/2 tr U_p ),  c_p = lambda on the stack, 1 elsewhere.
   Stacks (Z2 twist n_{it} in the (i,t) plane; time = axis 2):
     mode bit 1 (k_x): plaquettes in the (x,t) plane with x = Lx-1, t = Lt-1, all y   (Ly plaquettes)  <-> Omega_x inserted in Tr T^Lt
     mode bit 2 (k_y): plaquettes in the (y,t) plane with y = Ly-1, t = Lt-1, all x   (Lx plaquettes)  <-> Omega_y
   lambda = 1: untwisted Z_0;  lambda = -1: twisted Z_k.  d/dlambda log Z(lambda) = beta <S_stack>_lambda, S_stack = sum_stack 1/2 tr U_p, so
     F_v := -log(Z_k/Z_0) = beta * int_{-1}^{1} <S_stack>_lambda dlambda.
   Output: one JSON line per block of B sweeps: p (mean plaquette, all 3V plaquettes), p2, s (mean S_stack), s2, nst, and si, si2: the same
   for the improved estimator of S_stack (one link per stack plaquette integrated exactly; same expectation, smaller variance).
   usage: hb3d_twist beta Lx Ly Lt mode lambda seed nblocks B therm nor out.jsonl ckpt.bin
   For Lx=Ly=Lt=N and lambda=1 the chain is bit-identical to hb3d with the same seed (same site order, seed seed*1000003+N).
   Restart: if ckpt.bin exists the run continues from the saved links+RNG (run_twist.py truncates the jsonl to the ckpt block count).
   Build: gcc -O3 -march=native -o hb3d_twist hb3d_twist.c -lm        [numerico] */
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
static inline Q qsc(double c,Q a){Q r={c*a.a0,c*a.a1,c*a.a2,c*a.a3};return r;}
static inline Q qrand(void){double x=gauss(),y=gauss(),z=gauss(),w=gauss(),n=1/sqrt(x*x+y*y+z*z+w*w);Q c={x*n,y*n,z*n,w*n};return c;}
static int Lx,Ly,Lt,V; static double *L; static int *nb; /* nb[8*x + 2*mu+{0:+,1:-}] */
static double *cf;   /* cf[3*x + plane], plane 0=(0,1), 1=(0,2), 2=(1,2): coefficient of the plaquette with base x */
static int *stk, nst; /* stack plaquettes: (base site, plane) */
#define LK(x,mu) (*(Q*)(L+4*(3*(size_t)(x)+(mu))))
static inline int pl(int mu,int nu){ int a=mu<nu?mu:nu, b=mu<nu?nu:mu; return a==0?(b==1?0:1):2; }
static inline Q staple(int x,int mu){
 Q S={0,0,0,0};
 for(int nu=0;nu<3;nu++){ if(nu==mu)continue;
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu], xN=nb[8*x+2*nu+1], xmN=nb[8*xm+2*nu+1];
  int P=pl(mu,nu); double c1=cf[3*x+P], c2=cf[3*xN+P];
  Q s1=qm(qm(LK(xm,nu),qd(LK(xn,mu))),qd(LK(x,nu)));
  Q s2=qm(qm(qd(LK(xmN,nu)),qd(LK(xN,mu))),LK(xN,nu));
  if(c1!=1.0) s1=qsc(c1,s1);
  if(c2!=1.0) s2=qsc(c2,s2);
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
static inline double plaqv(int x,int mu,int nu){ int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu];
  Q p=qm(qm(LK(x,mu),LK(xm,nu)),qm(qd(LK(xn,mu)),qd(LK(x,nu)))); return p.a0; }
static double plaq(void){ double t=0;
 for(int x=0;x<V;x++) for(int mu=0;mu<3;mu++) for(int nu=mu+1;nu<3;nu++) t+=plaqv(x,mu,nu);
 return t/(3.0*V); }
static double stackobs(void){ double t=0;
 for(int i=0;i<nst;i++){ int x=stk[2*i], P=stk[2*i+1]; int mu=(P==2)?1:0, nu=(P==0)?1:2; t+=plaqv(x,mu,nu); }
 return t; }
static double besr(double al){ /* I_2(al)/I_1(al) by backward continued fraction  r_nu = I_{nu+1}/I_nu = 1/(2(nu+1)/al + r_{nu+1}) */
 if(al<1e-8) return al/4; int M=40+(int)(2*al); double r=0; for(int nu=M;nu>=1;nu--) r=1.0/(2.0*(nu+1)/al+r); return r; }
static double stackimp(double beta){ /* improved estimator: one link of each stack plaquette integrated with its exact conditional law
   (stack plaquettes share no link): E[1/2 tr U_p | rest] = I2(beta k)/I1(beta k) * Re( Vbar^dagger s_p ), Vbar = S/k, S = weighted staple */
 double t=0;
 for(int i=0;i<nst;i++){ int x=stk[2*i], P=stk[2*i+1]; int mu=(P==2)?1:0, nu=2;
  Q S=staple(x,mu); double k=sqrt(S.a0*S.a0+S.a1*S.a1+S.a2*S.a2+S.a3*S.a3);
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu];
  Q s1=qm(qm(LK(xm,nu),qd(LK(xn,mu))),qd(LK(x,nu)));
  if(k<1e-12) continue;
  Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
  t+=besr(beta*k)*qm(qd(Vv),s1).a0; }
 return t; }
static void sweep(double beta,int nor){
 for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)heatbath_link(x,mu,beta);
 for(int r=0;r<nor;r++)for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)or_link(x,mu);
 for(size_t i=0;i<(size_t)3*V;i++){Q*q=(Q*)(L+4*i);double n=1/sqrt(q->a0*q->a0+q->a1*q->a1+q->a2*q->a2+q->a3*q->a3);q->a0*=n;q->a1*=n;q->a2*=n;q->a3*=n;}}
int main(int argc,char**argv){
 if(argc<14){fprintf(stderr,"usage: %s beta Lx Ly Lt mode lambda seed nblocks B therm nor out.jsonl ckpt.bin\n",argv[0]);return 2;}
 double beta=atof(argv[1]); Lx=atoi(argv[2]); Ly=atoi(argv[3]); Lt=atoi(argv[4]); int mode=atoi(argv[5]); double lam=atof(argv[6]);
 uint64_t seed=strtoull(argv[7],0,10); int nblocks=atoi(argv[8]),B=atoi(argv[9]),therm=atoi(argv[10]),nor=atoi(argv[11]);
 const char*out=argv[12],*ck=argv[13];
 V=Lx*Ly*Lt; L=malloc(sizeof(double)*12*(size_t)V); nb=malloc(sizeof(int)*8*(size_t)V); cf=malloc(sizeof(double)*3*(size_t)V);
 stk=malloc(sizeof(int)*2*(size_t)(Lx+Ly)); nst=0;
 int dim[3]={Lx,Ly,Lt};
 for(int z=0;z<Lt;z++)for(int y=0;y<Ly;y++)for(int x=0;x<Lx;x++){int i=(z*Ly+y)*Lx+x,c[3]={x,y,z};
  for(int mu=0;mu<3;mu++){int d[3]={c[0],c[1],c[2]};d[mu]=(c[mu]+1)%dim[mu];nb[8*i+2*mu]=(d[2]*Ly+d[1])*Lx+d[0];d[mu]=(c[mu]+dim[mu]-1)%dim[mu];nb[8*i+2*mu+1]=(d[2]*Ly+d[1])*Lx+d[0];}
  cf[3*i]=cf[3*i+1]=cf[3*i+2]=1.0;
  if((mode&1) && x==Lx-1 && z==Lt-1){cf[3*i+1]=lam; stk[2*nst]=i; stk[2*nst+1]=1; nst++;}
  if((mode&2) && y==Ly-1 && z==Lt-1){cf[3*i+2]=lam; stk[2*nst]=i; stk[2*nst+1]=2; nst++;}}
 int done=-1; FILE*f=fopen(ck,"rb");
 if(f){ int hdr[6]; double lm; if(fread(hdr,sizeof(int),6,f)==6&&hdr[0]==Lx&&hdr[1]==Ly&&hdr[2]==Lt&&hdr[3]==mode&&hdr[4]==B&&fread(&lm,8,1,f)==1&&lm==lam
        &&fread(s,8,4,f)==4&&fread(L,sizeof(double),12*(size_t)V,f)==(size_t)12*V) done=hdr[5]; fclose(f);}
 if(done<0){ done=0; seedrng(seed*1000003ULL+(uint64_t)Lx);
   for(size_t i=0;i<(size_t)3*V;i++){Q q=qrand();memcpy(L+4*i,&q,sizeof q);}
   for(int t=0;t<therm;t++)sweep(beta,nor); }
 for(int b=done;b<nblocks;b++){ double sp=0,sp2=0,ss=0,ss2=0,si=0,si2=0;
   for(int t=0;t<B;t++){sweep(beta,nor);double p=plaq(),q=stackobs(),qi=stackimp(beta);sp+=p;sp2+=p*p;ss+=q;ss2+=q*q;si+=qi;si2+=qi*qi;}
   FILE*g=fopen(out,"a"); fprintf(g,"{\"beta\":%.6f,\"Lx\":%d,\"Ly\":%d,\"Lt\":%d,\"mode\":%d,\"lam\":%.6f,\"seed\":%llu,\"blk\":%d,\"B\":%d,\"nst\":%d,"
     "\"p\":%.12f,\"p2\":%.12f,\"s\":%.12f,\"s2\":%.12f,\"si\":%.12f,\"si2\":%.12f}\n",beta,Lx,Ly,Lt,mode,lam,(unsigned long long)seed,b,B,nst,sp/B,sp2/B,ss/B,ss2/B,si/B,si2/B); fclose(g);
   char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ck); FILE*h=fopen(tmp,"wb"); int hdr[6]={Lx,Ly,Lt,mode,B,b+1};
   fwrite(hdr,sizeof(int),6,h);fwrite(&lam,8,1,h);fwrite(s,8,4,h);fwrite(L,sizeof(double),12*(size_t)V,h);fclose(h);rename(tmp,ck); }
 return 0; }

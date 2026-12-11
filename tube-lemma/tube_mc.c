/* tube_mc.c -- 3D SU(2) Wilson, torus Lx x Ly x Lt (axes 0,1,2 = x,y,t), weight exp(beta sum_p c_p 1/2 tr U_p).   [numerico]
   Nested Monte Carlo for the "tube lemma":  r_B = E_0[ R_D(v) ],  R_D(v) = I_B(v)/I_0(v) = E_0[ exp(-2 beta sum_{p in S} u_p) | v ].
   Heat bath / overrelaxation / staple / improved stack estimator copied from center-twist/hb3d_twist.c (same conventions).
   Stack S: plaquettes of the (x,t) plane with base (x,t) = (0,0), all y (Ly plaquettes) = "mode 1" up to a translation.
   Tube D (set of INTERIOR links, the others are the boundary v, frozen in the inner chain); block = [x0,x0+w] x [t0,t0+w], x0=t0=-floor(w/2):
     variant 1 ("closed"): all links with both ends in the block (unwrapped), surface included          (needs w <= L-1)
     variant 2 ("open")  : links of the block that are NOT on its surface (at least one end strictly inside)   (needs 2 <= w <= L-1... w<=L ok)
     w >= min(Lx,Lt) with variant 1: every link is interior (R_D = r, check of the global value).
   Outer chain: full torus, lambda = +1.  Every nsep sweeps: freeze v, run the inner chain on the interior links through m Gauss-Legendre
   nodes lambda_i (from +1 down to -1; ntherm sweeps then nmeas measured sweeps per node, split in two halves A/B),
       F_D(v) = -log R_D(v) = beta * int_{-1}^{1} < S_stack >_{lambda, v} dlambda      (unbiased, linear in the measured means)
   then restore the configuration.  Also printed for the same configuration:
     x0  = 2 beta sum_S u_p                      (D = empty set: -log of the integrand itself)
     fd0 = -log R_{D0}, closed form, D0 = one link per stack plaquette (no shared plaquette): prod_y f(beta|K-|)/f(beta|K+|), f = I1(x)/x
     wl  = sum_y 1/2 tr W_y, W_y = holonomy around the block perimeter in layer y (0 if the block wraps)
   usage: tube_mc beta Lx Ly Lt w variant nbound nsep therm m ntherm nmeas seed out.txt
   build: gcc -O3 -march=native -o tube_mc tube_mc.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct { double a0,a1,a2,a3; } Q;
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static inline double U01(void){return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0);}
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
static int Lx,Ly,Lt,V; static double *L,*Lsave; static int *nb; static double *cf; static int *stk,nst; static int *intl,nint; static char *mask;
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
static inline double qn(Q S){return sqrt(S.a0*S.a0+S.a1*S.a1+S.a2*S.a2+S.a3*S.a3);}
static double draw_a0(double al){
 if(al<2.0){ for(;;){ double a=qrand().a0; if(U01()<=exp(al*(a-1)))return a; } }
 for(;;){ double c=cos(6.283185307179586*U01());
   double d=-(log(U01())+c*c*log(U01()))/al;
   double r4=U01(); if(r4*r4<=1-0.5*d && d<=2.0) return 1-d; } }
static void heatbath_link(int x,int mu,double beta){
 Q S=staple(x,mu); double k=qn(S);
 if(k<1e-12){LK(x,mu)=qrand();return;}
 Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
 double a0=draw_a0(beta*k); double r=sqrt(fmax(0,1-a0*a0));
 double x1=gauss(),x2=gauss(),x3=gauss(),n=r/sqrt(x1*x1+x2*x2+x3*x3);
 Q W={a0,x1*n,x2*n,x3*n}; LK(x,mu)=qm(W,qd(Vv)); }
static void or_link(int x,int mu){
 Q S=staple(x,mu); double k=qn(S);
 if(k<1e-12)return; Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
 Q Vd=qd(Vv); Q Ud=qd(LK(x,mu)); Q R=qm(qm(Vd,Ud),Vd);
 double n=1/qn(R); R.a0*=n;R.a1*=n;R.a2*=n;R.a3*=n; LK(x,mu)=R; }
static inline double plaqv(int x,int mu,int nu){ int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu];
  Q p=qm(qm(LK(x,mu),LK(xm,nu)),qm(qd(LK(xn,mu)),qd(LK(x,nu)))); return p.a0; }
static double stackobs(void){ double t=0; for(int i=0;i<nst;i++) t+=plaqv(stk[i],0,2); return t; }
static double besr(double al){ if(al<1e-8) return al/4; int M=40+(int)(2*al); double r=0; for(int nu=M;nu>=1;nu--) r=1.0/(2.0*(nu+1)/al+r); return r; }
static double logf1(double x){ /* log( I1(x)/x ), power series: I1(x)/x = 1/2 sum_k (x^2/4)^k/(k!(k+1)!) */
 double q=x*x/4,t=1,sum=1; for(int k=1;k<400;k++){ t*=q/(k*(double)(k+1)); sum+=t; if(t<1e-17*sum)break; } return log(0.5*sum); }
static double stackimp(double beta){ double t=0;
 for(int i=0;i<nst;i++){ int x=stk[i]; Q S=staple(x,0); double k=qn(S);
  int xm=nb[8*x], xn=nb[8*x+4];
  Q s1=qm(qm(LK(xm,2),qd(LK(xn,0))),qd(LK(x,2)));
  if(k<1e-12) continue; Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
  t+=besr(beta*k)*qm(qd(Vv),s1).a0; }
 return t; }
static void setlam(double lam){ for(int i=0;i<nst;i++) cf[3*stk[i]+1]=lam; }
static void renorm(void){ for(size_t i=0;i<(size_t)3*V;i++){Q*q=(Q*)(L+4*i);double n=1/qn(*q);q->a0*=n;q->a1*=n;q->a2*=n;q->a3*=n;} }
static void sweep(double beta){
 for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)heatbath_link(x,mu,beta);
 for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)or_link(x,mu);
 renorm(); }
static void isweep(double beta){
 for(int i=0;i<nint;i++)heatbath_link(intl[i]/3,intl[i]%3,beta);
 for(int i=0;i<nint;i++)or_link(intl[i]/3,intl[i]%3); }
static int site(int x,int y,int z){ x=((x%Lx)+Lx)%Lx; y=((y%Ly)+Ly)%Ly; z=((z%Lt)+Lt)%Lt; return (z*Ly+y)*Lx+x; }
static double fd0(double beta){ /* closed form: even y -> x-link (0,y,0) (bottom of the stack plaquette), odd y -> x-link (0,y,1) (top) */
 double t=0;
 for(int y=0;y<Ly;y++){ int x=site(0,y,(y&1)?1:0);
   setlam(1.0); double k0=qn(staple(x,0)); setlam(-1.0); double kB=qn(staple(x,0)); setlam(1.0);
   t+= logf1(beta*k0)-logf1(beta*kB); }
 return t; }
static void gl(int m,double*x,double*w){ for(int i=0;i<m;i++){ double z=cos(M_PI*(i+0.75)/(m+0.5)),pp=1;
  for(int it=0;it<100;it++){ double p1=1,p2=0; for(int j=1;j<=m;j++){double p3=p2;p2=p1;p1=((2*j-1)*z*p2-(j-1)*p3)/j;}
   pp=m*(z*p1-p2)/(z*z-1); double z1=z; z=z1-p1/pp; if(fabs(z-z1)<1e-15)break; }
  x[i]=z; w[i]=2/((1-z*z)*pp*pp); } }   /* x[0] close to +1, decreasing */
int main(int argc,char**argv){
 if(argc<15){fprintf(stderr,"usage: %s beta Lx Ly Lt w variant nbound nsep therm m ntherm nmeas seed out\n",argv[0]);return 2;}
 double beta=atof(argv[1]); Lx=atoi(argv[2]); Ly=atoi(argv[3]); Lt=atoi(argv[4]); int w=atoi(argv[5]),var=atoi(argv[6]),nbound=atoi(argv[7]),nsep=atoi(argv[8]),
  therm=atoi(argv[9]),m=atoi(argv[10]),ntherm=atoi(argv[11]),nmeas=atoi(argv[12]); uint64_t seed=strtoull(argv[13],0,10); const char*out=argv[14];
 V=Lx*Ly*Lt; L=malloc(sizeof(double)*12*(size_t)V); Lsave=malloc(sizeof(double)*12*(size_t)V); nb=malloc(sizeof(int)*8*(size_t)V); cf=malloc(sizeof(double)*3*(size_t)V);
 stk=malloc(sizeof(int)*Ly); intl=malloc(sizeof(int)*3*V); mask=calloc(3*V,1); nst=0; nint=0;
 int dim[3]={Lx,Ly,Lt};
 for(int z=0;z<Lt;z++)for(int y=0;y<Ly;y++)for(int x=0;x<Lx;x++){int i=(z*Ly+y)*Lx+x,c[3]={x,y,z};
  for(int mu=0;mu<3;mu++){int d[3]={c[0],c[1],c[2]};d[mu]=(c[mu]+1)%dim[mu];nb[8*i+2*mu]=(d[2]*Ly+d[1])*Lx+d[0];d[mu]=(c[mu]+dim[mu]-1)%dim[mu];nb[8*i+2*mu+1]=(d[2]*Ly+d[1])*Lx+d[0];}
  cf[3*i]=cf[3*i+1]=cf[3*i+2]=1.0; }
 for(int y=0;y<Ly;y++) stk[nst++]=site(0,y,0);
 int Lmin=Lx<Lt?Lx:Lt, full=(var==1 && w>=Lmin), x0=-(w/2);
 if(full){ for(int i=0;i<3*V;i++) mask[i]=1; }
 else for(int y=0;y<Ly;y++){
   int lo=(var==1)?0:1, hi=(var==1)?w:w-1;      /* range of the transverse coordinate for which a link along the other axis is interior */
   for(int a=0;a<w;a++) for(int b=lo;b<=hi;b++){ mask[3*site(x0+a,y,x0+b)+0]=1; mask[3*site(x0+b,y,x0+a)+2]=1; }
   for(int a=lo;a<=hi;a++) for(int b=lo;b<=hi;b++) mask[3*site(x0+a,y,x0+b)+1]=1; }
 for(int i=0;i<3*V;i++) if(mask[i]) intl[nint++]=i;
 double *gx=malloc(8*m),*gw=malloc(8*m); gl(m,gx,gw);
 seedrng(seed*1000003ULL+(uint64_t)Lx);
 for(size_t i=0;i<(size_t)3*V;i++){Q q=qrand();memcpy(L+4*i,&q,sizeof q);}
 for(int t=0;t<therm;t++)sweep(beta);
 FILE*g=fopen(out,"a"); fprintf(g,"# beta=%.6f L=%d,%d,%d w=%d var=%d nint=%d nlinks=%d m=%d ntherm=%d nmeas=%d nsep=%d seed=%llu\n# FA FB x0 fd0 wl\n",beta,Lx,Ly,Lt,w,var,nint,3*V,m,ntherm,nmeas,nsep,(unsigned long long)seed); fclose(g);
 int h=nmeas/2;
 for(int b=0;b<nbound;b++){
   for(int t=0;t<nsep;t++)sweep(beta);
   double x0v=2*beta*stackobs(), f0=fd0(beta), wl=0;
   if(!full && w<Lmin) for(int y=0;y<Ly;y++){ Q p={1,0,0,0};
     for(int a=0;a<w;a++) p=qm(p,LK(site(x0+a,y,x0),0));
     for(int a=0;a<w;a++) p=qm(p,LK(site(x0+w,y,x0+a),2));
     for(int a=w-1;a>=0;a--) p=qm(p,qd(LK(site(x0+a,y,x0+w),0)));
     for(int a=w-1;a>=0;a--) p=qm(p,qd(LK(site(x0,y,x0+a),2)));
     wl+=p.a0; }
   memcpy(Lsave,L,sizeof(double)*12*(size_t)V);
   double FA=0,FB=0;
   for(int i=0;i<m;i++){ setlam(gx[i]);
     for(int t=0;t<ntherm;t++) isweep(beta);
     double sa=0,sb=0;
     for(int t=0;t<2*h;t++){ isweep(beta); double q=stackimp(beta); if(t<h)sa+=q; else sb+=q; }
     FA+=beta*gw[i]*sa/h; FB+=beta*gw[i]*sb/h; }
   setlam(1.0); memcpy(L,Lsave,sizeof(double)*12*(size_t)V);
   g=fopen(out,"a"); fprintf(g,"%.8f %.8f %.6f %.6f %.6f\n",FA,FB,x0v,f0,wl); fclose(g); }
 return 0; }

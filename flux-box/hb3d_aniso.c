/* hb3d_aniso.c -- 3D SU(2) Wilson lattice on an anisotropic periodic torus Lx x Ly x Lt (extension of delta-map/hb3d.c:
   same heat bath (Kennedy-Pendleton / rejection) + overrelaxation, same plaquette convention U*staple, same RNG).
   Direction 0 = x, 1 = y (the two "spatial" directions of the slice S = Lx x Ly), 2 = t (transfer direction, length Lt).
   Weight exp(beta * sum_p 1/2 tr U_p).  With Lx=Ly=Lt=N, same seed and therm it reproduces hb3d exactly (plaquette means).
   usage: hb3d_aniso beta Lx Ly Lt seed nblocks B therm nor k out.jsonl ckpt.bin [levels=0,2,4] [alpha=0.5]
     B  = sweeps per block (one JSON line per block);  k = measure every k sweeps (k=0: plaquette only, no correlators; B%k==0 needed)
     levels = cumulative numbers of APE steps (spatial links only, on a COPY of the links) at which the operators are evaluated
   Per block (JSON): p, p2 (total plaquette mean over all sweeps and its square mean), po=[xy,xt,yt] per-orientation means (all sweeps),
     and, if k>0, for each class cl in {G (0++: sum of xy plaquettes per slice), Fx (Polyakov-x summed over y), Fy (Polyakov-y summed over x)}
     m[a] = mean over measurements and slices of the operator at level a;  C[a<=b][tau], tau=0..Lt/2 : block mean over measurements of
     (1/Lt) sum_t (A_a(t)A_b(t+tau)+A_b(t)A_a(t+tau))/2   (cyclic in t).  Connected correlator = C - m_a m_b (done in analyze_flux.py).
   Operators use 1/2 tr (=a0) of the (smeared) link products; not normalised by the volume of the slice.
   Restart: if ckpt.bin exists the run continues from the saved links+RNG (run_flux.py truncates the jsonl to the ckpt block count).
   Build: gcc -O3 -march=native -o hb3d_aniso hb3d_aniso.c -lm        [numerico] */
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
static int Lx,Ly,Lt,V; static double *L; static int *nb; /* nb[8*x + 2*mu+{0:+,1:-}] */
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
 if(k<1e-12)return;
 Q Vv={S.a0/k,S.a1/k,S.a2/k,S.a3/k};
 Q Vd=qd(Vv); Q Ud=qd(LK(x,mu)); Q R=qm(qm(Vd,Ud),Vd);
 double n=1/sqrt(R.a0*R.a0+R.a1*R.a1+R.a2*R.a2+R.a3*R.a3); R.a0*=n;R.a1*=n;R.a2*=n;R.a3*=n; LK(x,mu)=R; }
static void plaq3(double*po){ po[0]=po[1]=po[2]=0; /* sums of 1/2 tr over the plaquettes of orientation (0,1),(0,2),(1,2) */
 for(int x=0;x<V;x++){ int o=0; for(int mu=0;mu<3;mu++) for(int nu=mu+1;nu<3;nu++,o++){
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu];
  Q p=qm(qm(LK(x,mu),LK(xm,nu)),qm(qd(LK(xn,mu)),qd(LK(x,nu)))); po[o]+=p.a0; } } }
static void sweep(double beta,int nor){
 for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)heatbath_link(x,mu,beta);
 for(int r=0;r<nor;r++)for(int x=0;x<V;x++)for(int mu=0;mu<3;mu++)or_link(x,mu);
 for(size_t i=0;i<(size_t)3*V;i++){Q*q=(Q*)(L+4*i);double n=1/sqrt(q->a0*q->a0+q->a1*q->a1+q->a2*q->a2+q->a3*q->a3);q->a0*=n;q->a1*=n;q->a2*=n;q->a3*=n;}}

/* ---- measurements on a copy of the spatial links (mu=0,1), APE smearing inside each time slice ---- */
static Q *SL, *ST;   /* smeared links, 2 per site; ST = scratch */
#define SK(A,x,mu) ((A)[2*(size_t)(x)+(mu)])
static void ape_step(double alpha){
 for(int x=0;x<V;x++)for(int mu=0;mu<2;mu++){ int nu=1-mu;
  int xm=nb[8*x+2*mu], xn=nb[8*x+2*nu], xN=nb[8*x+2*nu+1], xmN=nb[8*xm+2*nu+1];
  Q s1=qm(qm(SK(SL,xm,nu),qd(SK(SL,xn,mu))),qd(SK(SL,x,nu)));
  Q s2=qm(qm(qd(SK(SL,xmN,nu)),qd(SK(SL,xN,mu))),SK(SL,xN,nu));
  Q S=qd(qadd(s1,s2)),U=SK(SL,x,mu),R={U.a0+alpha*S.a0,U.a1+alpha*S.a1,U.a2+alpha*S.a2,U.a3+alpha*S.a3};
  double n=1/sqrt(R.a0*R.a0+R.a1*R.a1+R.a2*R.a2+R.a3*R.a3); R.a0*=n;R.a1*=n;R.a2*=n;R.a3*=n; SK(ST,x,mu)=R; }
 Q*t=SL;SL=ST;ST=t; }
static int idx(int x,int y,int t){return (t*Ly+y)*Lx+x;}
/* operators at the current smearing level: G[t], Fx[t], Fy[t] */
static void operators(double*G,double*Fx,double*Fy){
 for(int t=0;t<Lt;t++){ double g=0,fx=0,fy=0;
  for(int y=0;y<Ly;y++)for(int x=0;x<Lx;x++){ int i=idx(x,y,t),xm=nb[8*i],xn=nb[8*i+2];
   Q p=qm(qm(SK(SL,i,0),SK(SL,xm,1)),qm(qd(SK(SL,xn,0)),qd(SK(SL,i,1)))); g+=p.a0; }
  for(int y=0;y<Ly;y++){ Q P=SK(SL,idx(0,y,t),0); for(int x=1;x<Lx;x++)P=qm(P,SK(SL,idx(x,y,t),0)); fx+=P.a0; }
  for(int x=0;x<Lx;x++){ Q P=SK(SL,idx(x,0,t),1); for(int y=1;y<Ly;y++)P=qm(P,SK(SL,idx(x,y,t),1)); fy+=P.a0; }
  G[t]=g;Fx[t]=fx;Fy[t]=fy; } }
#define MAXLEV 8
static int nlev=1, steps[MAXLEV]={0}; static double alpha=0.5;
static int nT,npair;                     /* tau = 0..Lt/2 -> nT = Lt/2+1 */
static double *accC[3], *accM[3];               /* accC[cl][pair*nT+tau], accM[cl][a] */
static int nmeas_blk=0;
static void measure(void){
 double *A[3][MAXLEV]; for(int c=0;c<3;c++)for(int a=0;a<nlev;a++)A[c][a]=malloc(sizeof(double)*Lt);

 for(int x=0;x<V;x++)for(int mu=0;mu<2;mu++)SK(SL,x,mu)=LK(x,mu);
 int done=0;
 for(int a=0;a<nlev;a++){ for(;done<steps[a];done++)ape_step(alpha); operators(A[0][a],A[1][a],A[2][a]); }
 for(int c=0;c<3;c++){ int pr=0;
  for(int a=0;a<nlev;a++){ double m=0; for(int t=0;t<Lt;t++)m+=A[c][a][t]; accM[c][a]+=m/Lt;
   for(int b=a;b<nlev;b++,pr++) for(int tau=0;tau<nT;tau++){ double s=0;
    for(int t=0;t<Lt;t++){int t2=(t+tau)%Lt; s+=0.5*(A[c][a][t]*A[c][b][t2]+A[c][b][t]*A[c][a][t2]);}
    accC[c][pr*nT+tau]+=s/Lt; } } }
 for(int c=0;c<3;c++)for(int a=0;a<nlev;a++)free(A[c][a]);
 nmeas_blk++; }
static void dump_class(FILE*g,const char*nm,int c){
 fprintf(g,",\"%s\":{\"m\":[",nm); for(int a=0;a<nlev;a++)fprintf(g,"%s%.10g",a?",":"",accM[c][a]/nmeas_blk);
 fprintf(g,"],\"C\":["); for(int pr=0;pr<npair;pr++){fprintf(g,"%s[",pr?",":"");for(int t=0;t<nT;t++)fprintf(g,"%s%.10g",t?",":"",accC[c][pr*nT+t]/nmeas_blk);fprintf(g,"]");}
 fprintf(g,"]}"); }
int main(int argc,char**argv){
 if(argc<13){fprintf(stderr,"usage: %s beta Lx Ly Lt seed nblocks B therm nor k out.jsonl ckpt.bin [levels=0,2,4] [alpha=0.5]\n",argv[0]);return 2;}
 double beta=atof(argv[1]); Lx=atoi(argv[2]);Ly=atoi(argv[3]);Lt=atoi(argv[4]); uint64_t seed=strtoull(argv[5],0,10);
 int nblocks=atoi(argv[6]),B=atoi(argv[7]),therm=atoi(argv[8]),nor=atoi(argv[9]),kk=atoi(argv[10]);
 const char*out=argv[11],*ck=argv[12];
 if(argc>13){ char*s=strdup(argv[13]); nlev=0; for(char*p=strtok(s,",");p&&nlev<MAXLEV;p=strtok(0,","))steps[nlev++]=atoi(p); }
 if(argc>14)alpha=atof(argv[14]);
 if(kk>0&&B%kk){fprintf(stderr,"B must be a multiple of k\n");return 2;}
 V=Lx*Ly*Lt; L=malloc(sizeof(double)*12*(size_t)V); nb=malloc(sizeof(int)*8*(size_t)V);
 SL=malloc(sizeof(Q)*2*(size_t)V); ST=malloc(sizeof(Q)*2*(size_t)V);
 nT=Lt/2+1; npair=nlev*(nlev+1)/2;
 for(int c=0;c<3;c++){accC[c]=calloc((size_t)npair*nT,sizeof(double));accM[c]=calloc(nlev,sizeof(double));}
 int D[3]={Lx,Ly,Lt};
 for(int z=0;z<Lt;z++)for(int y=0;y<Ly;y++)for(int x=0;x<Lx;x++){int i=idx(x,y,z),c[3]={x,y,z};
  for(int mu=0;mu<3;mu++){int d[3]={c[0],c[1],c[2]};d[mu]=(c[mu]+1)%D[mu];nb[8*i+2*mu]=idx(d[0],d[1],d[2]);d[mu]=(c[mu]+D[mu]-1)%D[mu];nb[8*i+2*mu+1]=idx(d[0],d[1],d[2]);}}
 int done=-1; FILE*f=fopen(ck,"rb");
 if(f){ int hdr[5]; if(fread(hdr,sizeof(int),5,f)==5&&hdr[0]==Lx&&hdr[1]==Ly&&hdr[2]==Lt&&hdr[3]==B&&fread(s,8,4,f)==4&&fread(L,sizeof(double),12*(size_t)V,f)==(size_t)12*V) done=hdr[4]; fclose(f);}
 if(done<0){ done=0; seedrng(seed*1000003ULL+(uint64_t)Lx);
   for(size_t i=0;i<(size_t)3*V;i++){Q q=qrand();memcpy(L+4*i,&q,sizeof q);}
   for(int t=0;t<therm;t++)sweep(beta,nor); }
 for(int b=done;b<nblocks;b++){ double sp=0,sp2=0,spo[3]={0,0,0};
   nmeas_blk=0; for(int c=0;c<3;c++){memset(accC[c],0,sizeof(double)*npair*nT);memset(accM[c],0,sizeof(double)*nlev);}
   for(int t=0;t<B;t++){sweep(beta,nor);double po[3];plaq3(po);double p=(po[0]+po[1]+po[2])/(3.0*V);sp+=p;sp2+=p*p;for(int o=0;o<3;o++)spo[o]+=po[o]/V;
     if(kk>0&&(t+1)%kk==0)measure(); }
   FILE*g=fopen(out,"a"); fprintf(g,"{\"beta\":%.6f,\"Lx\":%d,\"Ly\":%d,\"Lt\":%d,\"seed\":%llu,\"blk\":%d,\"B\":%d,\"k\":%d,\"nm\":%d,\"p\":%.12f,\"p2\":%.12f,\"po\":[%.12f,%.12f,%.12f]",
     beta,Lx,Ly,Lt,(unsigned long long)seed,b,B,kk,nmeas_blk,sp/B,sp2/B,spo[0]/B,spo[1]/B,spo[2]/B);
   if(kk>0){ fprintf(g,",\"lev\":["); for(int a=0;a<nlev;a++)fprintf(g,"%s%d",a?",":"",steps[a]); fprintf(g,"],\"alpha\":%.4f",alpha);
     dump_class(g,"G",0);dump_class(g,"Fx",1);dump_class(g,"Fy",2); }
   fprintf(g,"}\n"); fclose(g);
   char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ck); FILE*h=fopen(tmp,"wb"); int hdr[5]={Lx,Ly,Lt,B,b+1};
   fwrite(hdr,sizeof(int),5,h);fwrite(s,8,4,h);fwrite(L,sizeof(double),12*(size_t)V,h);fclose(h);rename(tmp,ck); }
 return 0; }

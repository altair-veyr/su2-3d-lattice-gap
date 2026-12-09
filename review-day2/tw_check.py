#!/usr/bin/env python3
"""Verifica indipendente (referee, giorno 2) dell'identita' twist<->traccia per sottogruppi finiti di SU(2):
Z[z] = Tr( S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i} ) , z con 1,2,3 componenti, tori minuscoli, gruppi Q8, 2T, 2I.
Definizioni (mie, scritte dalla derivazione): twist z_a = colonna di placchette di normale a in una posizione trasversa
fissata, per tutti gli x_a. T_m = W_m^{1/2} M W_m^{1/2}; M(U',U)=media_V prod_link h(V_x U V_{x+a}^-1 U'^-1);
S_k ribalta (U_k -> -U_k) i link k con x_k=k0 (tutti gli x_j), nel nucleo (S T)(U',U)=T(S U',U).
Brute force: somma su tutte le configurazioni (nessuna fissazione di gauge). h(q)=exp(beta(Re q-1))."""
import itertools, sys, numpy as np
sys.dont_write_bytecode=True
def quat_mul(x,y):
    a,b,c,d=x; e,f,g,h=y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
def make_group(name):
    s=[]
    if name=="Q8":
        for sg in (1,-1):
            s += [(sg,0,0,0),(0,sg,0,0),(0,0,sg,0),(0,0,0,sg)]
    else:
        gens=[(0.5,0.5,0.5,0.5),(0,1,0,0)] if name=="2T" else None
        if name=="2I":
            p=(1+5**.5)/2
            gens=[(0.5,0.5,0.5,0.5),(0,1,0,0),(p/2,1/(2*p),0.5,0)] # (phi,1/phi,1)/2 con parte reale p/2
        els=[(1.,0,0,0)]
        key=lambda q: tuple(round(v,6)+0.0 for v in q)
        seen={key(els[0])}; fr=list(els)
        while fr:
            nf=[]
            for q in fr:
                for gq in gens:
                    r=quat_mul(q,gq)
                    if key(r) not in seen: seen.add(key(r)); els.append(r); nf.append(r)
            fr=nf
        s=els
    g=len(s); idx={tuple(round(v,6)+0.0 for v in q):i for i,q in enumerate(s)}
    look=lambda q: idx[tuple(round(v,6)+0.0 for v in q)]
    mul=np.array([[look(quat_mul(x,y)) for y in s] for x in s],dtype=np.int32)
    inv=np.array([look((x[0],-x[1],-x[2],-x[3])) for x in s],dtype=np.int32)
    neg=np.array([look(tuple(-v for v in x)) for x in s],dtype=np.int32)
    re=np.array([x[0] for x in s])
    return dict(g=g,mul=mul,inv=inv,neg=neg,re=re,name=name)

class Torus:
    def __init__(s,N): s.N=N; s.sites=list(itertools.product(*[range(n) for n in N]))
    def sid(s,x): return ((x[0]%s.N[0])*s.N[1]+(x[1]%s.N[1]))*s.N[2]+(x[2]%s.N[2])
    def link(s,x,a): return 3*s.sid(x)+a
    def plaqs(s):
        out=[]
        for x in s.sites:
            for mu in range(3):
                for nu in range(mu+1,3):
                    xm=list(x); xm[mu]+=1; xn=list(x); xn[nu]+=1
                    out.append((x,mu,nu,(s.link(x,mu),s.link(xm,nu),s.link(xn,mu),s.link(x,nu))))
        return out

def twist_signs(T,z,pos):
    """segno per placchetta: colonna di normale a (piano (mu,nu), a=3-mu-nu) a posizione trasversa pos[a]=(p_mu,p_nu), tutti gli x_a."""
    sg={}
    for (x,mu,nu,ls) in T.plaqs():
        a=3-mu-nu; s=1
        if z[a] and x[mu]%T.N[mu]==pos[a][0]%T.N[mu] and x[nu]%T.N[nu]==pos[a][1]%T.N[nu]: s=-1
        sg[(x,mu,nu)]=s
    return sg

def brute(T,G,beta,z,pos):
    g,mul,inv,re=G['g'],G['mul'],G['inv'],G['re']
    P=T.plaqs(); sg=twist_signs(T,z,pos); E=3*len(T.sites)
    # ordina: primi k link in python, resto vettorizzato
    k=max(0,E-4)
    rest=E-k; n=g**rest
    ii=np.arange(n); dig=[]; t=ii.copy()
    for _ in range(rest): dig.append((t%g).astype(np.int32)); t//=g
    tot=0.0
    for head in itertools.product(range(g),repeat=k):
        lk=[np.full(n,h,dtype=np.int32) for h in head]+dig
        e=np.zeros(n)
        for (x,mu,nu,(l0,l1,l2,l3)) in P:
            p=mul[lk[l0],lk[l1]]; p=mul[p,inv[lk[l2]]]; p=mul[p,inv[lk[l3]]]
            e+=sg[(x,mu,nu)]*re[p]-1.0
        tot+=np.exp(beta*e).sum()
    return tot/g**E

_CACHE={}
def _build(T,G,beta,L,lid,E,n,nj,nk,k0,j0,pj,pk):
    g,mul,inv,neg,re=G['g'],G['mul'],G['inv'],G['neg'],G['re']
    sitej=lambda xj,xk:(xj%nj)*nk+(xk%nk)
    # M
    h=lambda q: np.exp(beta*(re[q]-1))
    uu,vv=np.meshgrid(np.arange(g),np.arange(g),indexing='ij')
    nsite=nj*nk; M=np.zeros((n,n))
    for V in itertools.product(range(g),repeat=nsite):
        mats=[]
        for (xj,xk,d) in L:
            x0=sitej(xj,xk); x1=sitej(xj+1,xk) if d==0 else sitej(xj,xk+1)
            q=mul[mul[mul[V[x0],uu],inv[V[x1]]],inv[vv]]   # V_x U V_{x+a}^-1 U'^-1 ; righe u(U), colonne v(U')
            mats.append(h(q))
        A=mats[0]
        for B in mats[1:]: A=np.kron(A,B)
        M+=A.T   # M[U',U]: righe U' colonne U
    M/=g**nsite
    digits=np.array(list(itertools.product(range(g),repeat=E)),dtype=np.int32)
    def logW(tw):
        s=np.zeros(n)
        for xj in range(nj):
            for xk in range(nk):
                l0=lid[(xj,xk,0)]; l1=lid[((xj+1)%nj,xk,1)]; l2=lid[(xj,(xk+1)%nk,0)]; l3=lid[(xj,xk,1)]
                p=mul[mul[mul[digits[:,l0],digits[:,l1]],inv[digits[:,l2]]],inv[digits[:,l3]]]
                sgn=-1 if (tw and xj==pj and xk==pk) else 1
                s+=sgn*re[p]-1.0
        return s
    Tm={}
    for tw in (0,1):
        wh=np.exp(0.5*beta*logW(tw)); Tm[tw]=wh[:,None]*M*wh[None,:]/g**E   # operatore su L2 normalizzato: kernel/ g^E
    def perm(flip):   # S: (S f)(U)=f(SU) ; SU = U con link flip moltiplicati per -1
        dig=digits.copy()
        for (xj,xk,d),l in lid.items():
            if flip(xj,xk,d): dig[:,l]=neg[dig[:,l]]
        code=np.zeros(n,dtype=np.int64)
        for l in range(E): code=code*g+dig[:,l]
        return code
    # S_k: link direzione k (d=1) con x_k=k0 ; S_j: link direzione j (d=0) con x_j=j0
    pk_=perm(lambda xj,xk,d: d==1 and xk==k0); pj_=perm(lambda xj,xk,d: d==0 and xj==j0)
    return Tm,pk_,pj_

def trace_formula(T,G,beta,z,pos,i,want_T=False):
    """Z[z]=Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}), j<k altri assi. Il twist in z_j (piano (i,k)) e' nella
    posizione x_k=pos[j][1 or 0], z_k nella posizione x_j=...; le posizioni sono quelle di pos (coerenti con S)."""
    g,mul,inv,neg,re=G['g'],G['mul'],G['inv'],G['neg'],G['re']
    j,k=[a for a in range(3) if a!=i]; nj,nk,ni=T.N[j],T.N[k],T.N[i]
    # posizione della colonna z_j: piano normale a j = (i,k) [ordine (min,max)]: coordinata x_k della colonna
    def coord(a,ax):  # posizione trasversa della colonna a lungo l'asse ax (ax != a)
        pl=[m for m in range(3) if m!=a]; return pos[a][pl.index(ax)]
    k0=coord(j,k)%nk; j0=coord(k,j)%nj
    # twist spaziale z_i: piano (j,k) in posizione (pos[i]) 
    pj,pk=pos[i][0]%nj if i<j else None, None
    pl=[m for m in range(3) if m!=i]; pj=pos[i][pl.index(j)]%nj; pk=pos[i][pl.index(k)]%nk
    # link della fetta: (xj,xk,d) d=0 -> direzione j, d=1 -> direzione k
    L=[]; lid={}
    for xj in range(nj):
        for xk in range(nk):
            for d in (0,1): lid[(xj,xk,d)]=len(L); L.append((xj,xk,d))
    E=len(L); n=g**E
    if n>20000: raise MemoryError
    key=(G['name'],T.N,i,beta,k0,j0,pj,pk)
    if key in _CACHE:
        Tm,pk_,pj_=_CACHE[key]
    else:
        Tm,pk_,pj_=_build(T,G,beta,L,lid,E,n,nj,nk,k0,j0,pj,pk)
        _CACHE.clear(); _CACHE[key]=(Tm,pk_,pj_)
    ident=np.arange(n)
    # (S f)(U)=f(SU): indice di SU = perm[U]; operatore S matrice: S[U, SU]=1. (S T)[U',U]=T[SU',U]
    code=ident
    if z[j]: code=pk_[code]      # S_k^{z_j}
    if z[k]: code=pj_[code]      # S_j^{z_k}
    T=Tm[z[i]]
    if ni==1:
        Zt=T[code,np.arange(len(code))].sum()
    else:
        ST=T[code,:]
        Zt=np.trace(ST @ np.linalg.matrix_power(T,ni-1))
    if want_T: return Zt,Tm,(pk_,pj_)
    return Zt
if __name__=="__main__":
    pass

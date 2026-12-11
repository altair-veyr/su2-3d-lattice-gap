# Enumerate Z2 2-cycles A (sets of plaquettes, every link in an even number of A-plaquettes) on the periodic 2x4x2 torus,
# classified by size and by stack parity (mode 1: x-t stack, Ly plaq.; mode 2: y-t stack, Lx plaq.). Exact (integers).
import itertools, json, sys
Lx,Ly,Lt = 2,4,2; dim=(Lx,Ly,Lt)
def idx(c): return (c[2]*Ly+c[1])*Lx+c[0]
def sh(c,mu,s=1):
    d=list(c); d[mu]=(d[mu]+s)%dim[mu]; return tuple(d)
sites=[(x,y,t) for t in range(Lt) for y in range(Ly) for x in range(Lx)]
planes=[(0,1),(0,2),(1,2)]
plaq=[];  # (site, plane index)
for s in sites:
    for P in range(3): plaq.append((s,P))
def links_of(s,P):
    mu,nu=planes[P]
    return [(s,mu),(sh(s,mu),nu),(sh(s,nu),mu),(s,nu)]
lid={}
for s in sites:
    for mu in range(3): lid[(s,mu)]=len(lid)
col=[]   # for each plaquette bitmask over links (mod 2, multiplicity counted)
for (s,P) in plaq:
    m=0
    for l in links_of(s,P): m^=1<<lid[l]
    col.append(m)
# nullspace of incidence over GF(2): find A (bitmask over 48 plaquettes) with XOR of col[p]=0
n=len(plaq); rows=[(col[p],1<<p) for p in range(n)]
basis=[]; piv={}
for v,tag in rows:
    while v:
        h=v.bit_length()-1
        if h in piv: pv,pt=piv[h]; v^=pv; tag^=pt
        else: piv[h]=(v,tag); break
    if v==0: basis.append(tag)
print("plaquettes",n,"links",len(lid),"cycle space dim",len(basis))
S1=0;S2=0
for i,(s,P) in enumerate(plaq):
    if P==1 and s[0]==Lx-1 and s[2]==Lt-1: S1|=1<<i
    if P==2 and s[1]==Ly-1 and s[2]==Lt-1: S2|=1<<i
print("stack sizes",bin(S1).count("1"),bin(S2).count("1"))
# enumerate all 2^dim combos (Gray code)
from collections import Counter
cnt=Counter()   # (size, par1, par2) -> count
A=0
N=1<<len(basis)
for g in range(N):
    if g:
        A^=basis[(g&-g).bit_length()-1]
    cnt[(bin(A).count("1"),bin(A&S1).count("1")&1,bin(A&S2).count("1")&1)]+=1
tot=sum(cnt.values()); print("total",tot)
json.dump({f"{k[0]},{k[1]},{k[2]}":v for k,v in cnt.items()},open("cycle_counts.json","w"))
for k in sorted(cnt)[:14]: print(k,cnt[k])

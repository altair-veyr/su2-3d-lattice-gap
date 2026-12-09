import sys, itertools, random, numpy as np, time
sys.dont_write_bytecode=True
from tw_check import *
def pos_for(T,i,rng):
    """posizioni delle colonne coerenti con la formula di traccia in direzione tempo i."""
    j,k=[a for a in range(3) if a!=i]; N=T.N
    pos={}
    k0=rng.randrange(N[k]); j0=rng.randrange(N[j])
    # z_j: piano (i,k) ordinato per asse crescente
    def mk(a,vals):  # vals: dict asse->coord
        pl=[m for m in range(3) if m!=a]; return tuple(vals[m] for m in pl)
    pos[j]=mk(j,{i:N[i]-1,k:k0}); pos[k]=mk(k,{i:N[i]-1,j:j0}); pos[i]=mk(i,{j:rng.randrange(N[j]),k:rng.randrange(N[k])})
    return pos
def run(gname,N,beta,dirs,seed=1):
    G=make_group(gname); T=Torus(N); rng=random.Random(seed)
    print(f"== {gname} (|G|={G['g']}) toro {N} beta={beta}", flush=True)
    zs=list(itertools.product((0,1),repeat=3))
    t0=time.time()
    # brute con posizioni 'canoniche' diverse per ogni direzione: confronto fra posizioni = indipendenza dalla posizione
    brutes={}
    for i in dirs:
        pos=pos_for(T,i,rng); brutes[i]={z:brute(T,G,beta,z,pos) for z in zs}
    print(f"   brute fatti ({time.time()-t0:.0f}s)",flush=True)
    base=brutes[dirs[0]]
    for i in dirs[1:]:
        print("   indip. dalla posizione: max rel |brute_i-brute_0| =",max(abs(brutes[i][z]/base[z]-1) for z in zs))
    for i in dirs:
        try:
            pos=pos_for(T,i,random.Random(seed))
            # ricalcolo coerente (stesso seed => stesse pos del brute i)
            rng2=random.Random(seed); 
            for ii in dirs:
                p=pos_for(T,ii,rng2)
                if ii==i: pos=p; break
            err=0
            Zt={z:trace_formula(T,G,beta,z,pos,i) for z in zs}
            err=max(abs(Zt[z]/brutes[i][z]-1) for z in zs)
            print(f"   dir tempo {i}: max rel err traccia/brute (8 twist) = {err:.2e}  [Z0={Zt[(0,0,0)]:.6e}]",flush=True)
        except MemoryError:
            print(f"   dir tempo {i}: fetta troppo grande, saltata")
    Z0=base[(0,0,0)]
    print("   Z[z]/Z:",{z:round(base[z]/Z0,6) for z in zs})
    print("   max_z Z[z]/Z =",max(base[z]/Z0 for z in zs if z!=(0,0,0))," min =",min(base[z]/Z0 for z in zs))
    # Zhat[f]
    Zh={f:sum((-1)**(sum(a*b for a,b in zip(f,z)))*base[z] for z in zs)/8/Z0 for f in zs}
    print("   Zhat[f]/Z:",{f:round(v,6) for f,v in Zh.items()})
if __name__=="__main__":
    which=sys.argv[1]
    if which=="Q8a": run("Q8",(1,1,2),0.9,[0,1,2])
    if which=="Q8b": run("Q8",(2,1,2),0.9,[0,2])   # 8^9 troppo grande? vedi sotto
    if which=="2T": run("2T",(1,1,2),1.5,[2])
    if which=="2I": run("2I",(1,1,1),1.5,[0,1,2])
    if which=="Q8c": run("Q8",(1,1,3),1.5,[2])

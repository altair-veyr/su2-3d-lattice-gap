"""collect_near2.py: cells of [1.986, 2.000] with new nodes (coordinates in ten-thousandths), threshold of the L=6 tube test.
Reuses edge(), show(), read() of collect.py UNCHANGED (import), so the bounds on the cell edges are computed by exactly the same
code as in the certified SUMMARY_final2; only the node data location and the node list/units differ.
Usage (from the repository root, with -B, no -O):  python -B cells-to-2/collect_near2.py cells-to-2/out_near2 [LIMIT]
Node 19860 (1.986) is read from the certified out/1986 (read-only), node 20000 from the archive (as collect.py), new nodes from OUT.
Directed rounding as in collect.py; [C] under the same hypotheses as collect.py; [S] the design in README is a scenario, only this output certifies."""
from collect import *     # HERE,S,Q,sys,json,Path,fb,Torus,c0,log_up,log_dn,up,dn,ceil,floor,read,edge,show
import collect as C0
nodes=[19860,19945,19990,20000]
limit=Q('0.055202157913')     # test L=6: seed x <= 0.055202157913 (tension-to-2/README.md)
def H2(out,i):
    b=Q(i,10000)
    if i==20000:
        s=read(S/'out_beta2/ref.json',b); ray=read(S/'ray6.json',b)
    else:
        folder=(HERE/'out'/'1986') if i==19860 else out/str(i)
        assert (folder/'complete').is_file()
        s=read(folder/'ref.json',b); ray=read(folder/'ray6.json',b)
        assert (s['P'],s['R'],s['N'],s['states'],ray['degree'])==(8,16,11,142177,6)
    assert ray['L']==6 and ray['mu_lo']>0
    z=[Q(s[m]['Z_hi']) for m in '01']
    assert min(z)>0
    h=sum(x*x for x in z)/2
    return h,2*log_up(h)-6*log_dn(Q(ray['mu_lo']))
def collect2(out,lim=limit):
    data={}
    for i in nodes:
        try:
            data[i]=H2(out,i)
            print('node',i,'beta =',float(Q(i,10000)),'e3 <=',show(data[i][1]))
        except (FileNotFoundError,AssertionError) as err:
            print('missing/invalid',i,err)
    good=True
    for i,j in zip(nodes,nodes[1:]):
        if not {i,j}<=data.keys():
            print('OPEN',i,j,'(node data missing)'); good=False; continue
        c=Q(i+j,20000)
        try:
            mid=read(out/str(i)/'mid.json',c)
            assert mid['L']==6 and mid['degree']==6
        except (FileNotFoundError,AssertionError) as err:
            print('OPEN',i,j,'(centre missing/invalid)',err); good=False; continue
        a,b=[C0.edge(data[k][0],Q(k,10000),c,mid) for k in (i,j)]
        e=max(a,b); ok=e<=lim
        print('PASS' if ok else 'FAIL',i,j,'width',float(Q(j-i,10000)),'edges <=',show(a),show(b),'margin >=',show(lim-e,floor),'(vs',str(lim)+')')
        good&=ok
    print('NEAR2 COVERED (all sub-cells of [1.986,2.000] have both edges <= %s)'%lim if good else 'NEAR2 INCOMPLETE/FAIL')
    return good
if __name__=='__main__':
    sys.exit(int(not collect2(Path(sys.argv[1]),Q(sys.argv[2]) if len(sys.argv)>2 else limit)))

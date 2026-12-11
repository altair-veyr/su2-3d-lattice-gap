"""W = 8(-log p0[n,n,n]) + 4(-log p0[n,2n,n]) + 2(-log p0[2n,2n,n]) for n = 2 from three c3.json files (rigorous enclosures; upper from -log p0 upper).
usage: wsum.py tagA tagB tagC  (compare with budget 0.0459; exact budget 0.045904)"""
import sys, json
t=[json.load(open(f'out/{x}_c3.json')) for x in sys.argv[1:4]]
w=[8,4,2]
Wlo=sum(wi*max(0.0,x['mlogp0_lo']) for wi,x in zip(w,t)); Whi=sum(wi*x['mlogp0_hi'] for wi,x in zip(w,t))
print(f"beta={float(eval(t[0]['beta'].replace('/','/'))) if '/' in t[0]['beta'] else float(t[0]['beta']):.4f}  -log p0: cube [{t[0]['mlogp0_lo']:.5e},{t[0]['mlogp0_hi']:.5e}]  2x4x2 [{t[1]['mlogp0_lo']:.5e},{t[1]['mlogp0_hi']:.5e}]  4x4x2 [{t[2]['mlogp0_lo']:.5e},{t[2]['mlogp0_hi']:.5e}]")
print(f"  W in [{Wlo:.6f}, {Whi:.6f}]   budget 0.0459 -> {'W <= budget CERTIFIED' if Whi<=0.0459 else 'not certified'}")
json.dump(dict(tags=sys.argv[1:4],W=[Wlo,Whi]),open('out/W_'+sys.argv[1]+'.json','w'))

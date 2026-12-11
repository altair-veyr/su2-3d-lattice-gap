"""Teorema A (linearizzazione piatta attorno al punto fisso gaussiano): costante esplicita K in
||T^k psi|| <= K 8^{-k} ||psi||  per psi in ker(ell),  norma ||psi|| = sup |psi(u)|/(1+|u|^2)^2, u in R^3.
Calcolo in aritmetica razionale esatta (fractions) con radici quadrate maggiorate per eccesso.
Momenti di |Z|^2 (chi^2 a 3 gradi): E|Z|^{2m} = 3*5*...*(2m+1)."""
from fractions import Fraction as Fr
from math import isqrt
def mom(m):
    r = 1
    for i in range(m): r *= (3+2*i)
    return Fr(r)
def E_poly(coeffs):   # E[sum_k a_k |Z|^{2k}]
    return sum(Fr(a)*mom(k) for k,a in enumerate(coeffs))
def polymul(p,q):
    r=[Fr(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): r[i+j]+=Fr(a)*Fr(b)
    return r
def polypow(p,n):
    r=[Fr(1)]
    for _ in range(n): r=polymul(r,p)
    return r
def sqrt_up(x, den=10**12):
    # maggiorante razionale di sqrt(x)
    x = Fr(x); n = isqrt(int(x*den*den)) + 1
    return Fr(n, den)
v = Fr(4,7)        # v_k <= v_inf = 4/7 ; tutte le espressioni sono crescenti in v
vinv2 = Fr(4)      # v_k >= 1/2  =>  v^-2 <= 4
# M4/||psi|| <= v^-2 sqrt(24) sqrt(E(3+2v|Z|^2)^4)
E34 = E_poly(polypow([3, 2*v], 4))
M4 = vinv2*sqrt_up(24)*sqrt_up(E34)
# M_Delta/||psi|| <= v^-2 sqrt(E(1+v|Z|^2)^4) sqrt(E(|Z|^4-10|Z|^2+15)^2)
EH = E_poly(polymul([15,-10,1],[15,-10,1]))
E14 = E_poly(polypow([1, v], 4))
MD = vinv2*sqrt_up(E14)*sqrt_up(EH)
near = MD/84 + M4/24          # |x|<=1:  (4/7)(M_D/12)(1/4) + M4/24
far = E_poly(polypow([3,2*v],2)) + E_poly(polypow([1,v],2))   # |x|>1
K = max(near, far)
out = [f"E(|Z|^4-10|Z|^2+15)^2 = {EH} (esatto)",
       f"E(3+2v|Z|^2)^4 (v=4/7) = {float(E34):.6f}",
       f"M4/||psi|| <= {float(M4):.4f}",
       f"M_Delta/||psi|| <= {float(MD):.4f}",
       f"termine vicino (|a^k u|<=1): M_D/84 + M4/24 <= {float(near):.4f}",
       f"termine lontano (|a^k u|>1): 10+42v+75v^2 = {float(far):.4f}",
       f"K = {float(K):.4f}  (maggiorante, arrotondamento per eccesso)  =>  ||T^k psi|| <= K 8^-k ||psi||"]
print("\n".join(out)); open('out/theorem_A_constant.txt','w').write("\n".join(out)+"\n")

"""Rigorous upper bound on the fine electric weight u^W_{4^3}(beta; z) = (1 - Z[z]/Z)/2 from the
seed-reimpl chain (inequalities proved in the project, see seed-reimpl/README.md section 1.4):

  Q0 = (Tr T_0^4 - Tr T_1^4)/2 on the 2x2 slice (all sectors, time 4)
     <= (Y_0^+ - Y_1^- + sum_{e != 0} A_{0,e}^+)/2        (A_{1,e} >= 0)
  Z_444 - Z_444[e] = 2 Q(4,4,4) <= 2 Q0^4                 (halving Q(D_j L) <= Q(L)^2 twice)
  Z_444 >= mu_0^4                                          (4x4 product-state Rayleigh bound)
  => u_{4^3} <= Q0^4 / mu_0^4.
Exact rationals (Fraction), outward rounding.  usage: fine_chain.py TWOBYTWO.json FOURBYFOUR.json
(the seed-reimpl outputs at beta = 3/2, or the mk-test copies fine_twobytwo/fine_fourbyfour at other beta).
"""
import sys, json
from fractions import Fraction as Q

GRID = 10 ** 30


def up(x):
    x = Q(x)
    return Q(-((-x.numerator * GRID) // x.denominator), GRID)


def dn(x):
    x = Q(x)
    return Q((x.numerator * GRID) // x.denominator, GRID)


def main():
    two = json.load(open(sys.argv[1]))
    four = json.load(open(sys.argv[2]))
    S = two['sectors']
    Y0hi = Q(S['0,0']['Y4'][1])
    Y1lo = Q(S['0,1']['Y4'][0])
    A = sum(Q(S[f'{e},0']['A4_hi']) for e in (1, 2, 3))
    Q0 = up((Y0hi - Y1lo + A) / 2)
    mu0 = Q(four['m0']['mu'][0])
    Z444 = dn(mu0 ** 4)
    u_hi = up(Q0 ** 4 / Z444)
    print(f"beta={two['beta']}: Q0 <= {float(Q0):.9f}  Z444 >= {float(Z444):.9f}  "
          f"u_4^3 <= {float(u_hi):.6e}   (delta = 2u <= {float(2 * u_hi):.6e})")
    if len(sys.argv) > 3:
        json.dump(dict(beta=two['beta'], Q0=str(Q0), Z444_lo=str(Z444), u_hi=str(u_hi),
                       u_hi_float=float(u_hi)), open(sys.argv[3], 'w'), indent=1)


if __name__ == '__main__':
    main()

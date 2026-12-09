from fractions import Fraction as F
import math
def A(D): return (D/(2-3*D))**2
D=F("0.0390358186"); print("2A",float(2*A(D)),2*A(D)<F("0.000861"),"3A",float(3*A(D)),3*A(D)<F("0.001290"))
D=F("0.003"); print("3A(0.003)",float(3*A(D)),3*A(D)<F("0.0000069"),"2A",float(2*A(D)))
# D<=0.0390358186: p<=? ; true bound tighter using B-form: 1-sqrt(2e^-D-1)
Bf=lambda x:1-math.sqrt(2*math.exp(-x)-1)
print("B(D)",Bf(0.0390358186),"vs 2A",float(2*A(F('0.0390358186'))))
# vortex-bounds constants
print(F(1,15)**4*F(3,7), F(3,354375)<F(1,10**5), float(F(3,354375)))
print(F(9,585631)<F(2,10**5), float(F(9,585631)))
print(F(9,1310720)<F(7,10**6), float(F(9,1310720)))
# squaring checks of B bounds
for D,t in ((F(1,16),F(1,15)),(F(1,12),F(1,11)),(F(1,10),F(1,9))):
    print("B(%s)<=%s:"%(D,t), (2*(1-D)-1)>=(1-t)**2, Bf(float(D)))
print("rho", F(1,9)/(2-F(1,3)))
# actual numbers with true B
for Dt in (1/8,1/6,2/5):
    y=Dt/2; b=Bf(y); eD=math.exp(Dt)
    print("Delta",Dt,"b<=",b,"max d_z<=",3/8*eD*b**4,"dbar<=",3/16*eD*b**4, "rho(B(D/4))", Bf(Dt/4)/(2-3*Bf(Dt/4)))

import sys; sys.path.insert(0,'.')
from review_rook import *
# 1. brute-force Jack from definition vs Stanley-recursion (own implementation)
for mu in [(2,1),(3,1),(2,2),(3,2),(2,2,1),(4,2),(3,3),(2,2,2)]:
    for a in [F(2),F(1,3),F(5)]:
        bf=jack_bruteforce(mu,a)
        st=P_coeffs(mu,a); hf=hookfac(mu,a)
        assert all(bf[nu]==st[nu]*hf for nu in st) and set(bf)==set(st), (mu,a)
print("Stanley recursion + hook normalisation == Gram-Schmidt definition: OK")
# 2. paper formulas: <Jt_mu,s_mu> = prod(arm+alpha(leg+1)); alpha=1 -> hook product delta
def arm_leg_prod(mu,al):
    mc=conj(mu); r=F(1)
    for i,row in enumerate(mu):
        for j in range(row): r*= (row-j-1)+al*(mc[j]-i)
    return r
for mu in [(2,2),(3,2),(3,1,1),(4,2)]:
    for al in [2,7]:
        assert pairing_brute(mu,mu,al)==arm_leg_prod(mu,F(al)),(mu,al)
print("<Jt_mu,s_mu> product formula: OK")
for mu,lam in [((3,),(2,1))]:
    for al in [2,3,5]: assert pairing_brute(mu,lam,al)==2*al**3-2*al
print("<Jt_(3),s_(21)> = 2a^3-2a: OK")
for mu in [(3,1),(2,2),(4,2)]:
    for lam in partitions(sum(mu)):
        v=pairing_brute(mu,lam,1)
        assert v==(arm_leg_prod(mu,F(1)) if lam==mu else 0)
print("alpha=1: hook*s_mu: OK")
# 3. duality route vs brute force from definition
for k in [2,3,4]:
    for al in [F(1),F(2),F(3),F(1,2),F(7)]:
        a=pairing_dual_kk(k,al); b=pairing_brute((k,k),tuple([2]*k),al)
        assert a==b,(k,al,a,b)
print("duality route == brute force for (k,k),(2^k), k=2,3,4 at 5 alphas: OK")

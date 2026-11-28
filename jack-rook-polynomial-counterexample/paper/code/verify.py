"""Standalone exact verifier: counterexample to Alexandersson-Haglund-Wang Conjecture 2(ii)
(Jack rook polynomial real-rootedness), mu = (14,14), lambda = (2^14), n = 28.

Everything needed is in this directory (fastjack.py, famjack.py, verify_kk_dual.py, verify_LB_modp.py).
Requires python-flint (0.9), numpy, sympy.

Steps
 [1] Route A (duality, exact over Q):  p(alpha) = <J~_{(14,14)}, s_{(2^14)}> from
       omega J~_mu = J_{mu'}^{(alpha)}[alpha X]   +  closed formula for <J~_{(2^k)}, s_{(2^c 1^{2k-2c})}>
       + characters of two-row shapes.  (verify_kk_dual.py)   Gives the full polynomial (degree 28).
 [2] Route B (different code path, exact): Stanley's recursion for the monomial coefficients of J~_mu on the
       dominance interval [lambda, mu], dual Jacobi-Trudi pairing <m_nu, s_lambda>, modular arithmetic with a
       PROVEN CRT bound, at alpha = 1..29.  (famjack.py)   Must agree with [1] at all 29 points, which
       determines a polynomial of degree <= 28.
 [3] Route C (third, independent, modular spot check): Laplace-Beltrami eigenvector in the power-sum basis
       over GF(2^61-1) at random alpha; must agree with [1] mod the prime.  (verify_LB_modp.py)
       Default: 1 random point (~30 s); pass --LB N for N points; --noLB to skip.
 [4] The falling-factorial expansion p = sum_k B_k alpha(alpha-1)...(alpha-k+1): B_k = b_{28-k} are checked to be
       nonnegative integers (Conj 2(i) holds here), b_28 = B_0 = 0.
 [5] Real roots of B(z) = sum_k B_k z^k = z^7 h(z): exact Sturm sequence over Q; sympy count_roots; arb isolation.
 [6] Laguerre certificate: B'(x)^2 - B(x)B''(x) < 0 at x = -1/5 (impossible if B is real-rooted).
 [7] For reference: hit coefficients a_k (Conj 1(i) holds, 1(ii) fails here too).
Runtime: about 15 s for [1],[2],[4]-[7] plus ~30 s per Route-C point (Apple M-series laptop).
"""
import sys, os, time, random
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from math import factorial
import flint, sympy as sp
import fastjack as F, famjack as G
from verify_kk_dual import p_kk
import verify_LB_modp as LB

k = 14; n = 2*k; MU = (k, k); LAM = (2,)*k
T0 = time.time()
# [1]
P = p_kk(k)
assert P.denom() == 1 and P.degree() == n
coeffs = [int(P.numer()[i]) for i in range(n+1)]
print('[1] p(alpha) (coefficients of alpha^0..alpha^28):', coeffs)
print('    factorisation over Z:', flint.fmpz_poly(coeffs).factor())
# [2]
vB = G.pair_values(MU, LAM)
assert vB == [int(P(a)) for a in range(1, n+2)], 'route B disagrees'
print('[2] route B (Stanley recursion + dual Jacobi-Trudi + CRT) agrees at alpha = 1..29')
# [3]
nLB = 0 if '--noLB' in sys.argv else (int(sys.argv[sys.argv.index('--LB')+1]) if '--LB' in sys.argv else 1)
if nLB:
    PR = LB.PR
    s = LB.pmul(LB.e_p(k), LB.e_p(k)); t = LB.pmul(LB.e_p(k+1), LB.e_p(k-1))
    for r, c in t.items(): s[r] = (s.get(r, 0) - c) % PR
    random.seed(2026); done = 0
    while done < nLB:
        a = random.randrange(2, PR)
        J = LB.jack_p_mod(MU, LB.inv(a))
        if J is None: continue
        val = pow(a, n, PR) * sum(c*s.get(r, 0)*LB.zee(r) for r, c in J.items()) % PR
        ref = sum(c*pow(a, i, PR) for i, c in enumerate(coeffs)) % PR
        assert val == ref, 'route C disagrees'
        done += 1
    print('[3] route C (Laplace-Beltrami, power-sum basis, GF(2^61-1)) agrees at %d random alpha' % nLB)
# [4]
v = [P(i) for i in range(n+1)]; Bk = []
for j in range(n+1):
    q = v[0] / factorial(j); assert q.q == 1 and q >= 0; Bk.append(int(q.p)); v = [v[i+1]-v[i] for i in range(len(v)-1)]
assert Bk[0] == 0
x = sp.Symbol('x')
assert sp.expand(sum(Bk[j]*sp.ff(x, j) for j in range(n+1)) - sum(c*x**i for i, c in enumerate(coeffs))) == 0
print('[4] B_k = b_{28-k} (coefficient of z^k), all in N:', Bk)
# [5]
m = next(i for i, c in enumerate(Bk) if c); h = Bk[m:]
d, r = F.count_real_roots_squarefree(h)
zz = sp.Symbol('z'); Hz = sp.Poly(list(reversed(h)), zz)
assert sp.degree(sp.gcd(Hz, Hz.diff(zz)), zz) == 0
nr = [c for c, mm in flint.fmpz_poly(h).complex_roots() if not c.imag.is_zero()]
print('[5] B(z) = z^%d h(z), deg h = %d, h squarefree; real roots: Sturm(Q) %d, sympy %d; non-real (arb): %s'
      % (m, len(h)-1, r, Hz.count_roots(), nr))
assert r == Hz.count_roots() == len(h) - 3 and len(nr) == 2
# [6]
Bp = flint.fmpq_poly(Bk); D1 = Bp.derivative(); D2 = D1.derivative(); x0 = flint.fmpq(-1, 5)
L = D1(x0)**2 - Bp(x0)*D2(x0)
print("[6] at x = -1/5: B(x) = %s, B'(x) = %s, B''(x) = %s" % (Bp(x0), D1(x0), D2(x0)))
print("    B'(x)^2 - B(x)B''(x) = %s  (< 0: %s)" % (L, L < 0)); assert L < 0
# [7]
a, b = F.coeffs(n, [int(P(t)) for t in range(1, n+2)])
assert [b[n-j] for j in range(n+1)] == Bk
Ai = all(z_.denominator == 1 and z_ >= 0 for z_ in a)
print('[7] hit coefficients a_k in N: %s; hit polynomial real-rooted: %s' % (Ai, F.real_rooted(a)))
print('VERDICT: Conjecture 2(ii) FAILS for mu=(14,14), lambda=(2^14).  (%.1fs)' % (time.time()-T0))

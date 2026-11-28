"""Independent exact computation of p_k(alpha) := <J~_{(k,k)}^{(alpha)}, s_{(2^k)}> by duality.

Route (no Stanley recursion on the big interval, no Kostka matrices):
  (1) omega J~_mu^{(alpha)} = J_{mu'}^{(alpha)}[alpha X]      (Macdonald VI (10.24) with omega_alpha = omega o phi_alpha)
  (2) <J_{(2^k)}^{(alpha)}, s_rho> = alpha^n q_rho(1/alpha), where q_rho = <J~_{(2^k)}, s_rho> is given in closed form
      by the two-column theorem (PROOF.md, Thm 2):  rho = (2^c 1^{n-2c}),
      q_rho(alpha) = k! alpha^k prod_{i=1}^{k-c} (i alpha - 1) prod_{j=k-c+1}^{k} (j alpha + 1),  and 0 for other rho.
  (3) J = sum_sigma g(sigma) p_sigma / z_sigma with g(sigma) = sum_rho <J, s_rho> chi^rho(sigma);
      chi^{(2^c 1^{n-2c})} = sign * chi^{(n-c,c)},  chi^{(n-j,j)} = pi_j - pi_{j-1},  pi_j(sigma) = [t^j] prod(1 + t^{sigma_i}).
  (4) <J[alpha X], s_{(k,k)}> = sum_sigma g(sigma) alpha^{l(sigma)} chi^{(k,k)}(sigma) / z_sigma.
So p_k(alpha) = <omega J~_{(k,k)}, s_{(k,k)}> = <J~_{(k,k)}, s_{(2^k)}>.
Output: the exact polynomial; compared with famjack (independent code path) at alpha = 1..n+1.
usage: verify_kk_dual.py k [--compare]"""
import sys, os
from math import factorial
from fractions import Fraction as Fr
from collections import Counter
import flint
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)

def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0: yield (); return
    for k in range(min(n, maxp), 0, -1):
        for rest in partitions(n-k, k): yield (k,) + rest

def z(sig):
    r = 1
    for v, m in Counter(sig).items(): r *= v**m * factorial(m)
    return r

def pis(sig, n):
    P = [1] + [0]*n
    for s in sig:
        Q = P[:]
        for j in range(n - s + 1): Q[j+s] += P[j]
        P = Q
    return P

def p_kk(k):
    n = 2*k; A = flint.fmpq_poly([0, 1])
    def lin(c0, c1): return flint.fmpq_poly([c0, c1])
    # <J_{(2^k)}^{(alpha)}, s_{rho_c}> = alpha^n q_c(1/alpha)  computed directly:
    # alpha^n * k! alpha^{-k} prod (i/alpha - 1) prod (j/alpha + 1) = k! prod_{i}(i - alpha) prod_j (j + alpha)
    d = {}
    for c in range(k+1):
        f = flint.fmpq_poly([factorial(k)])
        for i in range(1, k-c+1): f *= lin(i, -1)
        for j in range(k-c+1, k+1): f *= lin(j, 1)
        d[c] = f
    tot = flint.fmpq_poly([0])
    for sig in partitions(n):
        pi = pis(sig, n); sgn = (-1)**(n - len(sig))
        chi2row = lambda j: pi[j] - (pi[j-1] if j >= 1 else 0)
        g = flint.fmpq_poly([0])
        for c in range(k+1):
            ch = sgn * chi2row(c)            # chi^{(2^c 1^{n-2c})}(sig)
            if ch: g += d[c] * ch
        chikk = chi2row(k)
        if chikk: tot += g * (A**len(sig)) * flint.fmpq(chikk, z(sig))
    return tot

if __name__ == '__main__':
    k = int(sys.argv[1]); n = 2*k
    P = p_kk(k)
    print('k=%d: deg p = %d' % (k, P.degree()))
    if '--compare' in sys.argv:
        import famjack as G
        v = G.pair_values((k, k), (2,)*k)
        assert [P(a) for a in range(1, n+2)] == v, 'MISMATCH'
        print('   matches famjack at alpha = 1..%d' % (n+1))

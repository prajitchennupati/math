"""Third, independent check of p(alpha) = <J~_{(k,k)}, s_{(2^k)}> at selected alpha, modulo a prime.
Method (adapted from paper/code/independent/review_jack.py of the hit-polynomial note): J_mu^{(beta)} is the
1-dimensional kernel of D(beta) - e_mu(beta) on degree-n symmetric functions in the POWER-SUM basis
(Laplace-Beltrami operator; no monomial basis, no Stanley recursion, no Kostka), normalised by [p_1^n] = 1;
s_{(2^k)} = e_k^2 - e_{k+1} e_{k-1} in the p-basis; Hall pairing.  All arithmetic in GF(P) (FLINT nmod_mat).
Compares with famjack's exact integer values reduced mod P.   usage: verify_LB_modp.py k alpha1 alpha2 ..."""
import sys, os
from math import factorial
import flint
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
PR = 2**61 - 1
def parts(m, mx=None):
    mx = m if mx is None else mx
    if m == 0: yield (); return
    for k in range(min(m, mx), 0, -1):
        for r in parts(m-k, k): yield (k,)+r
def conj(l): return tuple(sum(1 for x in l if x > i) for i in range(l[0])) if l else ()
def nfun(l): return sum(i*x for i, x in enumerate(l))
def zee(r):
    z = 1
    for v in set(r): z *= v**r.count(v)*factorial(r.count(v))
    return z
def srt(t): return tuple(sorted(t, reverse=True))
inv = lambda x: pow(x % PR, PR-2, PR)
def Dcols(n, a):  # a = beta mod PR ; returns P, idx, list of (target,source,coef)
    P = list(parts(n)); idx = {p: i for i, p in enumerate(P)}; ent = {}
    h = inv(2)
    for src in P:
        s = idx[src]; mult = {v: src.count(v) for v in set(src)}
        def add(t, c):
            key = (idx[srt(t)], s); ent[key] = (ent.get(key, 0) + c) % PR
        add(src, h*(a-1)*sum(v*(v-1)*m for v, m in mult.items()))
        for i in mult:
            for j in mult:
                if i == j:
                    if mult[i] < 2: continue
                    c = mult[i]*(mult[i]-1)
                else: c = mult[i]*mult[j]
                rest = list(src); rest.remove(i); rest.remove(j)
                add(rest+[i+j], h*a*i*j*c)
        for k, m in mult.items():
            for i in range(1, k):
                rest = list(src); rest.remove(k)
                add(rest+[i, k-i], h*k*m)
    return P, idx, ent
def jack_p_mod(mu, a):
    n = sum(mu); P, idx, ent = Dcols(n, a); N = len(P)
    e = (a*nfun(conj(mu)) - nfun(mu)) % PR
    A = flint.nmod_mat(N, N, PR)
    for (t, s), c in ent.items(): A[t, s] = c
    for i in range(N): A[i, i] = (int(A[i, i]) - e) % PR
    X, nullity = A.nullspace()
    if nullity != 1: return None
    v = [int(X[i, 0]) for i in range(N)]
    v1 = v[idx[tuple([1]*n)]]; assert v1 != 0
    c = inv(v1)
    return {P[i]: v[i]*c % PR for i in range(N) if v[i]}
def e_p(k):
    if k < 0: return {}
    if k == 0: return {(): 1}
    return {r: ((-1)**(k-len(r)) * inv(zee(r))) % PR for r in parts(k)}
def pmul(f, g):
    out = {}
    for r, c in f.items():
        for s, d in g.items():
            t = srt(r+s); out[t] = (out.get(t, 0)+c*d) % PR
    return out
if __name__ == '__main__':
    k = int(sys.argv[1]); n = 2*k; mu = (k, k)
    s = pmul(e_p(k), e_p(k)); t = pmul(e_p(k+1), e_p(k-1))
    for r, c in t.items(): s[r] = (s.get(r, 0) - c) % PR
    import famjack as G
    ref = G.pair_values(mu, (2,)*k)
    for a in map(int, sys.argv[2:]):
        J = jack_p_mod(mu, inv(a))                      # J_mu^{(1/a)}
        if J is None: print("k=%d alpha=%d: eigenvalue degenerate, skipped" % (k, a)); continue
        val = pow(a, n, PR) * sum(c*s.get(r, 0)*zee(r) for r, c in J.items()) % PR
        print('k=%d alpha=%d: LB mod P = %d, famjack mod P = %d, match %s' % (k, a, val, ref[a-1] % PR, val == ref[a-1] % PR), flush=True)

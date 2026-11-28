"""Exact p_{mu,lam}(a), a = 1..n+1, for ONE pair (mu, lam) with lam_1 small, at larger n.
 * Monomial coefficients f_nu of J~_mu only for nu in the dominance interval [lam, mu] (Stanley recursion,
   modular, as in fastjack).
 * <m_nu, s_lam> via the dual Jacobi-Trudi identity s_lam = det(e_{lam'_i - i + j})_{i,j <= lam_1} and
   <m_nu, e_g1 ... e_gr> = (-1)^{n - l(nu)} * sum over splittings of the multiset nu into r sub-multisets
   rho_i with |rho_i| = g_i of prod_i l(rho_i)!/prod_v m_v(rho_i)!   (from e_r = sum_{compositions} (-1)^{r-l} h_comp).
 * CRT bound: |p(a)| <= max_nu |<m_nu,s_lam>| * J~_mu(1^n)  (f_nu >= 0 by Knop-Sahi).
usage: famjack.py  (see family_rook.py)"""
import sys, os, itertools
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from math import factorial, prod
from fractions import Fraction as Fr
from fastjack import partitions, conj, dominates, primes_below, modpow_vec
from collections import Counter

def interval(mu, lam):
    n = sum(mu)
    out = [p for p in partitions(n, mu[0]) if len(p) <= len(lam) and dominates(mu, p) and dominates(p, lam)]
    return out   # lexicographically decreasing, mu first

def e_pairing(nu, gs):
    """<m_nu, e_{g_1} ... e_{g_r}> exactly."""
    n = sum(nu); r = len(gs)
    if any(g < 0 for g in gs): return 0
    mult = sorted(Counter(nu).items())
    # DP over part values: state = tuple of (size_i, len_i) for i < r-1 (last block determined)
    states = {tuple((0, 0) for _ in range(r)): Fr(1)}
    for v, m in mult:
        new = {}
        for st, w in states.items():
            # distribute m copies of v among r blocks
            for comp in compositions(m, r):
                ns = tuple((s + v*k, l + k) for (s, l), k in zip(st, comp))
                if any(ns[i][0] > gs[i] for i in range(r)): continue
                ww = w
                for k in comp: ww /= factorial(k)
                new[ns] = new.get(ns, 0) + ww
        states = new
    tot = Fr(0)
    for st, w in states.items():
        if all(st[i][0] == gs[i] for i in range(r)):
            tot += w * prod(factorial(l) for s, l in st)
    assert tot.denominator == 1
    return (-1)**(n - len(nu)) * int(tot)

def compositions(m, r):
    if r == 1: yield (m,); return
    for k in range(m+1):
        for rest in compositions(m-k, r-1): yield (k,) + rest

def schur_pairing(nu, lam):
    lc = conj(lam); r = lam[0]; tot = 0
    for perm in itertools.permutations(range(r)):
        sgn = 1
        for i in range(r):
            for j in range(i+1, r):
                if perm[i] > perm[j]: sgn = -sgn
        gs = [lc[i] - i + perm[i] for i in range(r)]
        if any(g < 0 for g in gs): continue
        tot += sgn * e_pairing(nu, [g for g in gs if g > 0] or [0])
    return tot

def pair_values(mu, lam):
    n = sum(mu); I = interval(mu, lam); idx = {p: i for i, p in enumerate(I)}; N = len(I)
    Q = [schur_pairing(nu, lam) for nu in I]
    a_max = n + 1
    Jbound = prod(a_max*(n - i) + j for i, row in enumerate(mu) for j in range(row))
    B = max(abs(q) for q in Q) * Jbound * N
    primes = []; cand = primes_below(2**26, 200); k = 1
    while prod(cand[:k]) <= 2*B: k += 1
    primes = cand[:k]; alphas = list(range(1, n+2)); L = len(primes)*len(alphas)
    pv = np.array([p for p in primes for _ in alphas], dtype=np.int64)
    av = np.array([a for _ in primes for a in alphas], dtype=np.int64)
    S2 = [sum(x*(x-1) for x in p) for p in I]; NN = [sum(i*x for i, x in enumerate(p)) for p in I]
    c = np.zeros((N, L), dtype=np.int64); c[0] = 1
    for r_ in range(1, N):
        nu = I[r_]; Lst = list(nu); acc = {}
        for i in range(len(Lst)):
            for j in range(i+1, len(Lst)):
                for t in range(1, Lst[j]+1):
                    l = Lst[:]; l[i] += t; l[j] -= t
                    lamp = tuple(sorted([x for x in l if x > 0], reverse=True))
                    if lamp in idx: acc[idx[lamp]] = acc.get(idx[lamp], 0) + (l[i] - l[j])
        D = np.array([(S2[0]-S2[r_]) - 2*a*(NN[0]-NN[r_]) for _ in primes for a in alphas], dtype=np.int64)
        assert np.all(D != 0) and np.all(np.abs(D) < min(primes))
        inv = np.array([pow(int(d) % int(p), -1, int(p)) for d, p in zip(D, pv)], dtype=np.int64)
        coef = (inv * ((2*av) % pv)) % pv
        ks = np.array(sorted(acc), dtype=np.int64); ws = np.array([acc[k] for k in sorted(acc)], dtype=np.int64)
        s = (ws @ c[ks]) % pv if len(ks) else np.zeros(L, dtype=np.int64)
        c[r_] = (s * coef) % pv
    mc = conj(mu); h = np.ones(L, dtype=np.int64)
    for i, row in enumerate(mu):
        for jj in range(row):
            h = (h * ((row - jj - 1 + av*(mc[jj] - i)) % pv)) % pv
    f = (c * h[None, :]) % pv
    res = np.zeros(L, dtype=object)
    for r_ in range(N):
        q = Q[r_]
        if q: res = res + (f[r_].astype(object) * q)
    res = [int(x) % int(p) for x, p in zip(res, pv)]
    M = prod(primes); out = []
    for ai in range(len(alphas)):
        x = 0
        for pi, p in enumerate(primes):
            Mp = M // p; x += res[pi*len(alphas)+ai] * Mp * pow(Mp, -1, p)
        x %= M
        if x > M//2: x -= M
        out.append(x)
    return out

"""Fast exact computation of p_{mu,lam}(alpha) = <J~_mu^(alpha), s_lam> at alpha = 1..n+1, and the
AHW coefficients a_k (basis C(alpha+k, n)) and b_{n-k} (basis C(alpha,k) k! = falling factorial).

Same mathematics as the code of the hit-polynomial note (Stanley's recursion for P_kappa^(beta) in the monomial basis,
Demmel-Koev form), but evaluated modulo several primes p < 2^26, vectorised with numpy over
(alpha value, prime), followed by CRT.  Rigour of the CRT step:

  * At alpha = a in Z_{>0}, J~_mu = a^n J_mu^(1/a) has nonnegative monomial coefficients f_nu
    (Knop-Sahi: J_mu^(beta) has coefficients in N[beta] in the monomial basis) and
    sum_nu f_nu <= J~_mu(1^n) = prod_{(i,j) in mu} (a(n-i+1) + j-1)       [Macdonald VI (10.20)]
  * <J~_mu, s_lam> = sum_nu f_nu Kinv[nu][lam]  with Kinv = (K^T)^{-1} (inverse Kostka, integers).
  * Hence |p_{mu,lam}(a)| <= max|Kinv| * prod(...) =: B, and we use primes with product > 2B.
  * The Stanley recursion divides by D = rho_kappa - rho_nu (an integer, nonzero for nu < kappa, beta > 0);
    we assert D != 0 over Z and |D| < p, so the recursion is valid mod p and reduces the rational
    recursion correctly (final values p(a) are integers, see above).
An independent cross-check against the Fraction-based jack.py is in crosscheck.py.
"""
import numpy as np
from math import comb, factorial, prod, log2
from fractions import Fraction as Fr
from functools import lru_cache
import flint

def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0: yield (); return
    for k in range(min(n, maxp), 0, -1):
        for rest in partitions(n-k, k): yield (k,) + rest

def conj(p):
    return tuple(sum(1 for x in p if x > j) for j in range(p[0])) if p else ()

def dominates(a, b):
    sa = sb = 0
    for i in range(max(len(a), len(b))):
        sa += a[i] if i < len(a) else 0; sb += b[i] if i < len(b) else 0
        if sa < sb: return False
    return True

def primes_below(N, count):
    out = []; x = N - 1
    while len(out) < count:
        if flint.fmpz(x).is_prime(): out.append(x)
        x -= 1
    return out

class Setup:
    def __init__(self, n):
        self.n = n
        P = list(partitions(n))            # lexicographically decreasing
        self.P = P; self.idx = {p: i for i, p in enumerate(P)}
        N = len(P)
        # neighbour structure for Stanley's recursion (independent of kappa and alpha)
        self.nbr = []
        for mu in P:
            L = list(mu); acc = {}
            for i in range(len(L)):
                for j in range(i+1, len(L)):
                    for t in range(1, L[j]+1):
                        l = L[:]; l[i] += t; l[j] -= t
                        lam = tuple(sorted([x for x in l if x > 0], reverse=True))
                        k = self.idx[lam]; acc[k] = acc.get(k, 0) + (l[i] - l[j])
            ks = sorted(acc)
            self.nbr.append((np.array(ks, dtype=np.int64), np.array([acc[k] for k in ks], dtype=np.int64)))
        self.S2 = [sum(x*(x-1) for x in p) for p in P]
        self.NN = [sum(i*x for i, x in enumerate(p)) for p in P]
        self.dom = [[dominates(P[i], P[j]) for j in range(N)] for i in range(N)]
        # Kostka matrix K[lam][nu] and Kinv = (K^T)^{-1}
        K = kostka_matrix(n, P)
        KT = flint.fmpz_mat(N, N, [K[j][i] for i in range(N) for j in range(N)])
        Q = KT.inv()                                   # fmpq_mat; unitriangular => integral
        self.Kinv = [[0]*N for _ in range(N)]          # Kinv[nu][lam]: d_lam = sum_nu Kinv[lam][nu]? see below
        for i in range(N):
            for j in range(N):
                q = Q[i, j]; assert q.q == 1
                self.Kinv[i][j] = int(q.p)
        # d = (K^T)^{-1} f, i.e. d_lam = sum_nu Q[lam][nu] f_nu
        self.maxKinv = max(abs(x) for r in self.Kinv for x in r)
        # CRT bound
        a = n + 1
        Bmax = 0
        for mu in P:
            v = prod(a*(n - i) + j for i, row in enumerate(mu) for j in range(row))
            Bmax = max(Bmax, v)
        self.B = self.maxKinv * Bmax
        nprimes = 1
        self.primes = primes_below(2**26, 40)
        while prod(self.primes[:nprimes]) <= 2*self.B: nprimes += 1
        self.primes = self.primes[:nprimes]
        self.M = prod(self.primes)
        self.alphas = list(range(1, n+2))
        self.L = len(self.primes) * len(self.alphas)
        self.pvec = np.array([p for p in self.primes for _ in self.alphas], dtype=np.int64)
        self.avec = np.array([a for _ in self.primes for a in self.alphas], dtype=np.int64)
        # Kinv mod each prime, as int64 matrices
        KI = np.array(self.Kinv, dtype=object)
        self.KinvMod = [np.array((KI % p).tolist(), dtype=np.int64) for p in self.primes]
        # CRT coefficients
        self.crt = []
        for p in self.primes:
            Mp = self.M // p; self.crt.append(Mp * pow(Mp, -1, p))

def kostka_matrix(n, P):
    @lru_cache(maxsize=None)
    def K(lam, nu):
        if not nu: return 1 if not lam else 0
        last = nu[-1]; rest = nu[:-1]; tot = 0
        def rec(i, rem, cur):
            nonlocal tot
            if i == len(lam):
                if rem == 0:
                    tot += K(tuple(x for x in cur if x > 0), rest)
                return
            nxt = lam[i+1] if i+1 < len(lam) else 0
            for r in range(0, min(rem, lam[i]-nxt)+1):
                rec(i+1, rem-r, cur + [lam[i]-r])
        rec(0, last, [])
        return tot
    return [[K(l, tuple(sorted(nu))) for nu in P] for l in P]

def modpow_vec(x, e, p):
    r = np.ones_like(x); b = x % p
    while e:
        if e & 1: r = (r * b) % p
        b = (b * b) % p; e >>= 1
    return r

def values(S, mu):
    """dict lam -> list of exact integers p_{mu,lam}(a), a = 1..n+1 (only lam <= mu; others are 0)."""
    n = S.n; k = S.idx[mu]; N = len(S.P)
    down = [j for j in range(k, N) if S.dom[k][j]]
    L = S.L; pv = S.pvec; av = S.avec
    # D_nu(a) = rho_kappa - rho_nu = (S2k - S2nu) - 2a (Nk - Nnu)
    c = np.zeros((N, L), dtype=np.int64)
    c[k] = 1
    rows = down[1:]
    if rows:
        D = np.array([[ (S.S2[k]-S.S2[j]) - 2*a*(S.NN[k]-S.NN[j]) for a in S.alphas] for j in rows], dtype=np.int64)
        assert np.all(D != 0) and np.all(np.abs(D) < min(S.primes))
        Dfull = np.tile(D, (1, len(S.primes)))
        inv = np.empty_like(Dfull)
        for pi, p in enumerate(S.primes):
            sl = slice(pi*len(S.alphas), (pi+1)*len(S.alphas))
            inv[:, sl] = modpow_vec(Dfull[:, sl] % p, p-2, p)
        coef = (inv * ((2*av) % pv)) % pv
        for r, j in enumerate(rows):
            ks, ws = S.nbr[j]
            s = (ws @ c[ks]) % pv
            c[j] = (s * coef[r]) % pv
    # hook factor prod (arm + a(leg+1))
    mc = conj(mu); h = np.ones(L, dtype=np.int64)
    for i, row in enumerate(mu):
        for jj in range(row):
            arm = row - jj - 1; leg = mc[jj] - i - 1
            h = (h * ((arm + av*(leg+1)) % pv)) % pv
    f = (c * h) % pv           # f[nu] = coefficient of m_nu in J~_mu (mod p), shape (N, L)
    out = {}
    na = len(S.alphas)
    res = []
    for pi, p in enumerate(S.primes):
        sl = slice(pi*na, (pi+1)*na)
        # d[lam] = sum_nu Kinv[lam][nu] f[nu]
        d = (S.KinvMod[pi][np.ix_(down, down)] @ f[down][:, sl]) % p   # entries < 2^26, 627 terms < 2^62
        res.append(d)
    M = S.M; half = M // 2
    for r, lam_i in enumerate(down):
        vals = []
        for ai in range(na):
            x = 0
            for pi in range(len(S.primes)):
                x += int(res[pi][r, ai]) * S.crt[pi]
            x %= M
            if x > half: x -= M
            vals.append(x)
        out[S.P[lam_i]] = vals
    return out

@lru_cache(maxsize=None)
def basis_inverses(n):
    """Integer matrices (MA, DA), (MB, DB) with a = MA v / DA, bb = MB v / DB  (v = values at alpha=1..n+1);
    a[k] coefficient of C(alpha+k, n), k=0..n;  bb[k] coefficient of alpha(alpha-1)...(alpha-k+1), k=0..n."""
    pts = range(1, n+2)
    def gb(x, k):
        r = Fr(1)
        for i in range(k): r *= (x - i)
        return r / factorial(k)
    A1 = flint.fmpq_mat(n+1, n+1, [flint.fmpq(q.numerator, q.denominator) for q in (gb(Fr(m+k), n) for m in pts for k in range(n+1))])
    A2 = flint.fmpq_mat(n+1, n+1, [flint.fmpq(q.numerator, q.denominator) for q in (gb(Fr(m), k)*factorial(k) for m in pts for k in range(n+1))])
    out = []
    for A in (A1, A2):
        Ai = A.inv()
        den = 1
        for i in range(n+1):
            for j in range(n+1):
                q = Ai[i, j]; den = den * int(q.q) // __import__('math').gcd(den, int(q.q))
        Mi = [[int((Ai[i, j] * den).p) for j in range(n+1)] for i in range(n+1)]
        out.append((Mi, den))
    return out

def coeffs(n, v):
    """exact a (list of Fractions, a[0..n]) and b (b[j] = b_j, j = 0..n) from values v."""
    (MA, DA), (MB, DB) = basis_inverses(n)
    a = [Fr(sum(x*y for x, y in zip(row, v)), DA) for row in MA]
    bb = [Fr(sum(x*y for x, y in zip(row, v)), DB) for row in MB]
    b = [bb[n-j] for j in range(n+1)]
    return a, b

def count_real_roots_squarefree(c):
    """c: list of ints (coefficient of z^k at position k). Returns (deg of squarefree part, # distinct real roots)
    via an exact Sturm sequence over Q (python-flint fmpq_poly)."""
    P = flint.fmpq_poly(c)
    g = P.gcd(P.derivative())
    sf = P // g
    d = sf.degree()
    if d <= 1: return d, d
    seq = [sf, sf.derivative()]
    while seq[-1].degree() > 0:
        r = seq[-2] % seq[-1]
        if r == 0: break
        seq.append(-r)
    def sc(signs):
        signs = [s for s in signs if s != 0]
        return sum(1 for x, y in zip(signs, signs[1:]) if x != y)
    def lead(q): return q[q.degree()]
    at_pinf = [1 if lead(q) > 0 else -1 for q in seq]
    at_minf = [(1 if lead(q) > 0 else -1) * (1 if q.degree() % 2 == 0 else -1) for q in seq]
    return d, sc(at_minf) - sc(at_pinf)

def real_rooted(c):
    c = [int(x) for x in c]
    while c and c[-1] == 0: c.pop()
    while c and c[0] == 0: c.pop(0)
    if len(c) <= 2: return True
    d, r = count_real_roots_squarefree(c)
    return d == r

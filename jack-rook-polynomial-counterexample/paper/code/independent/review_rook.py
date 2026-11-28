"""Independent check of AHW Conj 2(ii), mu=(k,k), lambda=(2^k).
Method (differs from routes A/B/C of verify.py):
  p(alpha)=<Jt_mu,s_lam> = <J_{mu'}^{(alpha)}, s_{lam'}[alpha X]>   (omega-duality, lemma tested vs brute force below)
  s_{(k,k)}[alpha X] = h_k[aX]^2 - h_{k+1}[aX]h_{k-1}[aX],  h_n[aX]=sum_{gamma |= n} C(a,l(gamma)) h_gamma
  <J,h_rho> = [m_rho]J ; only rho=(2^d 1^{n-2d}) matter since mu'=(2^k).
  Monomial coeffs of J_{(2^k)}^{(a)} on this 15-element chain from Stanley's recursion (own implementation, validated
  against Gram-Schmidt Jack from the *definition* for small n).  Exact Fractions, interpolation, exact Sturm via flint/sympy.
"""
import sys, itertools
from fractions import Fraction as F
from math import comb, factorial
from functools import lru_cache

def partitions(n, m=None):
    if m is None: m = n
    if n == 0: yield (); return
    for k in range(min(n, m), 0, -1):
        for r in partitions(n-k, k): yield (k,)+r

def dominated(nu, ka):  # nu <= ka
    s=t=0
    for i in range(max(len(nu),len(ka))):
        s += nu[i] if i<len(nu) else 0
        t += ka[i] if i<len(ka) else 0
        if s>t: return False
    return True

def conj(p):
    return tuple(sum(1 for x in p if x>j) for j in range(p[0])) if p else ()

# ---- Stanley recursion: monic P_kappa^{(a)} monomial coefficients (Jack parameter a, <p,p>=z a^l)
def P_coeffs(kappa, a):
    a = F(a)
    n = sum(kappa)
    interval = [nu for nu in partitions(n) if dominated(nu, kappa)]
    def rho(nu): return sum(x*(x-1-F(2)/a*i) for i,x in enumerate(nu))
    c = {kappa: F(1)}
    # process in decreasing lex order (a linear extension of dominance)
    for nu in sorted(interval, reverse=True):
        if nu == kappa: continue
        tot = F(0)
        L = list(nu)+[0]*(n-len(nu))
        for i in range(n):
            for j in range(i+1, n):
                if L[j]==0 and (j>=len(nu)) and False: pass
                for t in range(1, L[j]+1):
                    M = L[:]; M[i]+=t; M[j]-=t
                    mu = tuple(sorted((x for x in M if x>0), reverse=True))
                    if mu in c:
                        tot += (L[i]-L[j]+2*t)*c[mu]
        c[nu] = F(2)/a*tot/(rho(kappa)-rho(nu)) if False else (2*tot/a)/(rho(kappa)-rho(nu))
    return c

def hookfac(mu, a):
    mc = conj(mu); r = F(1)
    for i,row in enumerate(mu):
        for j in range(row):
            arm=row-j-1; leg=mc[j]-i-1
            r *= a*arm+leg+1
    return r

# ---- brute force Jack from the DEFINITION (Gram-Schmidt in p-basis), for validation
def jack_bruteforce(mu, a):
    """Return dict nu->coefficient of m_nu in J_mu^{(a)} (a = Jack parameter, <p_r,p_s>=r a delta), [m_{1^n}]=n!"""
    a=F(a); n=sum(mu); P=list(partitions(n))
    idx={r:i for i,r in enumerate(P)}
    def z(r):
        from collections import Counter
        v=1
        for k,m in Counter(r).items(): v*= k**m*factorial(m)
        return v
    # m_nu in p basis requires transition; instead use monomial basis via evaluation: build m->p by solving with
    # power sums expressed in monomials: p_rho = sum_nu R[rho][nu] m_nu, R = number of ways to merge parts of rho into nu
    def R(rho, nu):
        # number of ways to assign each part of rho to a block of nu with sums equal to nu entries
        from functools import lru_cache
        rho=tuple(rho)
        @lru_cache(None)
        def go(i, rem):
            if i==len(rho): return 1 if all(x==0 for x in rem) else 0
            tot=0
            for b in range(len(rem)):
                if rem[b]>=rho[i]:
                    r2=list(rem); r2[b]-=rho[i]; tot+=go(i+1,tuple(r2))
            return tot
        return go(0, tuple(nu))
    N=len(P)
    Rm=[[R(rho,nu) for nu in P] for rho in P]   # p_rho = sum_nu Rm[rho][nu] m_nu
    # Gram of p: <p_rho,p_sig> = delta z a^l.  Gram of m: G_m = Rm^{-1} diag Rm^{-T}
    import sympy
    Rs=sympy.Matrix(N,N,lambda i,j: sympy.Rational(Rm[i][j]))
    D=sympy.diag(*[sympy.Rational(z(r))*sympy.Rational(a.numerator,a.denominator)**len(r) for r in P])
    Ri=Rs.inv()   # m_nu = sum_rho Ri[nu][rho] p_rho
    Gm=Ri*D*Ri.T
    # P_mu = m_mu + sum_{nu<mu} c m_nu orthogonal to m_nu for nu<mu (dominance-lower)  [standard characterization]
    lower=[nu for nu in P if nu!=mu and dominated(nu,mu)]
    # solve <m_rho, P> = 0 for rho in lower  -- characterisation uses orthogonality to all P_rho, rho<mu, i.e. to span{m_rho: rho<mu}
    A=sympy.Matrix([[Gm[idx[r],idx[s]] for s in lower] for r in lower])
    bvec=sympy.Matrix([-Gm[idx[r],idx[mu]] for r in lower])
    sol=A.LUsolve(bvec) if lower else []
    c={mu:sympy.Integer(1)}
    for s,v in zip(lower,sol): c[s]=v
    one=tuple([1]*n)
    scale=sympy.Rational(factorial(n))/c[one]
    return {nu:F(int((c[nu]*scale).p),int((c[nu]*scale).q)) for nu in c}

def pairing_brute(mu, lam, alpha):
    """<Jt_mu^{(alpha)}, s_lam> straight from definition: Jt=alpha^n J^{(1/alpha)}; pair via <m_nu,h_rho>=delta and s_lam=det(h)."""
    n=sum(mu); b=F(1)/F(alpha)
    c=jack_bruteforce(mu,b)
    # s_lam in h basis: Jacobi-Trudi, coefficient of h_rho = signed count
    ell=len(lam); coeff={}
    for w in itertools.permutations(range(ell)):
        sg=1
        for i in range(ell):
            for j in range(i+1,ell):
                if w[i]>w[j]: sg=-sg
        parts=[lam[i]-i+w[i] for i in range(ell)]
        if any(x<0 for x in parts): continue
        rho=tuple(sorted((x for x in parts if x>0),reverse=True))
        coeff[rho]=coeff.get(rho,0)+sg
    return F(alpha)**n*sum(coeff.get(nu,0)*c.get(nu,0) for nu in set(coeff)|set(c))

# ---- the duality route
def h_aX(nmax_parts=None):
    pass

def pairing_dual_kk(k, alpha):
    """<Jt_{(k,k)}, s_{(2^k)}> via duality; J_{(2^k)}^{(alpha)} monomial chain + h-expansion of s_{(k,k)}[alpha X]."""
    alpha=F(alpha); n=2*k
    kap=tuple([2]*k)
    P=P_coeffs(kap, alpha)   # Jack parameter alpha
    J={nu:v*hookfac(kap,alpha) for nu,v in P.items()}   # J = prod(a*arm+leg+1) P
    # h_m[alpha X] restricted to parts<=2 : dict (i,j) -> coeff, h_{2^i 1^j}, i,j counts
    def hpow(m):
        out={}
        for i in range(m//2+1):
            j=m-2*i
            l=i+j
            # number of compositions of m into i twos and j ones = C(i+j,i);  C(alpha,l)
            ca=F(1)
            for t in range(l): ca*= (alpha-t)/(t+1)
            out[(i,j)]=out.get((i,j),0)+comb(i+j,i)*ca
        return out
    def mul(A,B):
        out={}
        for (i,j),x in A.items():
            for (i2,j2),y in B.items():
                out[(i+i2,j+j2)]=out.get((i+i2,j+j2),0)+x*y
        return out
    G={}
    for (A,B,s) in [(hpow(k),hpow(k),1),(hpow(k+1),hpow(k-1),-1)]:
        for key,v in mul(A,B).items(): G[key]=G.get(key,0)+s*v
    tot=F(0)
    for (i,j),v in G.items():
        nu=tuple([2]*i+[1]*j)
        tot+=v*J.get(nu,0)
    return tot

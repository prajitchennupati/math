import sys,json; sys.path.insert(0,'.')
from review_rook import *
from flint import fmpq_poly, fmpz_poly, fmpq
import sympy
def interp(k):
    n=2*k; pts=list(range(1,n+4))   # n+3 points, degree<=n, 2 extra checks
    vals=[pairing_dual_kk(k,a) for a in pts]
    xs=sympy.symbols('x')
    # exact Lagrange via Newton on first n+1 points
    from sympy import Rational, Poly, interpolate
    poly=Poly(interpolate([(a,Rational(v.numerator,v.denominator)) for a,v in zip(pts[:n+1],vals[:n+1])],xs),xs)
    for a,v in zip(pts[n+1:],vals[n+1:]): assert poly.eval(a)==Rational(v.numerator,v.denominator), "degree check"
    return poly
def rook(poly,n):
    # falling factorial coefficients B_k = Delta^k p(0)/k!
    vals=[int(poly.eval(i)) for i in range(n+1)]
    B=[]
    d=vals[:]
    for kk in range(n+1):
        B.append(d[0]//factorial(kk)); assert d[0]%factorial(kk)==0
        d=[d[i+1]-d[i] for i in range(len(d)-1)]
    return B   # B[k] = b_{n-k}
def realroots(B):
    z=sympy.symbols('z')
    P=sympy.Poly(sum(c*z**i for i,c in enumerate(B)),z)
    sqf=sympy.quo(P,sympy.gcd(P,P.diff(z)))
    return P.degree(), sqf.degree(), sympy.Poly(sqf,z).count_roots(), P
if __name__=="__main__":
    ks=[int(x) for x in sys.argv[1:]] or [14]
    for k in ks:
        n=2*k; poly=interp(k); B=rook(poly,n)
        assert all(c>=0 for c in B)
        deg,sdeg,nreal,P=realroots(B)
        print(f"k={k} n={n}: B>=0 integers; deg={deg} squarefree-part deg={sdeg} distinct real roots={nreal}; real-rooted={nreal==sdeg}")
        if k==14:
            print("p coeffs", [int(c) for c in reversed(poly.all_coeffs())])
            print("B_k", B)

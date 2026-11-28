import sys,re,ast; sys.path.insert(0,'.')
from run_main import *
from fractions import Fraction as F
k=14;n=28
poly=interp(k); B=rook(poly,n)
txt=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','verify.out')).read()
ap=ast.literal_eval(re.search(r'coefficients of alpha\^0\.\.alpha\^28\): (\[.*?\])',txt).group(1))
aB=ast.literal_eval(re.search(r'\[4\].*?(\[[0-9, ]+\])',txt).group(1))
mine=[int(c) for c in reversed(poly.all_coeffs())]
mine+= [0]*(29-len(mine))
print("p identical to verify.out:",mine==ap); print("B identical to verify.out:",B==aB)
# Laguerre-type certificate with plain Fractions
x=F(-1,5)
Bv=sum(F(c)*x**i for i,c in enumerate(B)); B1=sum(F(c)*i*x**(i-1) for i,c in enumerate(B) if i>=1); B2=sum(F(c)*i*(i-1)*x**(i-2) for i,c in enumerate(B) if i>=2)
print("B'^2-BB'' at -1/5 <0:", B1*B1-Bv*B2<0, float(B1*B1-Bv*B2))
# sanity: certificate must be >=0 for all small real-rooted cases
for kk in [8,12,13]:
    Bk=rook(interp(kk),2*kk)
    for xx in [F(-1,5),F(-1),F(-3,2),F(-1,10),F(-7,3)]:
        v=sum(F(c)*xx**i for i,c in enumerate(Bk)); v1=sum(F(c)*i*xx**(i-1) for i,c in enumerate(Bk) if i>=1); v2=sum(F(c)*i*(i-1)*xx**(i-2) for i,c in enumerate(Bk) if i>=2)
        assert v1*v1-v*v2>=0
print("certificate nonneg for real-rooted k=8,12,13: OK")

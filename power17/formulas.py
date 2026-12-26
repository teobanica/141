"""Certify the residue formulas by polynomial arithmetic, without dependencies."""
from itertools import combinations, permutations
from math import factorial

p=17
class Poly(dict):
    def __init__(self,x):
        if isinstance(x,int):
            x={():x}
        if isinstance(x,str):
            x={(x,):1}
        super().__init__({k:v%p for k,v in x.items() if v%p})
    def __add__(self,other):
        out=self.copy()
        for k,c in Poly(other).items():
            out[k]=out.get(k,0)+c
        return Poly(out)
    __radd__=__add__
    def __mul__(self,other):
        out={}
        for a,v in self.items():
            for b,w in Poly(other).items():
                k=tuple(sorted(a+b))
                out[k]=out.get(k,0)+v*w
        return Poly(out)
    __rmul__=__mul__
    def __sub__(self,other): return self+(-1)*other
    def __rsub__(self,other): return other+(-1)*self
    def __neg__(self): return (-1)*self

def certify(d):
    # M(r,j) = sum of x^r * tau(x)^j / j!
    D=d+1
    t=int(d==7)
    def M(r,j):
        if r>0:
            r=(r-1)%16+1
        if j==0:
            return Poly(-int(r==16))
        if j==1 and r in (0,1):
            return Poly(0)
        if j==2 and r==0:
            return 9*t-M(D,1)
        return Poly('M(%d,%d)'%(r,j))
    def coeff(k,n):
        # Sum of principal minors by Cauchy--Binet, truncated at degree n.
        result=Poly(0)
        for S in combinations(range(n+1),k):
            N=n-sum(S)
            if N<0:
                continue
            for P in permutations(S):
                sign=(-1)**sum(b<a for i,a in enumerate(P) for b in P[i+1:])
                row=[Poly(sign)]+[Poly(0)]*N
                for i,j in zip(S,P):
                    terms=[M(d*i+j,h)*pow(factorial(i),-1,p) for h in range(N+1)]
                    row=[sum(row[q-h]*terms[h] for h in range(q+1)) for q in range(N+1)]
                result+=row[N]
        return result
    A=lambda q:M(q,1)
    B=lambda q:M(q,2)
    C=lambda q:M(q,3)
    u,w,v,L,h,X=A(d),A(2),A(2*d),A(D),A(2*d+1),B(1)
    fourth=2*u*X+w*v+2*L*L+t*(9-18*L)
    sixth=w*(u*h-L*v)-6*int(d==5)*A(3)*u+t*(8*w*v+4)
    fifth=(-6*(u*C(1)+X*B(d))+6*(L*C(0)+B(0)*B(D))
           -3*(w*B(2*d)+v*B(2))-A(3)*A(3*d)+3*(A(2*D)*(L+B(0))-A(d+2)*h)
           -3*t*(B(D)+C(0))+int(d in (5,13))*A(8))
    assert fourth==-2*coeff(2,4)
    assert sixth==2*coeff(3,6)-9*t*fourth
    assert fifth==6*coeff(2,5)
    print('All three polynomial identities verified for d =',d)

if __name__=='__main__':
    for d in (3,5,7,9,11,13):
        certify(d)

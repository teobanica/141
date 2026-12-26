"""Cyclotomic Hensel computation for the central eigenline, p=17.
Work in Z[w]/Phi_17 with coefficients modulo 17**10. Each division by
pi=w-1 loses at most one pi-adic digit. All h digits, including h=16,
are computed in the same ring. Indices 1..16 correspond to positions 0..15.
"""
from math import comb, factorial
import random
p=17; n=p-1; m=n//2; P=p**10
J=range(n)
def num(a): return (a%P,)+(0,)*(n-1)
zero=num(0); one=num(1)
def combine(A):
    out=[0]*n
    for a,b in A:
        if a:
            for i,x in enumerate(b):out[i]+=a*x
    return tuple(x%P for x in out)
def add(*a):return combine((1,q)for q in a)
def sub(x,y):return tuple((u-v)%P for u,v in zip(x,y))
def mul(x,y):
    if x==zero or y==zero:return zero
    z=[0]*p
    for i,a in enumerate(x):
        if a:
            for j,b in enumerate(y):
                z[(i+j)%p]+=a*b
    return tuple((a-z[-1])%P for a in z[:-1])
def divpi(x,k):
    # Set f+c*Phi divisible by w-1 over Z, then use synthetic division.
    for _ in range(k):
        assert sum(x)%p==0
        c=sum(x)//p; t=0; q=[]
        for a in x:t=(t+c-a)%P;q.append(t)
        x=tuple(q)
    return x
def reduce(x):return sum(x)%p
def order(x,prec):
    for k in range(prec):
        if reduce(x):return k
        x=divpi(x,1)
    return prec
def conj(x):return combine((a,w[-j%p])for j,a in enumerate(x))
def dot(a,b):return add(*(mul(x,y)for x,y in zip(a,b)))
w=[tuple(int(j==k) for j in J)for k in J]+[(P-1,)*n]
pi=sub(w[1],one)
pii=[one]
for j in range(48):pii.append(mul(pii[-1],pi))
lift=[pow(i,p**9,P) for i in range(p)]
assert all(pow(t,p,P)==t for t in lift)
gauss=[divpi(combine((pow(n,-1,P)*pow(lift[i],-a,P),sub(w[i],one))
                      for i in range(1,p)),a)for a in range(1,p)]
assert all(reduce(x)*factorial(i+1)%p==1 for i,x in enumerate(gauss))
def solve(A,b):
    N=len(b);M=[r[:]+[v]for r,v in zip(A,b)]
    for i in range(N):
        j=next(j for j in range(i,N)if M[j][i]%p)
        M[i],M[j]=M[j],M[i]
        h=pow(M[i][i],-1,p); M[i]=[x*h%p for x in M[i]]
        for j in range(N):
            if i==j:continue
            M[j]=[(x-M[j][i]*y)%p for x,y in zip(M[j],M[i])]
    return [r[-1]for r in M]
def compute(x,y,phase,j=8,prec=18):
    assert x[0]==y[0]==phase[0]==0 and 1<=j<=8 and 1<=prec<=40
    powers=[[pow(t,i,P)for i in range(p)] for t in lift]
    M=[[combine((powers[b][l]*powers[a][k],w[h])for a,b,h in zip(x,y,phase))
        for k in range(1,p)] for l in range(p)]
    K=[[mul(mul(gauss[a],M[a+1][c]),pii[max(c+1-j,0)])for c in J]for a in J]
    U=[[reduce(t)for t in r]for r in K]
    idx=j-1
    b=solve([r[:idx]for r in U[:idx]],[-r[idx] for r in U[:idx]])+[1]
    lam=sum(h*t for h,t in zip(b,U[idx]))%p
    assert lam
    for a in range(j,n):
        b.append(sum(h*t for h,t in zip(b,U[a]))*pow(lam,-1,p)%p)
    D=[[(-b[a] if a>=idx else 0) if c==idx else
        U[a][c]-(lam if a==c and a>=idx else 0)for c in J]for a in J]
    b=list(map(num,b)); L=num(lam)
    def residual():
        return [sub(dot(r,b),mul(mul(L,b[a]),pii[max(idx-a,0)]))for a,r in enumerate(K)]
    for s in range(1,prec):
        v=solve(D,[-reduce(divpi(a,s))for a in residual()])
        L=add(L,combine([(v[idx],pii[s])]))
        v[idx]=0
        b=[add(t,combine([(z,pii[s])]))for t,z in zip(b,v)]
    assert all(order(a,prec)==prec for a in residual())
    F=[mul(t,pii[max(c-idx,0)])for c,t in enumerate(b)]
    return L,order(dot(M[0],F),prec)
def test(y,h):
    X=list(range(17))
    # Extra precision also checks the norm defect through pi^36.
    L,u=compute(X,y,h,prec=36)
    R,v=compute(y,X,h,prec=18)
    assert order(sub(L,R),18)==18 and min(u,18)==v
    a=mul(pii[m],L)
    defect=sub(mul(a,conj(a)),num(p))
    assert order(defect,52)==16+2*v
    return v
if __name__=="__main__":
    rng=random.Random(20261226);X=list(range(17))
    ys=[X]
    while len(ys)<3:
        y=[0]+rng.sample(X[1:],16)
        if sum(i*t for i,t in enumerate(y))%17:continue
        M=[[sum(pow(x,a,p)*pow(z,b,p)for x,z in zip(X,y))%p for a in range(1,9)]for b in range(1,9)]
        try:
            for k in (7,8):solve([r[:k]for r in M[:k]],[0]*k)
        except StopIteration:continue
        ys.append(y)
    # These are sample tests, never a census of all phase functions.
    for y in ys[1:]:
        print(y)
        for d in (0,2,5,7):
            h=[0]*17 if d==0 else [pow(i,d,p) for i in X]
            print("degree",d,"central order capped at 18",test(y,h))

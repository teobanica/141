from math import factorial
from random import Random
import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"flags"))
from check import basis
p=17
n=p-1
rng=Random(170017)
I=range(1,p)
factor=[pow(factorial(i),-1,p) for i in range(p)]
def inverse(A):
    N=len(A)
    a=[r+[int(i==j) for j in range(N)] for i,r in enumerate(A)]
    for j in range(N):
        k=next(k for k in range(j,N) if a[k][j]%p)
        a[j],a[k]=a[k],a[j]
        h=pow(a[j][j],-1,p)
        a[j]=[h*b%p for b in a[j]]
        for k in range(N):
            if k!=j:a[k]=[(u-a[k][j]*v)%p for u,v in zip(a[k],a[j])]
    return [r[N:] for r in a]
def mul(A,x):return [sum(b*c for b,c in zip(r,x))%p for r in A]
def order(x,y,tau,j,second=False):
    def M(a,b,h):
        return sum(pow(v,a,p)*pow(u,b,p)*pow(w,h,p)
                   for u,v,w in zip(x,y,tau))*factor[h]%p
    # Normalize f_j=1. Solve (g_a M_ab - delta_ab*lambda)f_b = 0
    # after dividing row a by t^min(a,j). Terms through order three suffice.
    power=4
    K=[[[M(a,b,h)*factor[a]%p for b in I] for a in I] for h in range(power)]
    L=[[M(0,b,h) for b in I] for h in range(power)]
    f=[[0]*n for h in range(power)]
    f[0][j-1]=1
    f[0][:j-1]=mul(inverse([r[:j-1] for r in K[0][:j-1]]),
                    [-r[j-1] for r in K[0][:j-1]])
    lam=[0]*power
    lam[0]=mul(K[0],f[0])[j-1]
    assert lam[0]
    def R(h,a):
        r=h-max(a-j,0)
        t=h-max(j-a,0)
        return (sum(sum(b*c for b,c in zip(K[l][a-1],f[r-l])) for l in range(r+1))
                -sum(lam[l]*f[t-l][a-1] for l in range(t+1)))%p
    J=[[(-f[0][a-1] if a>=j else 0) if b==j else
        ((K[0][a-1][b-1] if a<=j else 0)-(lam[0] if a==b and a>=j else 0))%p
        for b in I] for a in I]
    J1=inverse(J)
    assert not any(R(0,a) for a in I)
    for h in range(1,power):
        v=mul(J1,[-R(h,a) for a in I])
        lam[h]=v[j-1];v[j-1]=0
        f[h]=v
        assert not any(R(h,a) for a in I)
    if second:
        terms=[sum(sum(b*c for b,c in zip(L[l],f[h-l])) for l in range(h+1))%p for h in range(4)]
        return terms,f[0],lam[0]*factorial(j)%p
    q=next(h for h in range(power) if
        sum(sum(b*c for b,c in zip(L[l],f[h-l])) for l in range(h+1))%p)
    return q,lam

def evalf(X,t):
    return sum(a*pow(t,j+1,p) for j,a in enumerate(X))%p
x=list(range(p))
def pair(x,y):
    return sum(a*b for a,b in zip(x,y))%p
def solve(x,y,j):
    b=[[sum(pow(v,a,p)*pow(u,l,p) for u,v in zip(x,y))%p for l in range(1,j+1)] for a in range(1,j)]
    return mul(inverse([r[:-1] for r in b]),[-r[-1]for r in b])+[1]
def test(x,y):
    X=[None,[1],[0,1]]+[solve(x,y,j) for j in range(3,10)]
    Y=[None,[1],[0,1]]+[solve(y,x,j) for j in range(3,10)]
    A=[None]+[[evalf(X[j],i)for i in x]for j in range(1,10)]
    B=[None]+[[evalf(Y[j],i)for i in y]for j in range(1,10)]
    h=[None]+[pair(A[j],B[j])for j in range(1,10)]
    for j in range(3,9):
        u=[0]+[rng.randrange(p)for i in range(7)]+[0,0]
        v=[0]+[rng.randrange(p)for i in range(7)]+[0,0]
        v[j]=0
        if j==5:u[6]=u[7]=v[3]=v[4]=v[6]=v[7]=0
        U=[sum(u[k]*A[k][i]for k in range(1,8))%p for i in x]
        V=[sum(v[k]*B[k][i]for k in range(1,j))%p for i in x]
        W=[sum(v[k]*B[k][i]for k in range(j+1,8))%p for i in x]
        tau=[(a+b+c)%p for a,b,c in zip(U,V,W)]
        r,_,lam=order(x,y,tau,j,True)
        value=pair(A[j],[(a+c)**2-b*b for a,b,c in zip(U,V,W)])
        value+=2*h[j]*X[j][-2]*v[j-1]*pow(j,-1,p)
        if j==8:value+=2*Y[9][-2]*u[7]*pow(9,-1,p)
        else:value-=2*h[j+1]*Y[j+1][-2]*v[j+1]*pow(j+1,-1,p)
        assert r[0]==r[1]==0 and (2*r[2]-value)%p==0 and lam==h[j]
        if j==5:
            value=(pair(A[5],[a**3+b**3 for a,b in zip(U,V)])*pow(6,-1,p)
                +Y[6][-2]*u[5]**2*pow(12,-1,p)-h[5]*X[5][-2]*v[2]**2*pow(10,-1,p))
            assert r[2]==0 and (r[3]-value)%p==0
for _ in range(4):
    while True:
        y=[0]+rng.sample(list(I),n)
        if pair(x,y):continue
        d,f,*_=basis(y)
        if all(set(f[:a])==set(range(2*d+1-a,2*d+1)) for a in range(2,d+1)):break
    test(x,y)
print('24 simultaneous second residues and four third residues verified')

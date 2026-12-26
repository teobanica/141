"""Check the quadratic residue formula directly from characteristic coefficients.
All powers are computed by closed walks over the cyclic group ring.
No Vandermonde interpolation or factorization of the kernel is used here.
"""
import random
from math import comb, factorial, prod
rng=random.Random(722421)
def conv(x,y,p):
    out=[0]*p
    for i,u in enumerate(x):
        for j,v in enumerate(y):
            out[(i+j)%p]+=u*v
    return out
def det(a,p):
    out=1
    for i in range(len(a)):
        k=next((k for k in range(i,len(a)) if a[k][i]%p),None)
        if k is None:return 0
        if i!=k:
            a[i],a[k]=a[k],a[i]
            out=-out
        out=out*a[i][i]%p
        for k in range(i+1,len(a)):
            q=a[k][i]*pow(a[i][i],-1,p)%p
            a[k]=[(u-q*v)%p for u,v in zip(a[k],a[i])]
    return out%p
def factor(j,z,p):
    return sum(comb(2*i,i)*pow(z,i,p) for i in range(j+1))%p
def test(p,r,A,B,L,M,C):
    R=range(p)
    U=[[(i*y+A*i*i+B*y*y+L*i+M*y+C)%p for y in r] for i in R]
    e=[[1]+[0]*(p-1)];tr=[None]
    power=[[[int(i==j and not t) for t in R] for j in R] for i in R]
    for k in range(1,p//2):
        # Matrix multiplication in Z[X]/(X^p-1).
        power=[[[sum(power[i][l][(t-U[l][j])%p] for l in R)
                 for t in R] for j in R] for i in R]
        tr.append([sum(power[i][i][t] for i in R) for t in R])
        val=[0]*p
        for j in range(1,k+1):
            v=conv(e[k-j],tr[j],p)
            val=[a+(-1)**(j-1)*b for a,b in zip(val,v)]
        assert all(v%k==0 for v in val)
        e.append([v//k for v in val])
        h=k*(k+1)//2
        q=[sum(comb(s,i)*(e[k][s]-e[k][-1]) for s in range(i,p-1)) for i in range(p-1)]
        for i,u in enumerate(q):
            level=i
            while level<h:
                assert u%p==0
                u//=p
                level+=p-1
            if level==h:
                # p/pi^(p-1) = -1 modulo pi.
                got=(-1)**((h-i)//(p-1))*u%p
        J=range(1,k+1)
        b=[[sum(pow(x,j,p)*pow(y,i,p) for x,y in enumerate(r))%p for j in J] for i in J]
        assert got*prod(factorial(j) for j in J)%p==det(b,p)*factor(k//2,A*B,p)%p
if __name__=='__main__':
    assert [[x for x in range(17) if not factor(k,x,17)] for k in (1,2,3)]==[[8],[],[10]]
    for p in (5,7,11,13,17,19):
        for a in range(8):
            r=list(range(p));rng.shuffle(r)
            args=[rng.randrange(p) for _ in range(5)]
            if a==0:args[:2]=[p//2,p//2]
            if a in (1,2) and p==17:args[:2]=[1,8 if a==1 else 10]
            test(p,r,*args)
        print('Quadratic residues verified for 8 kernels at',p)

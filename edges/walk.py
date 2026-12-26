"""Direct cyclic group-ring tests of the separated phase theorem.
This reuses the group ring walk recurrence in quad17/residue.py. No minor
of the kernel or interpolation matrix is used to compute e_k.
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
def walk(p,r,u,v,K=8):
    D=len(u)-1;E=len(v)-1
    def f(x,c):return sum(a*x**j for j,a in enumerate(c))%p
    R=range(p)
    U=[[(i*y+f(i,u)+f(y,v))%p for y in r] for i in R]
    e=[[1]+[0]*(p-1)];tr=[None]
    power=[[[int(i==j and not t) for t in R] for j in R] for i in R]
    for k in range(1,K+1):
        # Matrix multiplication in Z[X]/(X^p-1).
        power=[[[sum(power[i][l][(t-U[l][j])%p] for l in R)
                 for t in R] for j in R] for i in R]
        tr.append([sum(power[i][i][t] for i in R) for t in R])
        val=[0]*p
        for j in range(1,k+1):
            product=conv(e[k-j],tr[j],p)
            val=[a+(-1)**(j-1)*b for a,b in zip(val,product)]
        assert all(v%k==0 for v in val)
        e.append([v//k for v in val])

    return e
def check(y,u,v):
    p=17
    e=walk(p,y,u,v)
    m=[[sum(pow(t,a,p)*pow(i,b,p) for i,t in enumerate(y))%p for b in range(9)]for a in range(9)]
    def minor(k,i,j):
        I=list(range(1,k))
        return det([[m[a][b] for b in I+[j]] for a in I+[i]],p)
    def d(k):return minor(k,k,k)
    def pair(k,V,U):
        return sum(c*a*minor(k,k+i,k+j)for i,c in enumerate(V)for j,a in enumerate(U))
    def residue(k,l,want):
        h=k*(k-1)//2+l
        for i in range(16):
            q=sum(comb(s,i)*(e[k][s]-e[k][-1]) for s in range(i,p-1))
            while i<h:
                assert q%17==0,(k,l,i,q)
                q=-q//17
                i+=16
            if i==h:
                q=q*prod(factorial(i)for i in range(k))%p
                assert q==want%p,(len(v)-1,k,l,q,want%p,y,u,v)
        return 1
    L,E,C,A=u[1:]
    M,F,D,B=(v+[0,0])[1:5]
    z=15*(A**4+B**4)
    X=[A*E+9*C*C,A*C,9*A*A];Y=[B*F+9*D*D,B*D,9*B*B]
    tests=residue(3,2,pair(3,[D,B],[C,A]))
    if B:
        tests+=residue(4,2,A*B*d(4))
        tests+=residue(5,3,A*B*d(5)*7)
    elif D:
        tests+=residue(4,3,13*C*D*d(4)-A*pair(4,[D*M+9*F*F,D*F,9*D*D],[1]))
    else:
        tests+=residue(4,3,-A*9*F*F*d(4))
    for k in (6,7,8):
        ans=z*d(k-1)+pair(k,Y[k-6:],X[k-6:])
        if k==6:ans+=pow(30,-1,17)*A*B*d(6)
        tests+=residue(k,4,ans)
    return tests
if __name__=='__main__':
    count=0
    for z in range(8):
        r=list(range(17));rng.shuffle(r)
        def pol(d):return [rng.randrange(17)for _ in range(d)]+[rng.randrange(1,17)]
        for j in (2,3,4):count+=check(r,pol(4),pol(j))
    print("Exact quartic coefficient comparisons:",count)

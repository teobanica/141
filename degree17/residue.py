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
def test(p,r,u,v,K):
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

        if k!=K:continue
        h=k*(k-1)//2
        if E<=1:
            h+=k
            den=prod(factorial(j) for j in range(1,k+1))
            num=1
        else:
            assert k%D==k%E==0 and k*(min(D,E)+max(D,E))<(p-1)*min(D,E)
            h+=k//D+k//E
            den=factorial(k//D)*factorial(k//E)*prod(factorial(j) for j in range(k))
            num=(-u[D])**(k//D)*(-v[E])**(k//E)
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

        delta=det(b,p)
        assert got*den%p==delta*num%p, (p,r,D,E,k,got,den,delta,num)
        return delta!=0
if __name__=="__main__":
    cases=[(11,3,1,3),(11,3,3,3),(13,4,4,4),(17,4,2,4),
           (17,3,1,4),(17,3,2,6),(17,3,3,6),(17,4,1,4),
           (17,5,1,3),(17,5,5,5),(23,6,3,6),(19,4,2,4),(23,3,2,6)]
    ntests=0
    for p,D,E,k in cases:
        count=0
        for i in range(6):
            r=list(range(p))
            while True:
                if i or (D*k==p-1 and E==1):rng.shuffle(r)
                if E>1 or D*k<p-1:break
                assert D*k==p-1
                block=[[sum(pow(y,j,p)*pow(x,l,p) for x,y in enumerate(r))%p
                        for l in range(1,k)] for j in range(1,k)]
                if not det(block,p):break
            def poly(d):return [rng.randrange(p) for j in range(d)]+[rng.randrange(1,p)]
            count+=test(p,r,poly(D),poly(E),k)
            ntests+=1
        assert count>0
        print("p, D, E, k =",p,D,E,k,"verified 6 kernels, nonzero residues:",count)
    print(ntests,"separated phase checks passed")

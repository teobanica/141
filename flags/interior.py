"""Check the predicted orders in the six quartic cases at 17.
Use w = exp(t) in F_17[t]/t^16. All row divisions cost at most eight
powers of t. This checks residue calculations, not the general proof."""
from math import factorial
from random import Random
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
        terms=[sum(sum(b*c for b,c in zip(L[l],f[h-l])) for l in range(h+1))%p for h in range(3)]
        return terms,f[0],lam[0]*factorial(j)%p
    q=next(h for h in range(power) if
        sum(sum(b*c for b,c in zip(L[l],f[h-l])) for l in range(h+1))%p)
    return q,lam

def check():
    tests=0
    for _ in range(4):
        while True:
            y=[0]+rng.sample(list(I),n)
            if sum(a*b for a,b in enumerate(y))%p:continue
            d,f,*_=basis(y)
            if all(set(f[:a])==set(range(2*d+1-a,2*d+1)) for a in range(2,d+1)):break
        x=list(range(p))
        for D,E,j in [(2,2,4),(3,2,6),(3,3,3),(4,2,4),(4,3,8),(4,4,4)]:
            def phase(u,d):
                c=[rng.randrange(p) for _ in range(d)]+[rng.randrange(1,p)]
                return [sum(a*pow(t,j,p) for j,a in enumerate(c))%p for t in u]
            tau=[(a+b)%p for a,b in zip(phase(x,D),phase(y,E))]
            l,w=order(x,y,tau,j);r,W=order(y,x,tau,j)
            assert w==W and l==min((n-j)/D,j/E) and r==min((n-j)/E,j/D)
            tests+=1
        for j in range(3,8):
            for e in range(2,j):
                # Test on arbitrary phases, with no finite order assumed.
                U=[0]+[rng.randrange(p) for l in range(7)]
                V=[0]+[rng.randrange(p) for l in range(e-1)]+[rng.randrange(1,p)]
                def apply(c,t):return sum(a*pow(t,b,p)for b,a in enumerate(c))%p
                u=[apply(U,i)for i in x];v=[apply(V,i)for i in y]
                tau=[(a+b)%p for a,b in zip(u,v)]
                coeff,X,w=order(x,y,tau,j,True)
                value=sum(apply([0]+X,i)*(a*a-b*b) for i,a,b in zip(x,u,v))
                if e==j-1:value+=2*w*X[j-2]*V[-1]*pow(j,-1,p)
                assert coeff[:2]==[0,0] and (2*coeff[2]-value)%p==0
    print("17: 60 independent second residues checked")
    print("17:",tests,"paired eigenvector expansions checked")
if __name__=='__main__':check()

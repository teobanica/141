"""Independent closed-walk verification of the divisible-degree formula."""
from walk import walk,det,rng,comb,prod,factorial
def check(p,D,E):
    n=p-1;m=n//2;v=n//D
    assert D*v==n and 1<=E<D and D>=3
    indices=[k for k in range(1,m+1)if k*min(D*E,D+E)>v*D*E]
    if not indices:return 0,0
    y=list(range(p));rng.shuffle(y)
    def poly(d):return [0]+[rng.randrange(p)for _ in range(d-1)]+[rng.randrange(1,p)]
    u=poly(D);z=poly(E)
    e=walk(p,y,u,z,m)
    good=0
    for k in indices:
        r=(k-1)//D; h=k*(k-1)//2+v
        d=det([[sum(pow(t,a,p)*pow(x,b,p)for x,t in enumerate(y))%p
                 for b in range(1,k)]for a in range(1,k)],p)
        want=(-1)**(r+1)*comb(v-1,r)*u[-1]**v*d*pow(factorial(v),-1,p)%p
        for i in range(n):
            q=sum(comb(s,i)*(e[k][s]-e[k][n])for s in range(i,n))
            while i<h:
                assert q%p==0
                q=-q//p;i+=n
            if i==h:
                got=q*prod(factorial(j)for j in range(k))%p
                assert got==want,(p,D,E,k,got,want)
        good+=int(want!=0)
    return len(indices),good
if __name__=="__main__":
    a=b=0
    for p in (7,11,13,17,19):
        for D in range(3,p):
            if (p-1)%D:continue
            for E in sorted({1,2,D-1}):
                n,g=check(p,D,E)
                a+=n;b+=g
    print("Divisor formula checks",a,"nonzero",b)
    assert b>0

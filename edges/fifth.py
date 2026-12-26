from walk import walk,det,rng,comb,prod,factorial
def check5(y,u,v):
    p=17
    e=walk(p,y,u,v)
    m=[[sum(pow(t,a,p)*pow(i,b,p) for i,t in enumerate(y))%p for b in range(11)]for a in range(9)]
    def minor(k,b=0,r=0,flip=False):
        return det([[m[j][i] if flip else m[i][j]for j in [r if t==b else t for t in range(1,k+1)]]for i in range(1,k+1)],p)
    def res(k,l,want):
        h=k*(k-1)//2+l
        for i in range(16):
            q=sum(comb(s,i)*(e[k][s]-e[k][-1]) for s in range(i,p-1))
            while i<h:
                assert q%17==0,(k,l,i,q)
                q=-q//17
                i+=16
            if i==h:
                q=q*prod(factorial(j)for j in range(k))%p
                assert q==want%p,(len(v)-1,k,l,q,want%p,y,u,v)
        return 1
    w=[sum(a*b for i,a in enumerate(u)for j,b in enumerate(u)if i+j==k)for k in range(11)]
    t=[sum(a*b for i,a in enumerate(u)for j,b in enumerate(w)if i+j==k)for k in range(16)]
    R=sum(w[i]*w[16-i]for i in range(6,11))
    n=0
    if len(v)==3:
        h=-R*minor(4)+4*sum(t[16-b]*u[r]*minor(4,b,r) for b in range(1,5) for r in range(1,6))
        A=u[5];F=v[2];M=v[1]
        n+=res(5,4,h*pow(24,-1,17)+A*(9*F*F*M*minor(5)+3*F**3*minor(5,5,6,True))-u[4]*F**2*minor(5)*pow(10,-1,17))
    if len(v)<3:
        for k in (4,5):
            h=-R*minor(k-1)+4*sum(t[16-b]*u[r]*minor(k-1,b,r) for b in range(1,k) for r in range(1,6))
            if k==4:h+=minor(4)
            n+=res(k,4,h*pow(24,-1,17))
    else:
        n+=res(4,3,-9*v[2]**2*(u[4]*minor(4)+u[5]*minor(4,4,5)))
    for k in range(6,9):
        h=R*minor(k-1)-2*sum(w[16-b]*w[r]*minor(k-1,b,r) for b in range(6,k)for r in range(2,11))
        if k==6:h+=2*pow(3,-1,17)*u[5]**3*minor(5,5,6,True)
        n+=res(k,4,h*15)
    return n
if __name__=='__main__':
    count=0
    for z in range(12):
        r=list(range(17));rng.shuffle(r)
        def pol(d):return [0]+[rng.randrange(17)for _ in range(d-1)]+[rng.randrange(1,17)]
        for j in (1,2):count+=check5(r,pol(5),pol(j))
    print("Exact quintic coefficient comparisons:",count)

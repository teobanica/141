"""Simultaneous flags in the phase space. Standard Python 3.9+, no packages."""
from functools import lru_cache
from itertools import product
from collections import Counter

def basis(y):
    p=len(y)
    d=p//2-1
    n=2*d+1
    x=list(range(p))
    def mul(u,v):
        return [a*b%p for a,b in zip(u,v)]
    def scale(u,b):
        return [a*b%p for a in u]
    def sub(u,v,k):
        return [(a-k*b)%p for a,b in zip(u,v)]
    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))%p
    assert y[0]==0 and sorted(y)==x and not dot(x,y)
    xp=[[pow(a,i,p) for a in x] for i in range(1,n+1)]
    yp=[[pow(a,i,p) for a in y] for i in range(1,n+1)]
    # Reduce Y in the X power basis, keeping the highest available pivot.
    W=[None]*n
    perm=[]
    for v in yp:
        for i in range(n-1,-1,-1):
            c=-dot(v,xp[n-i-1])%p
            if not c:continue
            if W[i] is None:
                perm.append(i)
                W[i]=scale(v,pow(c,-1,p))
                break
            v=sub(v,W[i],c)
    assert len(perm)==n and all(perm[i]+perm[n-i-1]==n-1 for i in range(n))
    # Orthogonalize the opposite pairs, retaining both flags.
    inv=[perm.index(i) for i in range(n)]
    for i in range(d):
        j=n-1-i
        e=W[i]
        v=scale(W[j],pow(dot(e,W[j]),-1,p))
        for t in range(i+1,j+1):
            if dot(W[t],v):assert inv[t]>inv[i]
        W[j]=sub(v,e,dot(v,v)*pow(2,-1,p))
        for t in range(i+1,j):
            W[t]=sub(W[t],e,dot(W[t],v))
    h=dot(W[d],W[d])
    assert h
    assert all(dot(W[i],W[j])==((h if i==d else 1) if i+j==n-1 else 0)
               for i in range(n) for j in range(n))
    b=mul(x,y)
    return d,tuple(perm[:d]),tuple(dot(b,v) for v in W),h*pow(2,-1,p)%p,dot(b,b)*pow(2,-1,p)%p

def cells(d,f,start):
    cuts=[]
    pairs=set()
    for r in range(start,d+1):
        F=set(range(r))
        G=set(f[:r])
        a=F-{2*d-j for j in G}
        b=G-{2*d-j for j in F}
        if not a:cuts.append(r)
        if len(a)==1:pairs.add(tuple(sorted([2*d-a.pop(),2*d-b.pop()])))
    return cuts,pairs

@lru_cache(None)
def count_generic(p,perm):
    # Delta_2 nonzero. Both coordinates of each remaining pair can be
    # absent, singly present or both present.
    d=p//2-1
    cuts,pairs=cells(d,perm,2)
    assert cuts[0]==2
    total=0
    for mask in product(range(4),repeat=d-2):
        F=set()
        for i,t in enumerate(mask,2):
            if t&1:F.add(i)
            if t&2:F.add(2*d-i)
        if any(a in F and b in F for a,b in pairs):continue
        match=(p-1)**sum(t!=0 for t in mask)
        for i,j in zip(cuts,cuts[1:]):
            h=mask[i-2:j-2].count(3)
            match*=((p-1)**h+(p-1)*(-1)**h)//p
        match*=(p-1)**mask[cuts[-1]-2:].count(3)
        total+=match
    return total*p*(p-1)

def count_any(y):
    p=len(y)
    d,f,L,h,c=basis(y)
    if set(f[:2])=={2*d,2*d-1}:
        return count_generic(p,f)
    cuts,pairs=cells(d,f,1)
    # Inclusion-exclusion expands 1_{uv=0} as 1_{u=0}+1_{v=0}-1_{u=v=0}.
    coeff=Counter({0:1})
    for i,j in pairs:
        nxt=Counter()
        for m,k in coeff.items():
            nxt[m|1<<i]+=k
            nxt[m|1<<j]+=k
            nxt[m|1<<i|1<<j]-=k
        coeff=nxt
    @lru_cache(None)
    def block(a,b,mask,last,first):
        # Q=sum uv+h*z^2 and linear term L. First block contributes Q+L.
        # Later blocks independently impose Q=0 and contribute L.
        if not first: assert a in cuts
        steps=[]
        for i in range(a,b):
            j=2*d-i
            steps.append((i,j))
        if last:steps.append((d,d))
        # Exact group ring of F_p, recording the output. Impose Q=0
        # via a second coordinate on all but the initial free block.
        v=Counter({(0,0):1})
        for i,j in steps:
            layer=Counter()
            for x in ([0] if mask>>i&1 else range(p)):
                for z in ([0] if i==j or mask>>j&1 else range(p)):
                    q=h*x*x if i==j else x*z
                    t=L[i]*x+L[j]*z
                    layer[(0,(t+q)%p) if first else (q%p,t%p)]+=1
            w=Counter()
            for (x,z),k in v.items():
                for (X,Z),t in layer.items():
                    w[(x+X)%p,(z+Z)%p]+=k*t
            v=w
        return tuple(v[0,j] for j in range(p))
    total=0
    for mask,k in coeff.items():
        if not k:continue
        vals=[1]+[0]*(p-1)
        for s,(a,b) in enumerate(zip([0]+cuts,cuts+[d])):
            fl=sum((1<<i)+(1<<(2*d-i)) for i in range(a,b))
            t=block(a,b,mask&fl,s==len(cuts),s==0)
            vals=[sum(vals[(i-j)%p]*t[j] for j in range(p)) for i in range(p)]
        total+=k*vals[-c%p]
    return total

def check13(reps,baseline):
    rows=list(open(baseline))
    count=0;total=extra=0;skip=[]
    for i,line in enumerate(open(reps)):
        y=list(map(int,line.split()[:13]))
        j,w,h,*_=map(int,rows[i].split())
        assert i==j
        n=count_any(y)
        if h==676067041:
            extra+=n;skip.append(i)
        else:
            assert n==h,(i,n,h,line)
            count+=1;total+=n
    assert (count,total,len(skip),extra)==(10008,71303748932,18,96106936731)
    print("13:",count,"triangular orbits matched, total",total)
    print("13:",len(skip),"direct orbits, predicted phase total",extra)
    print("Direct orbit indices",skip)

if __name__=='__main__':
    import sys
    if len(sys.argv)>2:check13(sys.argv[1],sys.argv[2])

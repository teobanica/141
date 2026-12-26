"""Recheck signed counts by unnormalized closed walks through trace eight."""
from math import comb
from pathlib import Path
from collections import Counter
def parse(s):
    assert len(s)==34
    r=tuple(int(s[j:j+2]) for j in range(0,34,2))
    assert max(r)<17
    return r
def trace(y,b):
    R=range(17)
    assert sorted(y)==list(R)
    H=[[(b[j]+(i-j)*y[j])%17 for j in R]for i in R]
    A=[[[int(i==j and not v)for v in R]for j in R]for i in R]
    for k in range(1,9):
        A=[[[sum(A[i][l][(v-H[l][j])%17]for l in R)for v in R]for j in R]for i in R]
        B=[sum(A[i][i][v]for i in R)for v in R]
        vals=[]
        for a in range(16):
            c=sum(comb(v,a)*(B[v]-B[16])for v in range(a,16))
            if not c:continue
            t=a
            while c%17==0:c//=17;t+=16
            vals.append(t)
        if vals and min(vals)<8*k:return k,min(vals)
    return 9,0
def hits(f):
    return [tuple(map(parse,s.split()[1:])) for s in Path(f).read_text().splitlines() if s.startswith("hit ")]
if __name__=='__main__':
    import sys
    rows=hits(sys.argv[1] if len(sys.argv)>1 else "hits.txt")
    stats=Counter(trace(y,b) for y,b in sorted(set(rows)))
    print("representations, distinct pairs, distinct graphs",len(rows),len(set(rows)),len({y for y,b in rows}))
    print("first failing trace and valuation",sorted(stats.items()))
    assert all(3<=k<=8 for k,v in stats)

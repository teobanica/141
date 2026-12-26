from itertools import product
from collections import Counter
p=17; a=p-1; P=2*p-1
def assignments(D):
    for s in product(range(-1,2),repeat=D-3):
        u={2,D}|{i for i,t in enumerate(s,3) if t==1}
        v={2}|{i for i,t in enumerate(s,3) if t==-1}
        weight=a**(len(u)+len(v)-3)
        yield u,v,weight
def cap(u,v):
    diff=min([j-i for j in u for i in v if i<j]or[p])
    return diff if diff<3 else p
out=Counter()
for u,v,w in assignments(7):
    e=max(v)
    if e==6:continue
    out[7,e]+=w*(int(e==5)+cap(u,v))
out[7,6]=a*P**2*(2*(P-2)+4*2)
for u,v,w in assignments(6):
    e=max(v)
    if e<=3:
        if 4 in u:continue
        out[6,e]+=w*p
    if e==4:
        out[6,e]+=w*p
    if e==5:
        out[6,e]+=w*cap(v,u)
# e=4, v4 nonzero and u4 zero; Q fixes u3 (or u3=0,v3 nonzero).
# v3 arbitrary =0 -> u3 determined, cap(v,u) ≤2 since u2,v4 present.
# v3 nonzero -> u3=0, cap(v,u)=1.
out[5,4]=a*((a-1)+2+a*a)
out[5,3]=2*a*p
out[5,2]=7
print({t:2*a*k for t,k in out.items()},sum(out.values())*2*a)
for D in (5,6,7):
 print(D,sum(k for t,k in out.items() if t[0]==D)*2*a)
assert sum(out.values())*2*a==74994976

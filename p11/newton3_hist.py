from itertools import combinations_with_replacement as cr
from math import factorial, prod
from collections import Counter
from random import Random
rng=Random(1126)
for p in (5,7,11):
 m=(p-1)//2
 powers=[[pow(x,i,p) for x in range(p)] for i in range(1,m)]
 allowed=set()
 for b in cr(range(p),p):
  if all(sum(row[x] for x in b)%p==0 for row in powers):
   allowed.add(b)
 target={tuple(range(p))}
 for a in range(p):
  target.add(tuple([a]*p))
  for y in [1,p-1]:
   side=[(x+a)%p for x in range(1,p) if pow(x,m,p)==y]
   target.add(tuple(sorted([a]+side*2)))
   target.add(tuple(sorted([a]*(m+1)+side)))
 assert allowed == target
 diag=sum(factorial(p-1)*p//prod(factorial(k) for k in Counter(b).values()) for b in target)//p
 print("p",p,"all trace histograms",len(allowed),"normalized diagonals",diag)
 s=list(range(p))
 choices=list(sorted(allowed))
 for _ in range(300):
  rng.shuffle(s)
  while sum(i*s[i] for i in range(p))%p:rng.shuffle(s)
  b=list(rng.choice(choices))
  rng.shuffle(b)
  A=sum(i*i*s[i] for i in range(p))%p
  B=sum(i*s[i]*s[i] for i in range(p))%p
  X=sum(i*b[i] for i in range(p))%p
  Y=sum(s[i]*b[i] for i in range(p))%p
  e=sum((b[i]+b[j])**3-(b[i]+b[j]-(i-j)*(s[i]-s[j]))**3 for i in range(p) for j in range(i))
  assert (e+3*(2*(X-A)*(Y-B)+A*B))%p==0
 print("cubic checks",300)
p=11
candidate=set()
for d in [3,7]:
 for b in range(p):
  for c in range(1,p):
   for t in range(p):
    candidate.add(tuple((c*pow(i+b,d,p)+t)%p for i in range(p)))
assert len(candidate)==2420
print("distinct cubic and inverse cubic permutations",len(candidate))

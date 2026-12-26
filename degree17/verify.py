"""Aggregate tests on the exhaustive output. The CPU replay is separate."""
from pathlib import Path
from math import factorial
from hashlib import sha256
import sys
def lines(f):return Path(f).read_text().strip().splitlines()
table=lines("graphs.txt")
assert len(table)==65
H={int(row[0]):tuple(map(int,row[1:])) for row in (z.split() for z in table[:-1])}
assert sorted(H)==list(range(0,128,2))
assert all(u<=v<=544*u for u,v in H.values())
assert sum(v for u,v in H.values())==76922108913==20922813624336//272
assert sum(u for u,v in H.values())==141425168
assert H[126]==(92560579,50347853888)
assert table[-1]=="total 76922108913 reps 141425168 weight 76922108913 saved 9022268"
def zeros(mask):return sum(u for k,(u,v) in H.items() if k&mask==0)
assert zeros(14)+zeros(32)-zeros(46)==9022268
assert [zeros(i) for i in [14,32,36]]==[218158,8818521,577006]
jobs=[2*(zeros(14)-1),2*(zeros(32)-1),16*(zeros(36)-1)]
total=0
rows=lines("cubic.txt")
assert len(rows)==3
for k,z in enumerate(rows):
    a=list(map(int,z.split()))
    assert len(a)==13 and a[0]==k and a[1]==jobs[k] and not any(a[6:])
    assert 0<a[2]<=jobs[k]*[272,4352,4624][k]
    if k==0:assert a[2]==272*jobs[0]
    assert 289*a[2]>=a[3]>=a[4]>=a[5]>0 and a[3]%17==0
    total+=a[5]
q=list(map(int,Path('quartic.txt').read_text().split()))
assert q[:2]==[jobs[0],jobs[0]*16*17*17] and len(q)==6
assert 289*q[1]>=q[2]>=q[3]>=q[4]>q[5]==0 and q[2]%17==0
assert total==37352219 and total+q[4]==42190706
sample=bytes(map(int,Path('sample.in').read_text().split()))
assert len(sample)==64*17
if len(sys.argv)>1:
    p=Path(sys.argv[1])
    assert p.stat().st_size==17*9022268
    with p.open('rb') as f:
        assert f.read(len(sample))==sample
        f.seek(0)
        h=sha256()
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    assert h.hexdigest()=="e81aa4f7c8e79bc60d5e952cbfe783d1e41205cdaf9fa526b7fd3c24dbdc4a00"
print("17: 64 masks, orbit weights, job counts and 42,190,706 final signed-bin tests reconciled.")

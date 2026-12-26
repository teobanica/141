"""Cross-check the saved transcripts, and optionally a fresh CUDA run."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
import sys
from trace import hits,trace
def lines(f):return Path(f).read_text().splitlines()
def rows(s):return [list(map(int,r.split()))for r in s]
s=lines('select.txt');g=lines('fifth.txt')
assert len(s)==65 and len(g)==67 and s[:64]==g[:64]==lines('../degree17/graphs.txt')[:64]
assert s[64]=='total 76922108913 reps 141425168 weight 76922108913 saved 2045910'
assert g[64]=='total 76922108913 reps 141425168 weight 76922108913 saved 141425168'
a=rows(s[:64]);assert [r[0]for r in a]==list(range(0,128,2))
assert sum(r[1] for r in a)==141425168 and sum(r[2] for r in a)==76922108913
n=[sum(t for mask,t,_ in a if not mask&bits) for bits in [120,96,24]]
assert n==[14120,1037763,1022267] and n[1]+n[2]-n[0]==2045910
f=rows(lines("filter.txt"));assert len(f)==3
for j,v in enumerate(f):
    assert len(v)==9 and v[0]==j+2 and v[1]==(n[j]-1)*(1 if j==2 else 2)
    assert v[3]>=v[4] and v[5]>=v[6]>=v[7]>=v[8]
assert [v[8]for v in f]==[0,0,96] and sum(v[7]for v in f)==18143652
b=rows(g[65:]);assert b==[[0,620504860,778900210,67402506,192217,0],
                            [1,38694712736,45647811757,2696809662,6527617,0]]
rs=hits('hits.txt');counts=Counter(rs)
assert len(rs)==sum(v[8]for v in f)==len(hits('replay.txt'))==96
assert sorted(hits("replay.txt"))==rs and set(counts.values())=={16}
assert [v[-1] for v in rows(lines("replay.txt")[-3:])]==[0,0,96]
Y=(0,1,2,3,4,7,6,16,12,8,10,11,13,9,5,15,14)
D=(0,1,7,1,0,2,13,12,4,10,14,14,10,4,12,13,2)
assert set(counts)=={(Y,tuple(q*x%17 for x in D))for q in (1,3,8,10,13,15)}
assert all(trace(y,d)==(3,16) for y,d in counts)
print("64 masks and all histograms agree. Quartic T2: 96 tuples, 6 pairs, one graph.")
print("Every pair fails T3 with valuation 16. Quintic T1: 6719834, T2: 0.")
if len(sys.argv)==2:
    p=Path(sys.argv[1])
    assert (p/'q.dat').stat().st_size==17*2045910
    assert sha256((p/'q.dat').read_bytes()).hexdigest()=='a1f54f795761c54e7c6ab3cc17babee84a9946b9386ee7d8bb88f206541d6a87'
    assert lines(p/"select.out")==s and lines(p/"fifth.out")==g
    assert sorted(hits(p/"replay.out"))==rs
    assert [r for r in lines(p/"replay.out") if not r.startswith('hit ')]==lines("filter.txt")
    print("Full CUDA outputs agreed, including the sorted witnesses and q.dat digest.")

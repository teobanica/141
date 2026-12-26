"""Recount the upper bound via the side of each nonzero coordinate."""
from itertools import product
p=17
a=p-1
b=2*p-2
bounds={}
for top in range(5,8):
    n=0
    # 1 = x coordinate nonzero, -1 = y coordinate nonzero.
    for sides in product([-1,0,1],repeat=top-3):
        e=max([2]+[i for i,k in enumerate(sides,3) if k==-1])
        weight=a**sum(int(k!=0) for k in sides)
        if e==top-1:
            n+=weight*b
        elif top==7:
            n+=weight*p*(1+(e==5))
        elif top==6:
            if e==4:n+=weight*p
            elif sides[1]==0:
                # Both choices 0 and 1 for the side at index 4 are
                # combined into one determined value of u4.
                n+=weight*p*a
        elif e==3:n+=weight*p
        elif sides[1]==0:n+=weight*(b if sides[0] else p*a)
    bounds[top]=2*a*n
assert bounds=={5:713728,6:27608064,7:1082274336}
assert sum(bounds.values())==1110596128
assert p*a*(2*p-1)**5==10644826896
print("17: upper bounds per regular graph by top degree",bounds)

#!/usr/bin/env python3
"""Exact checks of the finite payoff table in Proposition 12 (Proposition 5 of the first version)."""
from fractions import Fraction as F
from itertools import product

def table(c):
    a,b=F(1),F(1,2)
    S=3*a/c
    D=S-a-b
    rows={(0,0,0):(F(0),)*3,(1,1,1):(S/3,)*3}
    for j in range(3):
        solo=[0]*3
        pair=[0]*3
        solo[j]=1
        pair[j]=pair[(j+1)%3]=1
        rs,rp=[None]*3,[None]*3
        for l, (s,p) in enumerate(zip((a,D,b),(a,b,D))):
            rs[(j+l)%3],rp[(j+l)%3]=s,p
        rows[tuple(solo)],rows[tuple(pair)]=tuple(rs),tuple(rp)
    return rows,a,b,D,S

for c in (F(1,100),F(1,4),F(1,2),F(3,4),F(99,100)):
    rows,a,b,D,S=table(c)
    assert 0 < b < a < D
    assert all(sum(r)==S and min(r)>=b for a0,r in rows.items() if any(a0))
    corner_sums=[]
    for x in sorted(product((0,1),repeat=3),key=sum):
        q=sum(rows[x[:j]+(1,)+x[j+1:]][j] for j in range(3))
        assert q==[3*a,2*a+b,a+b+S/3,S][sum(x)]
        assert (q==S)==all(x)
        corner_sums.append(q)
    assert D>S/3 and 3*a/S==c
    print('c=', c, 'sum=', S, 'quit corners=', ','.join(map(str,corner_sums)))
print('PASS: rational table, exact corner sums, and all parameter identities.')

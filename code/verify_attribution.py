#!/usr/bin/env python3
"""Exact finite-event blame check for Theorem 1. Python standard library only."""
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
from hashlib import sha256

Z, O = F(0), F(1)

class Tree:
    def __init__(self, n, H, stock, nature, event, order=None):
        self.n, self.H = n, H
        self.stock, self.nature, self.event = stock, nature, event
        self.order = tuple(range(n)) if order is None else tuple(order)
        assert sorted(self.order) == list(range(n))
        self.action_options = tuple(product((0, 1), repeat=n))

    def probs(self, h, i):
        q = self.stock(h, i)
        assert Z <= q <= O
        return (O-q, q)

    def nature_probs(self, h, action):
        q = self.nature(h, action)
        assert Z <= q <= O
        return (O-q, q)

    @cache
    def V(self, h, prefix=()):
        """Reference conditional probability P(E | observed full history, ordered action prefix).

        Defined even on unsupported prefixes for convenience; only positive
        joint prefixes can be used by the blame protocol.
        """
        t, k = len(h), len(prefix)
        if t == self.H:
            assert k == 0
            return F(self.event(h))
        if k < self.n:
            i = self.order[k]
            return sum(q*self.V(h, prefix+(b,)) for b,q in enumerate(self.probs(h,i)) if q)
        action = tuple(prefix[self.order.index(i)] for i in range(self.n))
        return sum(q*self.V(h+((action,y),)) for y,q in enumerate(self.nature_probs(h,action)) if q)

    def unsupported(self, h, action):
        return next((i for i in self.order if not self.probs(h,i)[action[i]]), None)

    @staticmethod
    def factor(before, after):
        if before == 0:
            assert after == 0
            return O
        return after/before

    @cache
    def capital(self, h):
        """Ordered player capital and raw Nature capital, for supported h."""
        if not h:
            return (O,)*self.n, O
        old, (action,y) = h[:-1], h[-1]
        assert self.unsupported(old,action) is None
        assert self.nature_probs(old,action)[y] > 0
        cap, nat = self.capital(old)
        cap = list(cap); prefix = ()
        before = self.V(old)
        for i in self.order:
            prefix += (action[i],)
            after = self.V(old,prefix)
            cap[i] *= self.factor(before,after)
            before = after
        nat *= self.factor(before,self.V(h))
        if self.V(()) > 0:
            prod = nat
            for x in cap:
                prod *= x
            assert prod == self.V(h)/self.V(())
        return tuple(cap), nat

    def blame_at_event(self, h, i, rule):
        assert len(h) == self.H
        if not self.event(h):
            return Z
        cap,nat = self.capital(h)
        assert all(x > 0 for x in cap) and nat > 0 and self.V(()) > 0
        p = self.V(())
        if rule == "det":
            culprit = max(self.order, key=lambda k: cap[k])
            # Check adjusted threshold (cap[culprit] * nat^(1/n))^n >= 1/p.
            assert cap[culprit]**self.n * nat * p >= 1
            return F(culprit == i)
        if rule == "rnd":
            # Adjusted capitals differ from raw by a common factor, canceled.
            # AM-GM on adjusted sum verified without roots.
            denom = sum(cap)
            assert (denom/self.n)**self.n * nat * p >= 1
            return cap[i]/denom
        raise ValueError(rule)

    @cache
    def false(self, h, i, rule, coalition):
        """Exact worst false blame for honest i and given deviating coalition."""
        assert i not in coalition
        if len(h) == self.H:
            return self.blame_at_event(h,i,rule)
        honest = tuple(j for j in range(self.n) if j not in coalition)
        honest_rows = [(b, prob) for b in product((0,1),repeat=len(honest))
                       if (prob := self.honest_prob(h,honest,b))]
        worst = Z
        for opp in product((0,1),repeat=len(coalition)):
            subtotal = Z
            for b,pb in honest_rows:
                row = [0]*self.n
                for j,v in zip(coalition,opp): row[j]=v
                for j,v in zip(honest,b): row[j]=v
                action = tuple(row)
                offender = self.unsupported(h,action)
                if offender is not None:
                    assert offender in coalition
                    continue
                subtotal += pb * sum(q*self.false(h+((action,y),),i,rule,coalition)
                                     for y,q in enumerate(self.nature_probs(h,action)) if q)
            worst = max(worst,subtotal)
        return worst

    def honest_prob(self,h,honest,b):
        prob = O
        for j,a in zip(honest,b):
            prob *= self.probs(h,j)[a]
        return prob

    def examine(self, title, all_coalitions=False):
        frontier = [()]
        for _ in range(self.H):
            frontier = [h+((a,y),) for h in frontier for a in self.action_options
                        if self.unsupported(h,a) is None for y,q in enumerate(self.nature_probs(h,a)) if q]
        for h in frontier:
            self.capital(h)
        p = self.V(())
        rows = []
        def checker(i,C):
            m1=len(C)+1
            d=self.false((),i,"det",C); r=self.false((),i,"rnd",C)
            assert d**m1 <= p
            assert (m1*r)**m1 <= p
            rows.append((i,C,d,r))
            return d,r
        if all_coalitions:
            for i in range(self.n):
                other=tuple(j for j in range(self.n) if j!=i)
                for m in range(len(other)):
                    for C in combinations(other,m):
                        checker(i,C)
        pairs=tuple(checker(i,tuple(j for j in range(self.n) if j!=i)) for i in range(self.n))
        det=tuple(d for d,r in pairs)
        rnd=tuple(r for d,r in pairs)
        def short(x):
            return str(x) if max(x.numerator.bit_length(),x.denominator.bit_length())<65 else "~"+str((x*10**8).__floor__())+"/10^8"
        serialized=[(i,C,hex(d.numerator),hex(d.denominator),hex(r.numerator),hex(r.denominator)) for i,C,d,r in rows]
        digest=sha256(repr(serialized).encode("utf-8")).hexdigest()
        print(f"{title}: p={p}; leaves={len(frontier)}; exact coalition comparisons={len(rows)};"
              f" deterministic=[{','.join(map(short,det))}];"
              f" randomized=[{','.join(map(short,rnd))}]; sha256={digest}")
        return det,rnd

def ones_check():
    for n in range(2,9):
        q=F(1,3)
        T = Tree(n,1,lambda h,i:q,lambda h,a:Z,
                 lambda h:all(h[0][0]),order=tuple(reversed(range(n))))
        d,r = T.examine(f"all-ones n={n}")
        assert T.V(()) == q**n and d == (Z,)*(n-1)+(q,)
        assert r == (q/n,)*n
        # On the sole event profile, any deterministic rule has a label i,
        # whose co-players can all select one. Any randomized label vector
        # has a component at least 1/n; the same attack multiplies by q.
        assert max(d)==q and max(r)==q/n

def rich_fixture(seed, order):
    n=3; H=3
    def stock(h,i):
        if not h:
            return F(1+(seed+2*i)%4,5)
        a,y=h[-1]
        if len(h)==1 and i==2 and a[0]==1 and y==0:
            return Z
        if len(h)==2 and i==1 and y==1 and a[2]==0:
            return O
        return F(1+(seed+3*len(h)+i+2*y+a[(i+1)%n])%4,5)
    def nature(h,a):
        return F(1+(seed+sum((i+1)*b for i,b in enumerate(a))+
                    (h[-1][1] if h else 0))%4,5)
    def event(h):
        return ((h[0][1] == h[1][0][2] and h[2][0][0] == 1 and h[2][1]==1)
                 or (h[0][0]==(1,1,1) and h[1][1]==1 and h[2][0]==(0,0,1)))
    return Tree(n,H,stock,nature,event,order)

def impossibles_check():
    T=Tree(2,2,lambda h,i: Z if len(h)==0 and i==0 else F(1,2),
           lambda h,a: F(1,3),lambda h:h[0][0][0]==1)
    d,r=T.examine("off-stock-only event")
    assert T.V(())==0 and max(*d,*r)==0

def main():
    ones_check()
    for seed,order in ((2,(1,2,0)),(5,(2,0,1)),(7,(0,1,2))):
        T=rich_fixture(seed,order)
        assert 0<T.V(())<1
        T.examine(f"three-period history/nature seed={seed}, order={order}", all_coalitions=True)
    impossibles_check()
    print("PASS: exact products, arbitrary-coalition DP, deterministic and randomized bounds, and sharp powers.")

if __name__=="__main__":
    main()

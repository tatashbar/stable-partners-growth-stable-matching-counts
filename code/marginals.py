"""Build private trees and count ideals directly without the product formula."""
from itertools import product

from math import gcd


def example(p):
    n = 1
    cycles = []
    central = []
    def next_man():
        nonlocal n
        n += 1
        return n-1
    def children(k):
        if k==2:
            return []
        if k%2==0:
            return [k-1]
        return [t for t in (k//2,2) if t>1]

    def lower(k):
        if k==1:
            return next_man()
        inputs = tuple(lower(h) for h in children(k))
        out = next_man()
        cycles.append((out,next_man())+inputs)
        return out

    def upper(k,x):
        if k==1:
            return
        ns = children(k)
        sons = tuple(next_man() for _ in ns)
        cycles.append((x,)+sons+(next_man(),))
        for h,y in zip(ns,sons):
            upper(h,y)

    for left,right in zip(p,p[1:]):
        g=gcd(left,right)
        u,v=right//g,left//g
        b=lower(v)
        a,c=next_man(),next_man()
        central.append(len(cycles))
        cycles.append((0,c,a,b))
        upper(u,c)
    bound=1+3*(len(p)-1)+9*sum((a//gcd(a,b)).bit_length()-1+
                              (b//gcd(a,b)).bit_length()-1 
                              for a,b in zip(p,p[1:]))
    assert n<=bound

    # The interleaving lower-tree, central event, upper-tree at each i
    # is equivalent to placing all lower trees first.
    assignment=list(range(n))
    seen=[{j} for j in range(n)]
    seen_by=[{j} for j in range(n)]
    masks=[]
    for e in cycles:
        moves=[(j,assignment[k]) for j,k in zip(e,e[1:]+e[:1])]
        for x,y in moves:
            assert y not in seen[x] and x not in seen_by[y]
            seen[x].add(y)
            seen_by[y].add(x)
            assignment[x]=y
        masks.append(sum(1<<x for x in e))
    assert len(seen[0])==len(p)
    assert all(len(s)<=3 for s in seen[1:]+seen_by)
    counts=[0]*len(p)
    def ideals(i,closed,cutoff):
        if i==len(cycles):
            counts[cutoff]+=1
            return
        ideals(i+1,closed | masks[i],cutoff)
        if not closed & masks[i]:
            ideals(i+1,closed,cutoff+int(i in central))
    ideals(0,0,0)
    assert all(a*sum(p)==b*sum(counts) for a,b in zip(counts,p))
    return counts


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Example (1,3,2)",example((1,3,2)))
    for d in range(1,6):
        total=0
        for p in product(range(1,5),repeat=d):
            total+=sum(example(p))
        print("Entries",d,"integer lists",4**d,"ideals",total)
    for k in range(1,513):
        assert example((1,k))==[1,k]
        assert example((k,1))==[k,1]
    print("Both orientations verified for counts 1 through 512")

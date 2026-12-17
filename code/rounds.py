"""Check the interval lower construction directly on preference lists.

The tests use blocking pairs and men's ranks, without a rotation-poset
enumerator. The additional large arrays test the no-return assertion.
"""
from itertools import permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def build(D, r, copies=1):
    block = D+r
    n = copies*block
    p = list(range(n))
    men = [[i] for i in p]
    women = [[j] for j in p]
    snapshots = []
    for k in range(copies):
        offset = k*block
        b = list(range(offset+r, offset+block))
        states = [tuple(p[offset:offset+block])]
        for i in range(r):
            a = offset+i
            for h in b:
                p[a], p[h] = p[h], p[a]
                for v in (a,h):
                    assert p[v] not in men[v] and v not in women[p[v]]
                    men[v].append(p[v])
                    women[p[v]].append(v)
            prefix = list(range(a,offset-1,-1))
            assert [p[h] for h in b] == (prefix+b)[:D]
            assert len(men[a]) == D+1
            states.append(tuple(p[offset:offset+block]))
        snapshots.append(states)
    assert max(map(len, women)) <= 2*r+1
    def complete(orders):
        return [row+sorted(set(range(n))-set(row)) for row in orders]
    return complete(men), complete([row[::-1] for row in women]), snapshots


def test(D,r,copies):
    men, women, levels = build(D,r,copies)
    n = len(men)
    idx = range(n)
    ranks = [[row.index(j) for j in idx] for row in women]
    stable = {}
    for q in permutations(idx):
        inv = [q.index(j) for j in idx]
        m = tuple(men[i].index(j) for i,j in enumerate(q))
        if all(ranks[j][i] >= ranks[j][inv[j]]
               for i in idx for j in men[i][:m[i]]):
            stable[m] = q+tuple(inv)
    assert len(stable) == comb(D+r,r)**copies
    special = set()
    for v in product(*levels):
        p = sum(v, ())
        z = tuple(men[i].index(j) for i,j in enumerate(p))
        assert z in stable
        special.add(z)
    assert len(special) == (r+1)**copies
    def le(x,y):
        return all(a<=b for a,b in zip(x,y))
    intervals = pairs = 0
    for lo in stable:
        for hi in stable:
            if not le(lo,hi):
                continue
            intervals += 1
            inside = {z for z in stable if le(lo,z) and le(z,hi)}
            if len(inside & special) >= 2:
                pairs += 1
                assert any(len({stable[z][i] for z in inside}) > D for i in idx)
    # For 2r+1 <= D, grouping by the number of completed rows in
    # each block also gives a two-sided partition of the indicated size.
    if 2*r+1 <= D:
        boxes = {}
        for z in stable:
            key = tuple(sum(z[k*(D+r)+a] == D for a in range(r)) for k in range(copies))
            boxes.setdefault(key,set()).add(z)
        assert len(boxes) == len(special)
        for box in boxes.values():
            lo = tuple(map(min,zip(*box)))
            hi = tuple(map(max,zip(*box)))
            assert lo in box and hi in box
            assert box == {z for z in stable if le(lo,z) and le(z,hi)}
            assert all(len({stable[z][i] for z in box}) <= D for i in range(2*n))
    return len(stable),intervals,pairs


def main():
    trials = [(D,n-D,1) for n in range(2,8) for D in range(1,n)]
    trials += [(1,1,3),(2,1,2),(1,2,2),(2,2,2),(3,1,2),(1,3,2)]
    results = [test(*case) for case in trials]
    print("Markets",len(trials),"products",sum(c>1 for _,_,c in trials))
    print("Stable matchings, intervals, intervals containing multiple snapshots",tuple(map(sum,zip(*results))))
    for D in range(1,33):
        for r in range(1,33):
            build(D,r)
    print("No returns for all 1024 parameter pairs with D,r in 1..32")


if __name__ == "__main__":
    main()

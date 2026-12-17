"""Check all local loops on the weighted four-partner blocks.

Generate unordered event partitions on the core wires. A loop is a new
two-slot wire whose slots lie in two different external classes. Choose
disjoint pairs of such classes and orient them consistently with the core
slot order. Counts distinguish labeled core leaves and local loop orders,
but no total order of incomparable events, loop names, or link witnesses.
Requires only the sibling star_partitions.py and standard Python 3.9+.
"""
from collections import Counter
from itertools import permutations
from math import prod
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python -I
from star_partitions import partitions, orders, allowed_internal, assignments

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def matching_blocks():
    """Two two-slot men sharing at least one event."""
    for leaf in permutations(range(3),2):
        wires = ((0,1),leaf)
        if orders(wires):
            yield wires, orders(wires)*len(set(leaf) & {0,1})


def precedence(wires):
    """Transitive future of each class, and prohibited immediate returns."""
    q = max(map(max,wires))+1
    count = Counter(i for w in wires for i in w)
    future = [0]*q
    forbidden = [0]*q
    for w in wires:
        for a,b in zip(w,w[1:]):
            future[a] |= 1 << b
            if count[a] == count[b] == 1:
                forbidden[a] |= 1 << b
                forbidden[b] |= 1 << a
    for i,mask in enumerate(future):
        for x in range(q):
            if future[x] & (1 << i):
                future[x] |= mask
    return tuple(future),tuple(forbidden)


def extend(future, x,y):
    """Add the arc x -> y to a strict transitive order."""
    if future[y] & (1 << x):
        return None
    if future[x] & (1 << y):
        return future
    extra = (1 << y) | future[y]
    return tuple(m | extra if i == x or m & (1 << x) else m
                 for i,m in enumerate(future))


def classes(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length()-1
        mask ^= first


def report(degrees, cores):
    bound = prod((1,4,7,10)[d] for d in degrees)
    ordinary = weighted = 0
    sizes, maxima, equal = Counter(),Counter(),Counter()

    def visit(cuts, free, outside, order, k):
        # Each feasible core cutoff determines the two bits on every
        # attached wire uniquely. Group by the remaining external bits.
        hist = Counter(v & outside for v in cuts)
        score = sum(z*z for z in hist.values())
        sizes[k] += 1
        maxima[k] = max(maxima[k],score)
        assert score**2 <= bound * 7**k, (degrees,wires,order,k,score)
        if score**2 == bound * 7**k:
            equal[k] += 1
            assert not k and degrees in ((2,2),(3,3))
            if degrees == (2,2):
                assert wires in (((0,1),(0,2)), ((0,1),(2,1)))
                common = set(wires[0]) & set(wires[1])
                assert len(common) == 1 and internal == 1 << next(iter(common))
                assert sorted(hist.values()) == [1,1,1,2]
            else:
                # Equality for two three-slot wires requires one
                # internal meeting, in the middle on at least one wire.
                common = set(wires[0]) & set(wires[1])
                assert len(common) == 1
                e = next(iter(common))
                assert internal == 1 << e
                assert e in (wires[0][1], wires[1][1])
                assert sorted(hist.values()) == [1,1,1,1,1,1,2]
        else:
            # log loss >= (1 - score**2 / target)/4 >= men/200
            assert 50*score**2 <= (50-len(degrees)-k)*bound*7**k

        # Choose the least class ID in the next unordered pair. A skipped
        # ID can no longer enter a loop but stays on the external boundary.
        for a in classes(free):
            free ^= 1 << a
            for b in classes(free & ~forbidden[a]):
                remaining = free ^ (1 << b)
                new_boundary = outside ^ (1 << a) ^ (1 << b)
                for x,y in ((a,b),(b,a)):
                    updated = extend(order,x,y)
                    if updated is not None:
                        keep = tuple(v for v in cuts if (v >> x) & 1 or not (v >> y) & 1)
                        visit(keep,remaining,new_boundary,updated,k+1)

    for wires, multiplicity in cores:
        allcuts = assignments(wires)
        future,forbidden = precedence(wires)
        for internal in allowed_internal(wires):
            ordinary += 1
            weighted += multiplicity
            outside = ((1 << len(future))-1) ^ internal
            visit(allcuts, outside, outside, future, 0)
    if ordinary:
        print(degrees, "base weighted chronologies",weighted,
              "partitions by loops",sorted(sizes.items()), "max squared norms",sorted(maxima.items()),
              "equality counts", sorted(equal.items()), flush=True)
    return sum(sizes.values())


def main():
    total = report((2,2), matching_blocks())
    for n in range(2,5):
        for d in range(1,4):
            total += report((d,)+(3,)*(n-1), partitions((tuple(range(d)),),n))
    print("total",total)


if __name__ == "__main__":
    main()

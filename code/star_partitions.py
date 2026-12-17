"""Second check of the four-partner bound, using unordered event partitions.

No other program is imported. Requires standard Python 3.9 or later.
The labels of the leaves are kept. The number of chronologies is a separate
check, with the multiset convention for the selected links in the paper.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


@lru_cache(None)
def new_wires(q):
    """Insert three distinct slots into q existing classes or fresh classes.

    Class numbers are canonical in order of first occurrence when reading
    all slots of one man at a time, starting with the center.
    """
    candidates = []
    for k in range(4):
        for old in combinations(range(3), k):
            for labels in permutations(range(q), k):
                existing = dict(zip(old, labels))
                fresh = iter(range(q, q+3-k))
                candidates.append(tuple(existing[j] if j in existing else next(fresh)
                                        for j in range(3)))
    return candidates


def witnesses(wires, size):
    """All admissible choices of which slot serves as each link."""
    degree = len(wires[0])
    options = []
    for w in wires[1:]:
        options.append([(a,b) for b,a in enumerate(w) if a < degree
                        and (b == 1 or (degree == 3 and a == 1))])
    for edges in product(*options):
        if sum(b != 1 for a,b in edges) > 1:
            continue
        if size == 4 and len(set(a for a,b in edges)) < len(edges):
            continue
        yield edges


def orders(wires):
    """Count linear extensions of the class order. Cyclic partitions score 0."""
    q = max(map(max,wires)) + 1
    prior = [0]*q
    for w in wires:
        for i,j in zip(w,w[1:]):
            prior[j] |= 1 << i

    @lru_cache(None)
    def count(left):
        if not left:
            return 1
        return sum(count(left ^ (1 << j)) for j in range(q)
                   if left & (1 << j) and not left & prior[j])
    return count((1 << q)-1)


def partitions(wires, size):
    """Every acyclic partition of the slots with an admissible link system."""
    if len(wires) == size:
        # For the secondary check only, count witnesses sorted by link.
        multiplicity = sum(list(E) == sorted(E) for E in witnesses(wires,size))
        yield wires, multiplicity * orders(wires)
        return
    q = max(map(max,wires))+1
    for wire in new_wires(q):
        enlarged = wires + (wire,)
        if any(witnesses(enlarged, size)) and orders(enlarged):
            yield from partitions(enlarged, size)


def allowed_internal(wires):
    """Mark any classes internal subject to arity and no immediate undo."""
    q = max(map(max,wires))+1
    members = [tuple(i for i,w in enumerate(wires) if j in w)
               for j in range(q)]
    possible = [j for j,m in enumerate(members) if len(m) > 1]
    forbidden = []
    for j, men in enumerate(members):
        if len(men) != 2:
            continue
        a,b = (wires[i] for i in men)
        if a.index(j) and b.index(j):
            x,y = a[a.index(j)-1], b[b.index(j)-1]
            if x == y and members[x] == men:
                forbidden.append((1 << x) | (1 << j))
    for size in range(len(possible)+1):
        for subset in combinations(possible,size):
            mask = sum(1 << i for i in subset)
            if all(mask & bad != bad for bad in forbidden):
                yield mask


def assignments(wires):
    """Choose a cutoff separately on each man and test shared slots."""
    q = max(map(max,wires))+1
    rows = [[(sum(1 << e for e in w[:cut]), sum(1 << e for e in w[cut:]))
             for cut in range(len(w)+1)] for w in wires]
    cuts = []
    for local in product(*rows):
        yes = no = 0
        for included, excluded in local:
            yes |= included
            no |= excluded
        if not (yes & no):
            assert yes | no == (1 << q)-1
            cuts.append(yes)
    assert len(set(cuts)) == len(cuts)
    return cuts


def gram(f, shared):
    """Squared Frobenius norm of A^T A, with the shared bits as columns."""
    return sum(sum(f[r|x]*f[r|y] for r in set(z & ~shared for z in f))**2
               for x,y in product(set(z & shared for z in f),repeat=2))


def main():
    for size in (2,3,4):
        parts = signed = ordered = best = 0
        good = []
        grams = Counter()
        for d in range(1,4):
            for wires,weighted in partitions((tuple(range(d)),), size):
                parts += 1
                cuts = assignments(wires)
                for internal in allowed_internal(wires):
                    signed += 1
                    ordered += weighted
                    # A pair of cutoffs contributes iff its event bits agree
                    # on all external classes. Histogramming the restrictions
                    # avoids a quadratic loop over all pairs of cutoffs.
                    counts = Counter(row & ~internal for row in cuts)
                    value = sum(v*v for v in counts.values())
                    best = max(best,value)
                    assert value*value <= 10**size
                    if size == 2 and value == 10:
                        assert d == 3 and len(counts) == 7
                        assert sorted(counts.values()) == [1]*6+[2]
                        common = set(wires[0]) & set(wires[1])
                        assert len(common) == 1 and internal == 1 << next(iter(common))
                        ext = sorted(set(wires[0]) ^ set(wires[1]))
                        assert len(ext) == 4
                        good.append((wires,internal))
                        for k in (1,2,3):
                            for shared in combinations(ext,k):
                                grams[k,gram(counts,sum(1<<e for e in shared))] += 1
        print(f"size {size}, unordered {parts}, with markings {signed}, "
              f"weighted chronologies {ordered}, max squared norm {best}")
        assert best == {2:10,3:29,4:78}[size]
        assert ordered == {2:93,3:6212,4:59632}[size]
        if size == 2:
            print("good cases (class labels on each wire, internal mask)", good)
            print("Gram squared norms, by (number of shared bits, squared norm)", sorted(grams.items()))
            assert len(good) == 5 and max(g for k,g in grams) == 90
            print("upper bound on squared contraction norm", max(g for k,g in grams))


if __name__ == '__main__':
    main()

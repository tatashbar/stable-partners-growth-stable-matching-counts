"""Check the small-cycle realization of arbitrary positive rational masses."""
from collections import Counter
from functools import lru_cache
from itertools import count, product
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def subtrees(N):
    assert N>=2
    if N==2:
        return ()
    if N%2==0:
        return (N-1,)
    return (2,) if N==3 else (N//2,2)


def history(weights):
    labels = count(1)
    word = []
    def lower(N):
        if N==1:
            return next(labels)
        inputs = tuple(lower(m) for m in subtrees(N))
        out = next(labels)
        word.append((out,next(labels),*inputs))
        return out
    def upper(N, incoming):
        if N==1:
            return
        children = subtrees(N)
        outgoing = tuple(next(labels) for _ in children)
        word.append((incoming,*outgoing,next(labels)))
        for m,x in zip(children,outgoing):
            upper(m,x)
    for p,q in zip(weights,weights[1:]):
        den = gcd(p,q)
        b = lower(p//den)
        c = next(labels)
        word.append((0,c,next(labels),b))
        upper(q//den,c)
    return next(labels),word


def check(weights):
    n,word = history(weights)
    assignment = list(range(n))
    seen = [{v} for v in assignment]
    women = Counter()
    for e in word:
        assert 2<=len(e)<=4 and len(set(e))==len(e)
        old = assignment.copy()
        for i,j in zip(e,e[1:]+e[:1]):
            wife = old[j]
            assert wife not in seen[i]
            seen[i].add(wife)
            assignment[i] = wife
            women[wife] += 1
    assert len(seen[0])==len(weights)
    assert all(len(x)<=3 for x in seen[1:])
    assert all(n<=2 for n in women.values())

    # Count ideals independently via forced inclusions/exclusions and
    # connected-component factorization on the actual shared-man order.
    relations = [set(i for i,F in enumerate(word) if set(F)&set(E))
                 for E in word]
    @lru_cache(None)
    def ideals(left):
        if not left:
            return 1
        chosen = min(left)
        connected = {chosen}
        while True:
            expanded = set().union(*(relations[i] for i in connected)) & left
            if expanded==connected:
                break
            connected = expanded
        if connected!=left:
            return ideals(frozenset(connected))*ideals(left-connected)
        return sum(ideals(left-closure({chosen},direction)) for direction in (1,-1))
    def closure(indices,direction):
        while True:
            new = {j for i in indices for j in relations[i] if direction*(j-i)>=0}
            if new==indices:
                return new
            indices = new
    central = [i for i,e in enumerate(word) if 0 in e]
    cutoff = []
    for j in range(len(weights)):
        yes,no = closure(set(central[:j]),-1),closure(set(central[j:]),1)
        assert yes.isdisjoint(no)
        cutoff.append(ideals(frozenset(range(len(word)))-yes-no))
    assert sum(cutoff)==ideals(frozenset(range(len(word))))
    assert all(a*sum(weights)==b*sum(cutoff) for a,b in zip(cutoff,weights))
    return n,len(word),cutoff


if __name__ == "__main__":
    cases = 0
    for D in range(1,5):
        for weights in product(range(1,8),repeat=D):
            check(weights)
            cases += 1
    print("tested vectors",cases)
    for example in [(3,7,11,2,1,9),(11,39,7),(101,1,113,3)]:
        print("weights",example,"order, events and cutoff counts",check(example))

"""Local checks for the two-swap argument, using standard Python.

Enumerate all genuine histories through order 4 as paths in matching space,
check the classification in both directions, and exhibit the seven-label
counterexample to an individual (rather than averaged) reading of B4.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

H = [0,346573763567,147976477225,93848585808,61834754689,46918273217]
TALLY = Counter()


def transitions(n):
    """Keep matching transitions with a single cycle on the changing men."""
    perms = list(permutations(range(n)))
    out = defaultdict(list)
    for x,y in product(perms,repeat=2):
        moved = {i for i in range(n) if x[i] != y[i]}
        if not moved:
            continue
        i = min(moved)
        while i in moved:
            moved.remove(i)
            i = x.index(y[i])
        if not moved:
            out[x].append(y)
    return out


def paths(n):
    graph = transitions(n)
    def walk(path):
        yield path
        x = path[-1]
        for y in graph[x]:
            if all(a == b or all(row[i] != b for row in path)
                   for i,(a,b) in enumerate(zip(x,y))):
                yield from walk(path+(y,))
    yield from walk((tuple(range(n)),))


def facts(path):
    n = len(path[0])
    rows = [tuple(path[0].index(w) for w in p) for p in path]
    actors = []
    women = []
    down = []
    for t,(x,y) in enumerate(zip(rows,rows[1:])):
        actors.append({i for i in range(n) if x[i]!=y[i]})
        women.append({y[i] for i in actors[t]})
        down.append({t}.union(*(down[r] for r in range(t) if actors[r] & actors[t])))
    events = range(len(actors))
    chains = {(s,i):[t for t in events if i in group[t]]
              for s,group in enumerate((actors,women)) for i in range(n)}
    for chain in chains.values():
        for a,b in zip(chain,chain[1:]):
            assert a in down[b]
    first = {i:c[0] for (s,i),c in chains.items() if s==0 and c}
    groups = {t:{i for i,e in first.items() if e==t} for t in events}
    support = [{i for i,e in first.items() if e in down[t]} for t in events]
    up = [{r for r in events if t in down[r]} for t in events]
    for t in events:
        assert support[t] == set().union(*(actors[r] for r in down[t]))
        assert support[t] == set().union(*(women[r] for r in down[t]))
        for v,c in chains.items():
            if t in c:
                assert c.index(t)+2 <= len(support[t])
    return rows,actors,down,up,chains,groups,support


def loss(chains,removed):
    """Twice the potential loss, in units of 10^-12."""
    return sum(sum(H[len(c)-len(removed.intersection(c))+1:len(c)+1])
               for c in chains.values())


def count(chains,removed):
    """Direct independent choices of event bits with the wire conditions."""
    events = set().union(*chains.values())-removed
    return sum(all(all(a >= b for a,b in zip(w,w[1:]))
                   for w in ([assignment[e] for e in c if e in assignment]
                             for c in chains.values()))
               for values in product((0,1),repeat=len(events))
               for assignment in (dict(zip(events,values)),))


def check(path):
    rows,actors,down,up,chains,groups,support = facts(path)
    events = range(len(actors))
    initial = {t for t in events if len(groups[t])==2 and actors[t]==groups[t]}
    exceptional = {t for t in events if len(groups[t])==1 and len(support[t])==3}
    for t in exceptional:
        assert len(actors[t])==2 and len(down[t])==2
        b, = down[t]-{t}
        assert b in initial
        assert all(support[later] != support[t] for later in up[t]-{t})
        TALLY["exceptional"] += 1
    for t in events:
        if groups[t] and len(groups[t])<=2 and t not in initial:
            for i,s in product(groups[t],(0,1)):
                c = chains[s,i]
                if len(c)>1:
                    assert len(support[c[1]]) >= 4
    charges = defaultdict(lambda:defaultdict(list))
    for b in initial:
        for i in actors[b]:
            endpoints = (chains[0,i],chains[1,rows[b+1][i]])
            assert all(c[0]==b for c in endpoints)
            if len(endpoints[0])==1:
                assert len(endpoints[1])==1
                continue
            e = endpoints[0][1]
            assert endpoints[1][1]==e
            if len(support[e])==3:
                assert e in exceptional
            else:
                assert len(support[e])>=4
                if len(support[e])==4:
                    charges[frozenset(support[e])][b].append((e,i))
    for K,occ in charges.items():
        touched = {t for t in events if support[t] <= K}
        start = {t for t in touched if t in initial}
        if len(start)==1:
            b, = start
            available = sum(len(groups[t]) for t in touched
                            if groups[t] and support[t]==K)
            assert available in (1,2) and len(occ[b]) <= available
            TALLY["singleton reserve" if available==1 else "two-label reserve"] += 1
        else:
            assert len(start)==2
            b,c = sorted(start)
            assert len(occ[b])==len(occ[c])
            TALLY[f"paired {len(occ[b])}"] += 1
            for b,c in permutations(start):
                assert count(chains,set()) == (count(chains,up[b]) +
                    count(chains,{b}|up[c]) + count(chains,{b,c}))
                assert loss(chains,{b,c}) == loss(chains,{b})+loss(chains,{c})
                for e,i in occ[b]:
                    assert e in up[b] & up[c]
                    k, = actors[b]-{i}
                    other = [chains[0,k],chains[1,rows[b+1][k]]]
                    assert loss(chains,{b}|up[c]) >= (loss(chains,up[c])+
                                   2*H[1]+sum(H[len(q)] for q in other))
    return count(chains,set())


def witness():
    cycles = ["123","14","25","36","47","234","567","234","567"]
    path = [tuple(range(7))]
    for digits in cycles:
        moved = [int(d)-1 for d in digits]
        row = list(path[-1])
        for i,j in zip(moved,moved[1:]+moved[:1]):
            row[i] = path[-1][j]
            assert all(p[i] != row[i] for p in path)
        path.append(tuple(row))
    rows,actors,down,up,chains,groups,support = facts(path)
    assert groups[1]=={3} and len(support[1])==4 and down[1]=={0,1}
    assert len(chains[1,3])==1 and len(chains[0,0])==2
    assert len(chains[0,3])==4 and len(chains[1,1])==5
    terms = (2*H[1]+H[2], 2*H[4]+H[5])
    p_twice = loss(chains,down[1])
    assert sum(terms) <= p_twice < 2*max(terms)
    print("B4 witness with cycles",cycles)
    print("twice the true p and the two individual arguments, units of 10^-12",p_twice,terms)


if __name__ == '__main__':
    for n in (2,3,4):
        tests = 0
        for path in paths(n):
            tests += 1
            assert check(path)==check(path[::-1])
        print(n,"labels, histories in both directions",tests)
        assert tests == {2:2,3:14,4:1859}[n]
    print("support tests",dict(TALLY))
    witness()

"""Finite checks for the representation and the residual lemma, written separately
from the other programs. Run with Python 3 with assertions enabled. This is a test
on small cases, not a proof."""
from itertools import permutations, product, combinations
from collections import Counter

assert __debug__
counts = Counter()

def inv(p):
    return tuple(p.index(j) for j in range(len(p)))

def stable(p,rank):
    n = len(p)
    w = inv(p)
    return all(rank[i][j] >= rank[i][p[i]] or rank[n+j][i] >= rank[n+j][w[j]]
               for i,j in product(range(n),repeat=2))

def partition(chain):
    changes = []
    chunks = []
    for a,b in zip(chain,chain[1:]):
        first = len(changes)
        pending = {i for i in range(len(a)) if a[i]!=b[i]}
        while pending:
            i = min(pending)
            cyc = []
            while i in pending:
                pending.remove(i)
                cyc.append(i)
                i = a.index(b[i])
            assert i == cyc[0] and len(cyc)>1
            changes.append(tuple(cyc))
        chunks.append((first,len(changes)))
    return tuple(changes), chunks

def act(p,cycle):
    z = list(p)
    for i,j in zip(cycle,cycle[1:]+cycle[:1]):
        z[i] = p[j]
    return tuple(z)

def run(p,events):
    for e in events:
        p = act(p,e)
    return p

def edges(p):
    return frozenset(enumerate(p))

def genuine(p,events):
    seen = edges(p)
    for c in events:
        p = act(p,c)
        assert not any((i,p[i]) in seen for i in c)
        seen |= edges(p)
    return seen

def predecessors(scopes):
    closure = []
    for i,s in enumerate(scopes):
        above = {i}
        for j in range(i):
            if scopes[j]&s:
                above.update(closure[j])
        closure.append(frozenset(above))
    return tuple(closure)

def ideals(pred):
    result = [frozenset()]
    for e,A in enumerate(pred):
        result += [B|{e} for B in result if A-{e} <= B]
    return result

def profiles(n):
    people = range(n)
    perm = tuple(permutations(people))
    for rank in product(perm,repeat=2*n):
        counts['profiles'] += 1
        S = tuple(p for p in perm if stable(p,rank))
        edge_union = frozenset().union(*map(edges,S))
        r = {p:tuple(rank[i][j] for i,j in enumerate(p)) for p in S}
        lt = {p:{q for q in S if p!=q and all(i<=j for i,j in zip(r[p],r[q]))} for p in S}
        root, = [p for p in S if len(lt[p]) == len(S)-1]
        def extend(chain):
            p = chain[-1]
            if lt[p]:
                for q in lt[p]:
                    if not any(q in lt[u] for u in lt[p]):
                        extend(chain+(q,))
                return
            counts['profile-chain pairs'] += 1
            ev, chunks = partition(chain)
            assert genuine(chain[0],ev) == edge_union
            assert sum(map(len,ev))+n == len(edge_union)
            pred = predecessors(tuple(map(set,ev)))
            used = set()
            for z in S:
                chosen = set()
                for a,b,(u,v) in zip(chain,chain[1:],chunks):
                    h = tuple(max(x,min(y,t)) for x,y,t in zip(r[a],r[b],r[z]))
                    assert h in (r[a],r[b])
                    if h == r[b]:
                        chosen.update(range(u,v))
                assert all(pred[i]<=chosen for i in chosen)
                assert run(chain[0],[ev[i] for i in sorted(chosen)]) == z
                used.add(frozenset(chosen))
            assert len(used)==len(S)
        extend((root,))

def scopes_of(p,events):
    n = len(p)
    scopes = []
    for c in events:
        scopes.append(frozenset(c)|{n+p[i] for i in c})
        p = act(p,c)
    return scopes

def histories(n):
    people = range(n)
    perm = tuple(permutations(people))
    p0 = tuple(people)
    cycles = tuple((a[0],)+c for k in range(2,n+1) for a in combinations(people,k)
                              for c in permutations(a[1:]))
    men = set(people)
    women = set(range(n,2*n))
    def visit(p,ev,seen):
        counts['labeled histories'] += 1
        scopes = scopes_of(p0,ev)
        rev = tuple(tuple(reversed(c)) for c in reversed(ev))
        assert run(p,rev)==p0 and scopes_of(p,rev)==scopes[::-1]
        pred = predecessors([s&men for s in scopes])
        assert pred == predecessors([s&women for s in scopes])
        rpred = predecessors(scopes[::-1])
        h = len(ev)
        assert all((i in pred[j]) == (h-1-j in rpred[h-1-i]) for i in range(h) for j in range(h))
        J = ideals(pred)
        def sub(K):
            return tuple(ev[k] for k in sorted(K))
        cuts = {run(p0,sub(A)) for A in J}
        assert len(cuts)==len(J)
        assert frozenset().union(*map(edges,cuts))==seen
        preferences = [[i%n] for i in range(2*n)]
        now = p0
        for c in ev:
            now = act(now,c)
            for i in c:
                preferences[i].append(now[i])
                preferences[n+now[i]].insert(0,i)
        rank = tuple(inv(l+sorted(men-set(l))) for l in preferences)
        assert cuts=={q for q in perm if stable(q,rank)}
        for A in J:
            for B in J:
                if not A<=B: continue
                counts['residual intervals'] += 1
                keep = sorted(B-A)
                order = sorted(A)+keep+sorted(set(range(h))-B)
                new = tuple(ev[k] for k in order)
                assert genuine(p0,new)==seen and run(p0,new)==p
                assert scopes_of(p0,new)==[scopes[k] for k in order]
                subpred = predecessors([scopes[k] for k in keep])
                assert subpred == tuple(frozenset(i for i,t in enumerate(keep) if t in pred[k]) for k in keep)
                assert len(ideals(subpred)) == sum(A<=T<=B for T in J)
        # Check identity coefficient by coefficient, for both directions.
        for scope, P, match in [(scopes,pred,p0),(scopes[::-1],rpred,p)]:
            start = {v:next(k for k,s in enumerate(scope) if v in s)
                     for v in range(2*n) if any(v in s for s in scope)}
            assert all(start[i]==start[n+match[i]] for i in men if i in start)
            lhs, rhs = Counter(),Counter()
            for i in men & start.keys():
                residual = [s for k,s in enumerate(scope) if start[i] not in P[k]]
                for v in range(2*n):
                    d = sum(v in s for s in scope)
                    z = sum(v in s for s in residual)
                    lhs.update(range(z+1,d+1))
            ranks = Counter()
            for k,s in enumerate(scope):
                size = sum(start[i] in P[k] for i in men & start.keys())
                for v in s:
                    ranks[v]+=1
                    assert size >= ranks[v]+1
                    rhs[ranks[v]] += size
            assert lhs==rhs
        for c in cycles:
            q = act(p,c)
            if any((i,q[i]) in seen for i in c): continue
            visit(q,ev+(c,),seen|edges(q))
    visit(p0,(),edges(p0))

if __name__ == '__main__':
    profiles(3)
    histories(4)
    for k,v in counts.items():
        print(k,v)

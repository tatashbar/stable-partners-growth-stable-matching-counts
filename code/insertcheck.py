"""Direct checks of the two-copy insertion formula on genuine histories."""
from itertools import combinations, permutations, product
from functools import lru_cache

def replay(n, events):
    partner = list(range(n))
    seen = [{i} for i in range(n)]
    for e in events:
        assignments = [(i, partner[j]) for i,j in zip(e,e[1:]+e[:1])]
        for i,w in assignments:
            if w in seen[i]:
                return None
            partner[i] = w
            seen[i].add(w)
    return seen

def words(n, prefix=()):
    yield prefix
    for size in range(2,n+1):
        for group in combinations(range(n),size):
            for tail in permutations(group[1:]):
                word = prefix+((group[0],)+tail,)
                if replay(n,word):
                    yield from words(n,word)

def cutoffs(n,events):
    for bits in product([0,1], repeat=len(events)):
        status = [[b for e,b in zip(events,bits) if i in e] for i in range(n)]
        if all(a==sorted(a,reverse=True) for a in status):
            yield [sum(a) for a in status]

def count(events):
    masks = [sum(1<<i for i in e) for e in events]
    @lru_cache(None)
    def rec(j,S):
        if not j:
            return 1
        B = masks[j-1]
        return rec(j-1,S|B)+(0 if S&B else rec(j-1,S))
    return rec(len(events),0)

def duplicate(n,events,picks):
    levels = [0]*n
    out = [(i,i+n) for i,p in enumerate(picks) if p==0]
    for e in events:
        out.extend([e,tuple(i+n for i in e)])
        for i in e:
            levels[i] += 1
            if levels[i]==picks[i]:
                out.append((i,i+n))
    return out

def predicted(cuts,picks):
    total = 0
    for a in cuts:
        for b in cuts:
            ways = 1
            for x,y,c in zip(a,b,picks):
                if c<0:
                    continue
                if x==y==c:
                    ways *= 2
                elif min(x,y)<c<max(x,y):
                    ways = 0
                    break
            total += ways
    return total

def test(n):
    histories = comparisons = 0
    for word in words(n):
        histories += 1
        cuts = list(cutoffs(n,word))
        assert len(cuts)==count(word)
        degrees = [len(v) for v in replay(n,word)]
        if n<=3:
            choices=product(*(range(-1,d) for d in degrees))
        else:
            choices=[(0,)*n, tuple(d-1 for d in degrees),
                     tuple((i+histories)%(d+1)-1 for i,d in enumerate(degrees))]
        for picks in choices:
            double = duplicate(n,word,picks)
            seen = replay(2*n,double)
            assert seen
            assert [len(r) for r in seen]==[d+int(p>=0) for d,p in zip(degrees,picks)]*2
            assert count(double)==predicted(cuts,picks)
            comparisons += 1
    print(n,'people per side, histories',histories,'comparisons',comparisons)

for n in range(1,5):
    test(n)

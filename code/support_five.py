"""Verify the branching inequalities on supports of size five. Python 3."""
from itertools import permutations, combinations
from fractions import Fraction

# Amounts are in units of 1/100000.
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
TARGET = 6100
cycles = [(q[0],) + tail
          for k in range(2, 6)
          for q in combinations(range(5), k)
          for tail in permutations(q[1:])]
counts = [0,0]
mins = [None,None]
nodes = 0
def visit(match, seen, supports, first, used, spare, tight):
    global nodes
    nodes += 1
    if tight:
        large = 5 in first
        quota=spare
        assert quota >= TARGET*tight
        ratio = Fraction(quota, tight*100000)
        counts[large] += 1
        if mins[large] is None or ratio < mins[large]:
            mins[large] = ratio
    for w in cycles:
        # Rename new labels in order of appearance, fixing all
        # labels seen earlier. The cycle starts at its least label.
        fresh = tuple(i for i in w if i >= used)
        k = len(fresh)
        if fresh != tuple(range(used,used+k)):continue
        ss = frozenset.union(*(supports[i] for i in w))
        s = len(ss)

        nxt = w[1:] + w[:1]
        if any(match[j] in seen[i] for i,j in zip(w,nxt)):continue
        m,p,u,g = match.copy(),seen.copy(),supports.copy(),first.copy()
        for i in fresh:g[i] = s
        q = spare
        l = tight
        for i,j in zip(w,nxt):
            m[i] = match[j]
            p[i] = seen[i] | {m[i]}
            u[i] = ss
            if s == 5:
                # Man i and his pre-event partner match[i].
                a = match[i]
                for side,(r,f) in enumerate(((len(seen[i]),g[i]),
                            (sum(a in row for row in seen),g[a]))):
                    if r==1:q+=19800
                    if r==2:q+=(0 if f==2 else 14700)
                    if r==3:q+=9300
                    if r == 4:l += 1
        visit(m,p,u,g,used+k,q,l)
visit(list(range(5)),[{i} for i in range(5)],
      [frozenset([i]) for i in range(5)], [None]*5, 0,0,0)
print("histories including prefixes", nodes)
for big in [False,True]:
    print("large",big,"tested",counts[big],"minimum",mins[big])

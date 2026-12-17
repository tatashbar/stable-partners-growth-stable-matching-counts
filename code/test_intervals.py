"""Exact small checks for partitioning a market into stable lattice intervals.

Use actual preference rankings for the interval checks. The history may
itself encode extra ideals, as in the four-couple example at the end.
Run with assertions enabled and Python 3.
"""
from collections import Counter
from itertools import combinations, permutations

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))  # for python -I
from check_representation import act, edges, inv, predecessors, stable

if not __debug__:
    raise RuntimeError("This diagnostic requires assertions.")


def check(n, history, counts, profile=None):
    people = range(n)
    start = tuple(people)
    # Store both sides' partner visits in forward time, and the event
    # responsible for each successive change.
    visits = [[i % n] for i in range(2*n)]
    changes = [[] for _ in visits]
    p = start
    for e, cycle in enumerate(history):
        p = act(p, cycle)
        for i in cycle:
            for v, partner in ((i, p[i]), (n+p[i], i)):
                assert partner not in visits[v]
                visits[v].append(partner)
                changes[v].append(e)
    if profile is None:
        profile = [a + sorted(set(people)-set(a))
                   for a in visits[:n] + [b[::-1] for b in visits[n:]]]
    rank = tuple(map(inv, profile))
    market = {q: q + inv(q) for q in permutations(people) if stable(q, rank)}
    # The men's original rank coordinates define the stable lattice.
    ranks = {q: tuple(rank[i][q[i]] for i in people) for q in market}
    def le(a, b):
        return all(x <= y for x, y in zip(a, b))

    def interval(family):
        if not family:
            counts["empty branches"] += 1
            return
        cols = tuple(zip(*(ranks[q] for q in family)))
        lo, hi = tuple(map(min, cols)), tuple(map(max, cols))
        assert lo in ranks.values() and hi in ranks.values()
        assert family == {q for q, z in ranks.items() if le(lo, z) and le(z, hi)}
        counts["nonempty intervals"] += 1

    pred = predecessors(tuple(map(set, history)))
    full = frozenset(range(len(history)))
    chosen = {}
    for q, partners in market.items():
        A = frozenset(e for i in people
                      for e in changes[i][:visits[i].index(q[i])])
        assert all(pred[e] <= A for e in A)
        for v, partner in enumerate(partners):
            assert A.intersection(changes[v]) == set(changes[v][:visits[v].index(partner)])
        chosen[q] = A

    def branch(family, fixed, free, side):
        # Fixed events are included. Events in neither set are excluded.
        assert family == {q for q, A in chosen.items() if fixed <= A <= fixed | free}
        if not family:
            return
        left = range(side*n, (side+1)*n)
        right = range((1-side)*n, (2-side)*n)
        active = [v for v in left if len(free.intersection(changes[v])) >= H]
        if not active:
            assert all(len({market[q][v] for q in family}) <= H for v in left)
            if not side:
                branch(family, fixed, free, 1)
            else:
                assert all(len({market[q][v] for q in family}) <= H for v in range(2*n))
                assert not seen.intersection(family)
                seen.update(family)
                counts["nonempty leaves"] += 1
            return
        def cost(events):
            return sum(d for v in left if (d := len(events.intersection(changes[v]))) >= H)
        t = cost(free)
        L = (t + 2*n) // (2*n)  # Nearest integer to (t/n+1)/2, ties up.

        def trace(v):
            a = len(fixed.intersection(changes[v]))
            return [w + (n if v < n else 0)
                    for w in visits[v][a:a+1+len(free.intersection(changes[v]))]]
        weight = {}
        for v in right:
            group = [u for u in trace(v) if u in active]
            for r, u in enumerate(group):
                weight[u, v] = min(r+1, len(group)-r, L)
        def total(u):
            return sum(weight[u, v] for v in trace(u))
        u = max(active, key=total)
        W = total(u)
        assert W > L
        prefix = [0]
        for v in trace(u):
            prefix.append(prefix[-1]+weight[u, v])
        j = min(range(len(prefix)), key=lambda k: abs(2*prefix[k]-W))
        assert 0 < j < len(prefix)-1 and abs(2*prefix[j]-W) <= L
        e = [event for event in changes[u] if event in free][j-1]
        # In women's preference order later visits are better.
        cutoff = rank[u][trace(u)[j] % n]
        yes = {q for q in family if
               (rank[u][market[q][u]] <= cutoff if side else rank[u][market[q][u]] >= cutoff)}
        assert yes == {q for q in family if e in chosen[q]}
        counts["splits"] += 1
        counts["women splits"] += side
        for include, group in ((True, yes), (False, family - yes)):
            removed = pred[e] & free if include else {f for f in free if e in pred[f]}
            rem = free - removed
            delta = t - cost(rem)
            # Check all three inequalities after clearing denominators.
            assert 2*delta >= W-L
            assert 4*n*len(active)*(W-L) >= t*(t+2*n)
            assert n*t >= len(active)*max(n*H, t)
            assert 8*n*n*delta >= max(n*H, t)*(t+2*n)
            interval(group)
            branch(group, fixed | removed if include else fixed, rem, side)

    counts["histories"] += 1
    for H in (1, 2, 3):
        seen = set()
        branch(set(market), frozenset(), full, 0)
        assert seen == set(market)
        counts["partitions"] += 1


def exhaustive(n):
    stats = Counter()
    cycles = [(a[0],)+b for k in range(2, n+1)
              for a in combinations(range(n), k) for b in permutations(a[1:])]
    def visit(p, history, used):
        check(n, history, stats)
        for cycle in cycles:
            q = act(p, cycle)
            if all((i, q[i]) not in used for i in cycle):
                visit(q, history + (cycle,), used | edges(q))
    start = tuple(range(n))
    visit(start, (), edges(start))
    print("Order", n, sorted(stats.items()))


def example():
    # In the two-swap history the events are incomparable. In the market
    # (man 0, woman 2) blocks the outcome where only swap (0,1) occurs.
    profile = ((0,2,1,3), (1,0,2,3), (2,3,0,1), (3,2,0,1),
               (1,0,2,3), (0,1,2,3), (3,0,2,1), (2,3,0,1))
    stats = Counter()
    check(4, ((2,3), (0,1)), stats, profile)
    assert stats["empty branches"] == 1
    print("Noncanonical order 4", sorted(stats.items()))


if __name__ == "__main__":
    for n in range(1, 5):
        exhaustive(n)
    example()

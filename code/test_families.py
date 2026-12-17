"""Finite diagnostic for realizing exactly the pairs used by a stable family.

A profile lists the men's orders followed by the women's orders.  Each row
orders opposite-side indices from best to worst.  A permutation maps men to
women.  All matching sets are computed by checking every blocking pair.
"""
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("This diagnostic requires assertions.")


def stable_set(profile):
    n = len(profile) // 2
    left, right = profile[:n], profile[n:]
    ans = []
    for p in permutations(range(n)):
        # Men propose a blocking pair to each woman they prefer to p[i].
        if not any(right[j].index(i) < right[j].index(p.index(j))
                   for i in range(n) for j in left[i][:left[i].index(p[i])]):
            ans.append(p)
    assert ans
    return tuple(ans)


def partners(family):
    n = len(family[0])
    rows = [set() for _ in range(2 * n)]
    for p in family:
        for i, j in enumerate(p):
            rows[i].add(j)
            rows[n + j].add(i)
    return rows


def check(profile, family):
    used = partners(family)
    # Python's stable sort keeps the order within each of the two groups.
    new = tuple(tuple(sorted(row, key=lambda x: x not in neighbors))
                for row, neighbors in zip(profile, used))
    realized = stable_set(new)
    assert set(family) <= set(realized)
    assert partners(realized) == used
    return realized


def record(table, family):
    degrees = list(map(len, partners(family)))
    n = len(degrees) // 2
    thresholds = (sum(degrees[:n]), max(degrees[:n]), max(degrees[n:]), max(degrees))
    for bounds, threshold in zip(table, thresholds):
        for bound in bounds:
            if bound >= threshold:
                bounds[bound] = max(bounds[bound], len(family))


def table_for(n):
    return [dict.fromkeys(range(n, n*n + 1), 0)] + [
        dict.fromkeys(range(1, n + 1), 0) for _ in range(3)]


def exhaustive(n):
    profiles = families = 0
    whole, restricted = table_for(n), table_for(n)
    for profile in product(permutations(range(n)), repeat=2*n):
        profiles += 1
        matchings = stable_set(profile)
        record(whole, matchings)
        for count in range(1, len(matchings) + 1):
            for family in combinations(matchings, count):
                families += 1
                check(profile, family)
                record(restricted, family)
    assert whole == restricted
    print("Order", n, "profiles", profiles, "nonempty families", families)
    print("Whole-profile and family maxima agree")
    for label, row in zip(("pair budget", "men", "women", "both sides"), whole):
        print(label, sorted(row.items()))


def example():
    # Two disjoint two-by-two markets.  Men put the diagonal first, women
    # put the off-diagonal first.  Both sides put outside partners last.
    profile = tuple((i, i ^ 1, i ^ 2, i ^ 3) for i in range(4))
    profile += tuple((i ^ 1, i, i ^ 2, i ^ 3) for i in range(4))
    extremes = ((0, 1, 2, 3), (1, 0, 3, 2))
    assert set(extremes) <= set(stable_set(profile))
    realized = check(profile, extremes)
    assert len(realized) == 4
    print("Order 4 example, two selected matchings, four realized on the same eight pairs")


if __name__ == "__main__":
    exhaustive(3)
    example()

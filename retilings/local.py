"""Count all triangular-graph decompositions of the normalized sheet."""
from itertools import combinations, permutations


def cycle_edges(cycle):
    return frozenset(tuple(sorted((x, cycle[(i+1) % 5]))) for i, x in enumerate(cycle))


def hamilton_cycles():
    return [(0,) + p for p in permutations(range(1, 5)) if p[0] < p[-1]]


def tile_between(lower, upper, cycle):
    """Each base column labels one edge in each of two complementary pentagons."""
    edges = [({i, (i+1) % 5}, lower[x]) for i, x in enumerate(cycle)]
    edges.extend(({(i+2) % 5, (i+4) % 5}, upper[x]) for i, x in enumerate(cycle))
    return tuple(sorted(tuple(sorted((p, q))) for (a, p), (b, q) in combinations(edges, 2) if a & b))


def cycle_type(p):
    left = set(range(5))
    parts = []
    while left:
        x = min(left)
        n = 0
        while x in left:
            left.remove(x)
            n += 1
            x = p[x]
        parts.append(n)
    return tuple(sorted(parts))


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def enumerate_sheet():
    # Coordinates are (column, level), with consecutive levels compatible.
    n = 25
    adj = [sum(1 << j for j in range(n)
               if i//5 != j//5 and (i-j) % 5 in (0, 1, 4))
           for i in range(n)]
    labels = list(combinations(range(5), 2))
    previous = [[j for j in range(i) if set(e) & set(labels[j])]
                for i, e in enumerate(labels)]
    cliques = [s for s in combinations(range(n), 4)
               if all(adj[p] >> q & 1 for p, q in combinations(s, 2))]
    stars = {}
    for s in cliques:
        for e in combinations(s, 2):
            stars.setdefault(e, []).append(s)

    def through(prefix):
        i = len(prefix)
        if i == 10:
            yield tuple(prefix)
            return
        possible = (1 << n) - 1
        for j in previous[i]:
            possible &= adj[prefix[j]]
        for p in prefix:
            possible &= ~(1 << p)
        for p in bits(possible):
            yield from through(prefix + [p])

    def search(depth):
        if depth == 5:
            assert not any(adj)
            return 1
        best = None
        for (p, q), options in stars.items():
            if not adj[p] >> q & 1:
                continue
            active = []
            for s in options:
                if all(adj[a] >> b & 1 for a, b in combinations(s, 2)):
                    active.append(s)
                    if best is not None and len(active) >= len(best[2]):
                        break
            if not active:
                return 0
            if best is None or len(active) < len(best[2]):
                best = p, q, active
        p, q, options = best
        count = 0
        for star in options:
            # Two adjacent K5 edges have a unique common star of size four.
            # Naming its four edges fixes all five K5 symbols.
            start = [p, q] + [v for v in star if v not in (p, q)]
            for t in through(start):
                edges = [(t[i], t[j]) for i, earlier in enumerate(previous) for j in earlier]
                for a, b in edges:
                    adj[a] ^= 1 << b
                    adj[b] ^= 1 << a
                count += search(depth + 1)
                for a, b in edges:
                    adj[a] ^= 1 << b
                    adj[b] ^= 1 << a
        return count
    return search(0)


if __name__ == '__main__':
    count = enumerate_sheet()
    assert count == 12
    print('Labeled decompositions of the 150-edge sheet into five T(5):', count)

    counts = {}
    for p in permutations(range(5)):
        typ = cycle_type(p)
        fixed = sum(cycle_edges(c) == cycle_edges(tuple(p[x] for x in c)) for c in hamilton_cycles())
        assert counts.setdefault(typ, fixed) == fixed
    assert {t: n for t, n in counts.items() if n} == {(1,1,1,1,1): 12, (1,2,2): 4, (5,): 2}
    print('Hamilton cycles fixed by column permutation type', dict(sorted(counts.items())))

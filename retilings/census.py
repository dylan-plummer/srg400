"""Classify the retilings; verify decoration-independent recognition and count the families."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import permutations
import json
import sys

import pynauty
from local import hamilton_cycles, tile_between
from sheet import (HERE, SEEDS, coordinates, covered, develop, example_name, graph6, lift, partition,
                   sheet_tiles, support, transport, unsigned)
sys.path.insert(0, str(HERE.parent / 'family'))
from full_count import fixed_under, free_tile_switches
from structure import recover


def incidence(tiles):
    # Encode each tile by its five four-cliques (the five stars of K5).
    from itertools import combinations
    adj = {i: [] for i in range(260)}
    def join(a, b):
        adj[a].append(b)
        adj[b].append(a)
    for i, tile in enumerate(tiles):
        edges = set(unsigned(tile))
        stars = [s for s in combinations(sorted(support(tile)), 4)
                 if all(e in edges for e in combinations(s, 2))]
        assert len(stars) == 5
        for k, star in enumerate(stars):
            z = 85 + 5*i + k
            join(z, 50+i)
            for p in star:
                join(z, p)
    colours = [set(range(50)), set(range(50, 85)), set(range(85, 260))]
    return pynauty.Graph(260, adjacency_dict=adj, vertex_coloring=colours)


def certify(tiles):
    supports, flags = coordinates(tiles)
    chosen = partition(supports)
    assert len(chosen) == 5
    for degree in (168, 171):
        ports = [[] for _ in range(50)]
        for t, tile in enumerate(tiles):
            for p in supports[t]:
                neighbours = {q if p == a else a for a, q, _ in tile if p in (a, q)}
                assert len(neighbours) == 6
                if degree == 171 and t in chosen:
                    neighbours.add(p)
                ports[p].append(sum(1 << q for q in neighbours))
        with redirect_stdout(StringIO()):
            recover(ports)
    with redirect_stdout(StringIO()):
        free_tile_switches(flags)

    graph = incidence(tiles)
    generators, order, exp, _, _ = pynauty.autgrp(graph)
    group = {tuple(range(85))}
    queue = list(group)
    for g in queue:
        for h in generators:
            u = tuple(h[i] for i in g)
            if u not in group:
                group.add(u)
                queue.append(u)
    assert len(group) == round(order * 10**exp)
    # Conjugacy classes for the exact orbit count on the signed decorations.
    unseen = group.copy()
    terms = []
    while unseen:
        g = min(unseen)
        conj = set()
        for h in group:
            image = [0] * 85
            for i in range(85):
                image[h[i]] = h[g[i]]
            conj.add(tuple(image))
        unseen -= conj
        o, fixed = fixed_under(tiles, flags, g)
        terms.append((o, len(conj), fixed))
    numerator = sum(n*fixed for _, n, fixed in terms)
    count, remainder = divmod(numerator, len(group))
    assert remainder == 0 and sum(n for _, n, _ in terms) == len(group)
    return len(group), sorted(terms), count


def main():
    old = {pynauty.certificate(incidence(develop(s))) for s in SEEDS}
    assert len(old) == 12
    all_certs = set(old)
    for seed in range(12):
        movable, fixed, sheet, slope = sheet_tiles(seed)
        local = {}
        for columns in permutations(range(5)):
            for sign in (1, -1):
                moved = transport(movable, sheet, slope, columns, sign)
                key = tuple(sorted(unsigned(t) for t in moved))
                local.setdefault(key, moved)
        levels = [[25*sheet + 5*x + (slope*x + 2*r) % 5 for x in range(5)] for r in range(5)]
        formula = {tuple(sorted(tile_between(levels[r], levels[(r+1) % 5], c) for r in range(5)))
                   for c in hamilton_cycles()}
        assert set(local) == formula and len(local) == 12
        certs = {pynauty.certificate(incidence(fixed + moved)) for moved in local.values()}
        assert len(certs) == 4 and len(certs - old) == 2
        all_certs.update(certs)
    assert len(all_certs) == 24
    reports = []
    remaining = all_certs - old
    for seed in range(0, 12, 2):
        for sign in (1, -1):
            tiles = covered(seed, sign=sign)
            cert = pynauty.certificate(incidence(tiles))
            remaining.remove(cert)
            order, terms, classes = certify(tiles)
            rec = dict(seed=seed, level_sign=sign, cover_group=order,
                       star_certificate_sha256=sha256(cert).hexdigest(),
                       burnside_order_size_fixed=terms, graph_classes_per_degree=classes)
            reports.append(rec)
            for degree in (168, 171):
                (HERE / 'graphs' / example_name(seed, sign, degree)).write_bytes(graph6(lift(tiles, degree)))
            print(seed, sign, 'cover group', order, 'classes per degree', classes, flush=True)
    assert not remaining
    (HERE / 'counts.json').write_text(json.dumps(reports, indent=2) + '\n')
    print('additional graph classes per degree', sum(r['graph_classes_per_degree'] for r in reports))


if __name__ == '__main__':
    main()

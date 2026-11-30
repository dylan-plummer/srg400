"""Read the unlabelled graph files, check every pair, and recover their covers."""
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import random
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'covers'))
from audit_graphs import (check_parameters, cover_from_blocks, cover_signature, mate,
                          planes)


def main():
    records = json.loads((HERE / 'counts.json').read_text())
    with (HERE.parent / 'covers' / 'audit.tsv').open() as stream:
        historical = {r['cover_bliss_sha256'] for r in csv.DictReader(stream, delimiter='\t')
                      if r['name'].startswith('cover_')}
    assert len(historical) == 12
    seen = set(historical)
    print('graph6\tk\tadjacent_pairs\tnonadjacent_pairs\tlambda\tmu\tzero_quads\tgraph_aut\tcover_aut\tcover_bliss_sha256\tfile_sha256')
    for rec in records:
        sign = 'plus' if rec['level_sign'] == 1 else 'minus'
        expected = None
        pair = {}
        shuffle = list(range(400))
        random.Random(40021 + rec['seed']).shuffle(shuffle)
        for degree in (168, 171):
            path = HERE / 'graphs' / f"sheet_{rec['seed']:02d}_{sign}_{degree}.g6"
            data = nx.from_graph6_bytes(path.read_bytes().strip())
            assert len(data) == 400 and not list(nx.selfloop_edges(data))
            rows = [0] * 400
            for u, v in data.edges():
                a, b = shuffle[u], shuffle[v]
                rows[a] |= 1 << b
                rows[b] |= 1 << a
            group = check_parameters(rows, degree)
            count, fibres = planes(rows, degree)
            assert count == 700 and [len(f) for f in fibres] == [8]*50
            if degree == 171:
                # All zero quadruples lie inside recovered fibres. Count those inducing K4.
                cliques = sum(all(rows[a] >> b & 1 for a, b in combinations(quad, 2))
                              and not (rows[quad[0]] ^ rows[quad[1]] ^ rows[quad[2]] ^ rows[quad[3]]
                                       ^ sum(1 << x for x in quad))
                              for f in fibres for quad in combinations(f, 4))
                assert cliques == 100
            tiles, masks, ports = cover_from_blocks(rows, fibres)
            sig, order = cover_signature(tiles)
            assert order == rec['cover_group']
            if expected is None:
                assert sig not in seen
                seen.add(sig)
                expected = sig
            assert sig == expected
            pair[degree] = rows, mate(rows, degree, tiles, masks, ports, fibres)
            e = 200*degree
            print(path.name, degree, e, 79800-e, 68 if degree == 168 else 74, 72,
                  count, group, order, sig, sha256(path.read_bytes()).hexdigest(), sep='\t', flush=True)
        assert pair[168] == pair[171][::-1]
    assert len(seen) == 24


def compare_archives(root):
    def count_quads(blob):
        graph = nx.from_graph6_bytes(blob.strip())
        assert len(graph) == 400 and set(dict(graph.degree()).values()) == {171}
        rows = [(1 << v) | sum(1 << w for w in graph[v]) for v in range(400)]
        assert len(set(rows)) == 400
        counts = Counter(rows[i] ^ rows[j] for i, j in combinations(range(400), 2))
        total = sum(n*(n-1)//2 for n in counts.values())
        assert total % 3 == 0
        adjacent = defaultdict(list)
        for i, j in graph.edges():
            adjacent[rows[i] ^ rows[j]].append((i, j))
        clique_pairs = sum(all(graph.has_edge(a, b) for a in first for b in second)
                           for pairs in adjacent.values() for first, second in combinations(pairs, 2))
        assert clique_pairs % 3 == 0
        return total//3, clique_pairs//3

    sets = {}
    for name, p in [('rectangles', 'reciprocal_rows_20261125/rectangle20.g6.gz'),
                    ('paired', 'hadamard_clique_spreads_20261125/paired20.g6.gz')]:
        with gzip.open(root / 'work' / p, 'rb') as stream:
            sets[name] = [count_quads(line) for line in stream]
    sets['paired'].append(count_quads((root / 'work/hadamard_clique_spreads_20261125/conference_9_400.g6').read_bytes()))
    kres = root / 'koval/new_srgs_multiorbit_data/out'
    khar = kres / 'family_2026_10_12/g6'
    sets['Kharaghani'] = [count_quads(p.read_bytes()) for p in sorted(khar.glob('khar_*_G2.g6'))
                          if len(p.read_bytes().strip()) == 13304]
    kov = [root / 'koval/srg-open-cases/data/srg400_171_74_72_2f5e8c0d6d124206.g6',
           kres / 'new_srgs_multiorbit/srg400_171_74_72.g6']
    sets['Koval'] = [count_quads(p.read_bytes()) for p in kov]
    for name, values in sets.items():
        assert values and (700, 100) not in values
        print(name, len(values), dict(sorted(Counter(values).items())), sep='\t')


if __name__ == '__main__':
    if sys.argv[1:]:
        compare_archives(Path(sys.argv[1]).resolve())
    else:
        main()

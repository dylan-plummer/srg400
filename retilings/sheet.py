"""Retile the five copies of T(5) on one 25-point sheet and lift the cover."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'covers'))
from from_starters import develop, graph6, partition, unsigned

SEEDS = json.loads((HERE.parent / 'covers' / 'representatives.json').read_text())
TRANSPOSITION = (0, 1, 2, 4, 3)


def support(tile):
    return {p for a, b, _ in tile for p in (a, b)}


def sheet_tiles(seed):
    tiles = develop(SEEDS[seed])
    sheet = int(seed < 6)
    slope = 3 if 1 <= seed <= 5 else 1
    movable = [t for t in tiles if all(p // 25 == sheet for p in support(t))]
    fixed = [t for t in tiles if t not in movable]
    assert len(movable) == 5 and len(fixed) == 30
    edges = {(p, q) for t in movable for p, q, _ in t}
    predicted = set()
    for p, q in combinations(range(25*sheet, 25*sheet+25), 2):
        x, y = divmod(p % 25, 5)
        u, v = divmod(q % 25, 5)
        if x != u and (v-y-slope*(u-x)) % 5 in (0, 2, 3):
            predicted.add((p, q))
    assert edges == predicted and len(edges) == 150
    return movable, fixed, sheet, slope


def transport(movable, sheet, slope, columns, sign):
    def image(p):
        x, y = divmod(p % 25, 5)
        z = columns[x]
        return 25*sheet + 5*z + (slope*z + sign*(y-slope*x)) % 5
    result = []
    for tile in movable:
        edges = []
        for p, q, value in tile:
            a, b = sorted((image(p), image(q)))
            edges.append((a, b, value))
        result.append(tuple(sorted(edges)))
    return result


def covered(seed, columns=TRANSPOSITION, sign=1):
    movable, fixed, sheet, slope = sheet_tiles(seed)
    changed = transport(movable, sheet, slope, columns, sign)
    return sorted(fixed + changed, key=unsigned)


def coordinates(tiles):
    supports = [support(t) for t in tiles]
    flags = {}
    for p in range(50):
        incident = [t for t, s in enumerate(supports) if p in s]
        assert len(incident) == 7
        flags.update({(p, t): c for c, t in enumerate(incident, 1)})
    return supports, flags


def lift(tiles, degree):
    supports, flags = coordinates(tiles)
    special = partition(supports) if degree == 171 else set()
    rows = [0] * 400
    def link(x, y):
        rows[x] |= 1 << y
        rows[y] |= 1 << x
    for t, tile in enumerate(tiles):
        reverse = degree == 171 and t not in special
        for p, q, value in tile:
            c, d = flags[p, t], flags[q, t]
            for x in range(8):
                for y in range(8):
                    parity = ((c & x).bit_count() + (d & y).bit_count()) % 2
                    if parity == ((value < 0) ^ reverse):
                        link(8*p+x, 8*q+y)
        if t in special:
            for p in supports[t]:
                for x, y in combinations(range(8), 2):
                    if ((x ^ y) & flags[p, t]).bit_count() % 2 == 0:
                        link(8*p+x, 8*p+y)
    return rows


def example_name(seed, sign, degree):
    return f"sheet_{seed:02d}_{'plus' if sign == 1 else 'minus'}_{degree}.g6"


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('seed', type=int, choices=range(12))
    parser.add_argument('level_sign', type=int, choices=(-1, 1))
    parser.add_argument('degree', type=int, choices=(168, 171))
    args = parser.parse_args()
    sys.stdout.buffer.write(graph6(lift(covered(args.seed, sign=args.level_sign), args.degree)))

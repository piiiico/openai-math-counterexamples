"""Finite counts for family 185. See README.md for source pins and scope.

Uses all functions in D_m for m = 0..4. The 16 labelled columns are the
binary strings 0000 through 1111 with an infinite tail of zeros.
"""
import argparse
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import sys

COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
SOURCES = {
    "01-introduction.tex": "8abfb85a2dfbd5cd8e59c0304042386d6042e04c2afaa2ade038bbcf3abe7c0b",
    "03-filters.tex": "8e42dc4d8357c73d65a84818660d6e4adb36d623df3393cb045c474397f1060e",
}
LABELS = tuple(f"{i:04b}" for i in range(16))


def require(value, why):
    if not value:
        raise ValueError(why)


def check_sources(folder):
    for name, digest in SOURCES.items():
        require(sha256((folder / name).read_bytes()).hexdigest() == digest,
                "source digest differs for " + name)


def table(m, fault):
    """Construct columns by literal prefix lookup in each labelled function."""
    arguments = ["".join(word) for word in product("01", repeat=m)]
    cols = [bytearray() for _ in LABELS]
    for values in product((0, 1), repeat=len(arguments)):
        f = dict(zip(arguments, values))
        for name, col in zip(LABELS, cols):
            col.append(f[name[:m]])

    if m == 4:
        if fault == "merge":
            cols[-1] = cols[0][:]
        elif fault == "single":
            cols[0][0] ^= 1
        elif fault == "parity":
            cols[-1] = bytearray(sum(row) % 2 for row in zip(*cols[:-1]))
        elif fault == "swap":
            cols[0], cols[-1] = cols[-1], cols[0]
    return cols


def pairs(m, cols, rows):
    """Empty and singleton cases, then 4 joint frequencies per labelled pair."""
    require(len(cols) == 16 and all(len(c) == rows for c in cols), "table size")
    for i, col in enumerate(cols):
        ones = sum(col)
        require(ones * 2 == rows, f"column {LABELS[i]} has {ones} ones, expected {rows//2}")
    # Each byte stands for one row. With only 0 and 1 entries AND counts
    # joint membership exactly. All singleton totals are known at this point.
    vectors = [int.from_bytes(col, "little") for col in cols]
    aliased = 0
    for i, j in combinations(range(16), 2):
        both = (vectors[i] & vectors[j]).bit_count()
        seen = (both, rows//2 - both, rows//2 - both, both)  # 00, 01, 10, 11
        together = (i >> (4-m)) == (j >> (4-m))
        expected = (rows//2, 0, 0, rows//2) if together else (rows//4,) * 4
        require(seen == expected,
                f"balanced columns {LABELS[i]},{LABELS[j]} give {seen}, expected {expected}")
        aliased += together
    return aliased


def histogram(m, cols):
    """Take one representative of each length-m prefix, then count full words."""
    representatives = cols[::1 << (4-m)]
    counts = [0] * (1 << len(representatives))
    for bits in zip(*representatives):
        index = 0
        for bit in bits:
            index = index*2 + bit
        counts[index] += 1
    return counts


def margins(counts):
    """All wildcard counts in product order over '01*'. No uniformity assumed."""
    if len(counts) == 1:
        return counts
    half = len(counts)//2
    zero = margins(counts[:half])
    one = margins(counts[half:])
    return zero + one + [a+b for a,b in zip(zero, one)]


def patterns(width):
    return ["".join(p) for p in product("01*", repeat=width)]


def compare(m, counts):
    """Expand columns then rows. Hold at most 2^8 by 3^8 counters at once."""
    q = 1 << m
    high = q//2
    low = q - high
    depth = 1 << low
    # In table[k][j], k specifies the high bits completely and j can
    # contain wildcards on the low bits. Expand the high bits one j at a time.
    table = [margins(counts[k:k+depth]) for k in range(0, len(counts), depth)]
    first, last = patterns(high), patterns(low)
    wanted = {r: [1 << (q - r - (high - p.count("*"))) for p in first]
              for r in range(low+1)}
    checked = missed = 0
    first_error = None
    for suffix, vector in zip(last, zip(*table)):
        observed = margins(list(vector))
        expected = wanted[low - suffix.count("*")]
        require(len(observed) == len(expected), "margin shape")
        checked += len(observed)
        if observed != expected:
            for prefix, got, need in zip(first, observed, expected):
                if got != need:
                    missed += 1
                    word = prefix + suffix
                    error = (q - word.count("*"), word, got, need)
                    if first_error is None or error < first_error:
                        first_error = error
    require(checked == 3**q, "missed prescriptions")
    if first_error:
        r, word, got, need = first_error
        raise ValueError(f"{missed}/{checked} wrong, smallest r={r}, "
                         f"pattern {word} gives {got}, expected {need}")
    return checked


def labels(m, cols):
    """Check row identities separately. Frequencies cannot see a label swap."""
    q = 1 << m
    for i, col in enumerate(cols):
        shift = q - 1 - (i >> (4-m))
        for k, actual in enumerate(col):
            expected = (k >> shift) & 1
            if actual != expected:
                raise ValueError(f"all frequencies pass but function {k} on "
                                 f"column {LABELS[i]} gives {actual}, expected {expected}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="also check local build/sections digests")
    parser.add_argument("--fault", choices=("single", "merge", "parity", "swap"))
    args = parser.parse_args()
    if args.sources:
        check_sources(args.sources)
    print("openai/math", COMMIT)
    print("m  arguments  functions  colliding_pairs/120  partial_patterns")
    previous = total = 0
    for m in range(5):
        q = 1 << m
        cols = table(m, args.fault)
        rows = len(cols[0])
        require(rows == 2**q, "block size")
        require(rows >= 2*previous, "block growth")
        aliased = pairs(m, cols, rows)
        checked = compare(m, histogram(m, cols))
        labels(m, cols)
        print(m, q, rows, f"{aliased}/120", checked, sep="  ")
        previous += rows
        total += checked
    print(f"RESULT: {total} partial prescriptions in blocks m=0..4 agree, "
          "with all 600 labelled pair tables and all function labels checked. "
          "Scope: finite column counts only.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit("FAIL: " + str(error))

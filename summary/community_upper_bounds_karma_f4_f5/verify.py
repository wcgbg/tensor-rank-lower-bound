"""Check the twelve multiplication tables using integer arithmetic."""
import argparse
import csv
import hashlib
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TABLE = "upper_bounds_karma_f4_f5.csv"
HEADER = "problem q n prev_lb prev_ub new_ub delta basis_poly_or_ring notes".split()
# (problem, field order, dimension, recorded lower and upper bounds, modulus)
CASES = [
    ("truncated", 4, n, 2*n, old, f"x^{n}")
    for n, old in enumerate((14, 17, 20, 23, 27, 30), 6)
] + [
    ("extfield", 5, 7, 15, 17, "x^7+x+1"),
    ("extfield", 5, 8, 17, 20, "x^8+2"),
    ("extfield", 5, 9, 19, 23, "x^9+x^2+2x+3"),
    ("extfield", 5, 10, 21, 26, "x^10+x^2+x+3"),
    ("cyclic", 4, 8, 16, 20, "x^8-1"),
    ("negacyclic", 4, 8, 16, 20, "x^8+1"),
]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def filename(case):
    kind, q, n = case[:3]
    return f"witnesses/{kind}_q{q}_n{n}_r{3*n-5}.txt"


def check_files():
    names = {filename(c) for c in CASES} | {"README.md", TABLE, "verify.py"}
    manifest = "SHA256SUMS.txt"
    paths = list(ROOT.rglob("*"))
    require(all(not p.is_symlink() for p in paths), "symbolic link")
    require({p.relative_to(ROOT).as_posix() for p in paths} ==
            names | {manifest, "witnesses"}, "unexpected file set")
    expected = [hashlib.sha256((ROOT / name).read_bytes()).hexdigest() + "  " + name
                for name in sorted(names)]
    require((ROOT / manifest).read_text(encoding="ascii").splitlines() == expected,
            "checksum mismatch")
    with (ROOT / TABLE).open(newline="", encoding="utf-8") as stream:
        header, *rows = csv.reader(stream)
    require(header == HEADER and len(rows) == len(CASES), "table layout")
    for row, case in zip(rows, CASES):
        kind, q, n, low, high, poly = case
        r = 3*n - 5
        fields = [kind, q, n, low, high, r, high-r, poly]
        require(len(row) == len(HEADER) and row[:-1] == list(map(str, fields))
                and row[-1].strip(), filename(case))
    return sum(int(row[6]) for row in rows)


def digits(code, n):
    return [(code // 5**i) % 5 for i in range(n)]


def remainder(poly, divisor):
    # Both inputs use ascending powers. The divisor is monic.
    a = poly[:]
    d = len(divisor) - 1
    for i in range(len(a)-1, d-1, -1):
        if a[i]:
            for j in range(d):
                a[i-d+j] = (a[i-d+j] - a[i]*divisor[j]) % 5
    return (a + [0]*d)[:d]


def first_irreducible(n, label):
    # Every reducible polynomial has a factor of degree at most floor(n/2).
    factors = [digits(k, d) + [1] for d in range(1, n//2+1) for k in range(5**d)]
    for code in range(5**n):
        f = digits(code, n) + [1]
        if all(any(remainder(f, g)) for g in factors):
            parts = []
            for i in reversed(range(n+1)):
                power = "" if i == 0 else "x" if i == 1 else f"x^{i}"
                if f[i]:
                    parts.append(("" if i and f[i] == 1 else str(f[i])) + power)
            require("+".join(parts) == label, label)
            return f
    raise ValueError(label)


def arithmetic(q):
    if q == 5:
        return (lambda x, y: (x+y) % 5, lambda x, y: (x*y) % 5,
                lambda x, y: (x-y) % 5)

    def product(x, y):
        z = (x if y & 1 else 0) ^ (x << 1 if y & 2 else 0)
        return z ^ 7 if z & 4 else z

    return (lambda x, y: x ^ y, product, lambda x, y: x ^ y)


def column_rank(columns, q, mul, sub):
    pivots = {}
    for col in columns:
        for i in range(len(col)):
            if col[i] == 0:
                continue
            if i not in pivots:
                inv = next(k for k in range(1, q) if mul(col[i], k) == 1)
                pivots[i] = [mul(inv, v) for v in col]
                break
            col = [sub(x, mul(col[i], y)) for x, y in zip(col, pivots[i])]
    return len(pivots)


def translate(terms):
    def shift(v, dual):
        result = [0]*8
        for j in range(8):
            for i in range(j+1):
                if comb(j, i) % 2:
                    if dual:
                        result[j] ^= v[i]
                    else:
                        result[i] ^= v[j]
        return result
    return [[shift(a, True), shift(b, True), shift(c, False)] for a, b, c in terms]


def check(case, terms, flip):
    kind, q, n, _, _, label = case
    add, mul, sub = arithmetic(q)
    r = 3*n - 5
    require(len(terms) == r and all(len(t) == 3 and
            all(len(v) == n and all(x in range(q) for x in v) for v in t)
            for t in terms), filename(case))
    asym = sum(a != b for a, b, c in terms)
    require(asym == (22 if q == 5 and n == 10 else 0), "input symmetry")
    if flip:
        terms[0][2][0] = add(terms[0][2][0], 1)
    columns = [[mul(x, y) for x in a for y in b] for a, b, c in terms]
    rank = column_rank(columns, q, mul, sub)
    f = first_irreducible(n, label) if q == 5 else None
    bad = int(rank != r)
    deleted = [0]*r
    for h in range(n*n):
        degree = h // n + h % n
        if f:
            target = remainder([0]*degree + [1], f)
        else:
            if kind != "truncated":
                degree %= n
            target = [int(k == degree) for k in range(n)]
        for k, goal in enumerate(target):
            pieces = [mul(col[h], t[2][k]) for col, t in zip(columns, terms)]
            total = 0
            for value in pieces:
                total = add(total, value)
            bad += total != goal
            for index, value in enumerate(pieces):
                deleted[index] += sub(total, value) != goal
    bad += deleted.count(0)
    print(filename(case), f"rank={rank}/{r} min_deletion_errors={min(deleted)}",
          f"unequal_inputs={asym} BAD={bad}")
    return bad, n*n, n**3, rank, r-deleted.count(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force-fail", action="store_true")
    flip = parser.parse_args().force_fail
    delta = check_files()
    data = {}
    for case in CASES:
        lines = (ROOT / filename(case)).read_text(encoding="ascii").splitlines()
        data[case] = [[list(map(int, v.split(","))) for v in line.split("|")]
                      for line in lines]
    require(translate(data[CASES[2]]) == data[CASES[-2]] == data[CASES[-1]],
            "translation mismatch")
    checks = [check(c, data[c], flip) for c in CASES]
    bad, pairs, coords, rank, deletions = map(sum, zip(*checks))
    print(f"FloatOps=0 FILES={len(checks)} DELTA={delta} PAIRS={pairs}",
          f"COORDS={coords} RANK_SUM={rank} DELETIONS={deletions} BAD={bad}")
    return int(bad != 0)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, csv.Error, IndexError) as error:
        print("BAD=1", error)
        raise SystemExit(1)

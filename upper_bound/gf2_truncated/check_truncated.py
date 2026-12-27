#!/usr/bin/env python3
"""Check a bilinear scheme for a*b mod x^n over GF(2). Usage: verify.py FILE [n=11]
Each line 'A B C' (hex) means: (sum of a_i, i in A) * (sum of b_j, j in B) is added to output bits C.
Both sides are bilinear in (a, b), so they agree on all inputs iff they agree on every pair of
basis vectors (x^i, x^j). This checks all n*n pairs, which is a complete proof. Add --all to also
test all 2^(2n) input pairs directly (slow)."""
import sys
args = [a for a in sys.argv[1:] if a != '--all']
n = int(args[1]) if len(args) > 1 else 11; N = 1 << n
rows = [tuple(int(x, 16) for x in l.split()) for l in open(args[0]) if l.strip()]
def scheme(a, b):
    s = 0
    for A, B, C in rows:
        if bin(A & a).count('1') & 1 and bin(B & b).count('1') & 1: s ^= C
    return s
def true(a, b):
    t = 0
    for j in range(n):
        if b >> j & 1: t ^= a << j
    return t & (N - 1)
pairs = [(1 << i, 1 << j) for i in range(n) for j in range(n)]
if '--all' in sys.argv: pairs = ((a, b) for a in range(N) for b in range(N))
for a, b in pairs:
    if scheme(a, b) != true(a, b): sys.exit(f"FAIL a={a:x} b={b:x}")
print(f"OK: rank {len(rows)} scheme computes a*b mod x^{n} over GF(2)")

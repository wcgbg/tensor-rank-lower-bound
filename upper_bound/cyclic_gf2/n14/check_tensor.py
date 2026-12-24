#!/usr/bin/env python3
"""Independent check: does a list of 35 products of binary linear forms
give multiplication in F2[x]/(x^14-1)?  Tensor test, no polynomial code.

Each line of the certificate: three 14-bit masks a b c.
Product term i contributes  (a_i . x)(b_i . y) * c_i  to the output,
where (a . x) = parity of popcount(a & x).
Target tensor: T[i][j][k] = 1 iff (i + j) mod 14 == k.
Check: sum_i  a_i (x) b_i (x) c_i  ==  T  over F2, entry by entry (2744 entries).
"""
import sys

N = 14
path = sys.argv[1] if len(sys.argv) > 1 else "c14_r35.txt"
terms = []
for line in open(path):
    if line.strip():
        a, b, c = (int(t, 16) for t in line.split())
        terms.append((a, b, c))

def bit(mask, idx):
    return (mask >> idx) & 1

S = [[[0] * N for _ in range(N)] for _ in range(N)]
for a, b, c in terms:
    for i in range(N):
        aval = bit(a, i)
        if not aval:
            continue
        for j in range(N):
            if not bit(b, j):
                continue
            for k in range(N):
                if bit(c, k):
                    S[i][j][k] ^= 1

T = [[[1 if (i + j) % N == k else 0 for k in range(N)] for j in range(N)] for i in range(N)]
bad = sum(1 for i in range(N) for j in range(N) for k in range(N) if S[i][j][k] != T[i][j][k])
print(f"terms={len(terms)} entries=2744 mismatches={bad}")
sys.exit(0 if bad == 0 and len(terms) == 35 else 1)

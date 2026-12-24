# Cyclic product over GF(2), n = 14: rank 35 upper bound

Upper bound only. No lower bound is claimed here.

- `c14_r35.txt`: 35 rank-one terms, one line per term: three 14-bit hex masks `a b c`.
- `check_tensor.py`: stdlib-only checker. It builds the sum of the 35 rank-one tensors over GF(2) and compares it entry by entry with the cyclic target T[i][j][k] = 1 iff (i+j) mod 14 == k.

Run:

    python3 check_tensor.py c14_r35.txt

Expected output: `terms=35 entries=2744 mismatches=0`

sha256 of c14_r35.txt: bdc346482b4981c2af87ea618a774f4e80c14b5378d11643fc4808dd8a2b524a

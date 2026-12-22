# GF(2) truncated-product upper bounds: n = 10 (rank 30) and n = 11 (rank 34)

Two bilinear schemes for multiplication modulo x^n over GF(2).

- `t10_rank30.txt`: 30 products for n = 10 (Wang's table in `summary/prev_results_polynomial/prev_results.csv` lists 31). Found independently by pallav0107 (manifest timestamped before issue #2; preprint https://pallav0107.github.io/papers/truncated-products/ and arXiv https://arxiv.org/abs/2612.34217) and by SLIME; credit both.
- `t11_rank34.txt`: 34 products for n = 11 (the table lists 36). SLIME's.

- `t9_rank25.txt`: 25 products for n = 9 over GF(2) (table row was 27, Cenk-Ozbudak). Found independently by pallav0107 (manifest timestamped 2 Dec, before issue #2; preprint https://pallav0107.github.io/papers/truncated-products/ and arXiv https://arxiv.org/abs/2612.34217) and by SLIME (scheme posted on issue #2, comment 7565629639, 9 Dec). Credit both. Valid over F2 only; no integer identity is claimed.

File format: each line `A B C` in hex. The scheme outputs the bits C whenever the parity of the bits of `a` selected by A and the parity of the bits of `b` selected by B are both 1.

Check (exact, uses bilinearity so the 121 or 100 basis pairs decide correctness):

    python3 check_truncated.py t10_rank30.txt 10
    python3 check_truncated.py t11_rank34.txt 11

Output: `OK: rank 30 scheme computes a*b mod x^10 over GF(2)` and `OK: rank 34 ...`.
Add `--all` to test all 2^(2n) input pairs directly (slow).

SHA-256: t10_rank30.txt a100348b4fe1aff60d82336737800c6a9e04c96bf656a61e76f5dca94f5a195f, t11_rank34.txt 805f4d61005d07004fb0b687a2a6a9a08b244c29fbe08d45bf533d19ccdcf633.

This directory is outside the Bazel build and does not change the verifier or the lower-bound certificates. It is only an upper-bound witness check.

## Lean check (independent of the Python script)

`check_truncated.lean` restates the same basis-pair check in Lean 4 and asks the kernel to decide it:

    ~/.elan/bin/lean upper_bound/gf2_truncated/check_truncated.lean   # Lean 4.37.1, exit 0 = both schemes pass

A corrupted copy (one bit of the first n=10 row changed) fails with `decide proved that the proposition ... is false`.

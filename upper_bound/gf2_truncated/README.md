# GF(2) truncated-product upper bounds: n = 9 to 14, 22, 25, 28, 29

Bilinear schemes for multiplication modulo x^n over GF(2).

- `t10_rank30.txt`: 30 products for n = 10 (Wang's table in `summary/prev_results_polynomial/prev_results.csv` lists 31). Found independently by pallav0107 (manifest timestamped before issue #2; preprint https://pallav0107.github.io/papers/truncated-products/ and arXiv https://arxiv.org/abs/2612.34217) and by SLIME; credit both.
- `t11_rank34.txt`: 34 products for n = 11 (the table lists 36). SLIME's.
- `t12_rank40.txt`: 40 products for n = 12 over GF(2). No n = 12 row exists in the table. Built by SLIME by restricting pallav0107's n = 13 rank-42 witness (`witnesses/t13_r42.json` in https://github.com/pallav0107/gf2-truncated-products, CC BY 4.0) to the indices below 12: coordinate 12 is dropped from every factor, and two terms whose factor became empty are removed, giving 40. The n = 13 witness builds on karma012382's idea (https://github.com/karma012382/finite-field-tensor-decompositions-v1). Credit pallav0107 and karma012382 with it. Valid over F2 only.

- `t13_rank42.txt`, `t14_rank47.txt`, `t22_rank83.txt`, `t25_rank98.txt`, `t28_rank113.txt`, `t29_rank118.txt`: schemes for n = 13, 14, 22, 25, 28, 29 over GF(2), copied unchanged from pallav0107's witnesses (https://github.com/pallav0107/gf2-truncated-products, CC BY 4.0; `witnesses/t*_r*.txt`, header comment lines removed). The table has no GF(2) truncated row for these n. Credit pallav0107. Valid over F2 only. Each passes `check_truncated.py` (see below).

- `t9_rank25.txt`: 25 products for n = 9 over GF(2) (table row was 27, Cenk-Ozbudak). Found independently by pallav0107 (manifest timestamped 2 Dec, before issue #2; preprint https://pallav0107.github.io/papers/truncated-products/ and arXiv https://arxiv.org/abs/2612.34217) and by SLIME (scheme posted on issue #2, comment 7565629639, 9 Dec). Credit both. Valid over F2 only; no integer identity is claimed.

File format: each line `A B C` in hex. The scheme outputs the bits C whenever the parity of the bits of `a` selected by A and the parity of the bits of `b` selected by B are both 1.

Check (exact, uses bilinearity so the 121 or 100 basis pairs decide correctness):

    python3 check_truncated.py t10_rank30.txt 10
    python3 check_truncated.py t11_rank34.txt 11
    python3 check_truncated.py t12_rank40.txt 12   # the Lean check below covers n = 10 and 11 only
    python3 check_truncated.py t13_rank42.txt 13
    python3 check_truncated.py t14_rank47.txt 14
    python3 check_truncated.py t22_rank83.txt 22
    python3 check_truncated.py t25_rank98.txt 25
    python3 check_truncated.py t28_rank113.txt 28
    python3 check_truncated.py t29_rank118.txt 29

Output: `OK: rank 30 scheme computes a*b mod x^10 over GF(2)` and `OK: rank 34 ...`.
Add `--all` to test all 2^(2n) input pairs directly (slow).

SHA-256: t10_rank30.txt a100348b4fe1aff60d82336737800c6a9e04c96bf656a61e76f5dca94f5a195f, t11_rank34.txt 805f4d61005d07004fb0b687a2a6a9a08b244c29fbe08d45bf533d19ccdcf633, t12_rank40.txt 89e88529a7cecdeed2b1960f4e731aa9a446decad6a67de2e7e5c2b7a20c46e0.

SHA-256 for the six files added here: 

This directory is outside the Bazel build and does not change the verifier or the lower-bound certificates. It is only an upper-bound witness check.

## Lean check (independent of the Python script)

`check_truncated.lean` restates the same basis-pair check in Lean 4 and asks the kernel to decide it:

    ~/.elan/bin/lean upper_bound/gf2_truncated/check_truncated.lean   # Lean 4.37.1, exit 0 = both schemes pass

A corrupted copy (one bit of the first n=10 row changed) fails with `decide proved that the proposition ... is false`.

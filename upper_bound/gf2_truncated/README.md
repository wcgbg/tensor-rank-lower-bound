
## n = 14 (rank 48)

- `t14_rank48.txt`: 48 products for n = 14 over GF(2). The prev_results table has no GF(2) truncated row for n = 12 to 14, so this is the first upper bound for n = 14 in the table. It is not a new best: Pokhriyal's published value is 47. Obtained from karma012382's n = 15 witness (f2_T15_R51, tag v1.3.3) masked to 14 bits, then a local flip walk.
- Check: `python3 check_truncated.py t14_rank48.txt 14` prints `OK: rank 48 scheme computes a*b mod x^14 over GF(2)`.
- SHA-256 of t14_rank48.txt: 3350ed4f733bbd60a68b0be3392061f21d7ff65b9e59d5605abfc12e265485e9.

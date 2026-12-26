# GF(2) truncated-product upper bounds: n = 13, 22, 25, 28, 29 (and a witness for n = 14)

Bilinear schemes for multiplication modulo x^n over GF(2), by Pallav Pokhriyal
(https://github.com/pallav0107/gf2-truncated-products). The F2 rows of
`summary/prev_results_polynomial/prev_results.csv` stop at n = 11, so these are new sizes rather than
corrections; the "previous best" column below is the lowest value published for that n anywhere we know of.

| n | previous best | listed in | this scheme | Bitcoin block | sha256 of the .json |
|---:|---:|---|---:|---:|---|
| 13 | 43 | arXiv:2612.34217, Table I; karma012382 v1.3.3 (23 Dec 2026) | **42** | 981434 | `295f0f0ba57afb0316a7a153cc30e1e88bcba8143603087ed844b3c36afd5890` |
| 22 | 84 | arXiv:2612.34217, Table I; karma012382 v1.3.3 | **83** | 981499 | `37c62e0d7b371b38af7fc0ae877a25aa1bd05fd8a3cd2405b467ce1d6626eaa3` |
| 25 | 99 | arXiv:2612.34217, Table I | **98** | 981503 | `e3e44cbf2f618ed00beab13409922d8b74fff34e9614cca56e29b7f61043fb6b` |
| 28 | 114 | arXiv:2612.34217, Table I | **113** | 981503 | `e0b865cb1e750ac934c271dfd9a043b8b83e83af96fbd1f3033bd3082bc51c43` |
| 29 | 119 | arXiv:2612.34217, Table I | **118** | 981503 | `e1be4df61ac05554a4b85ca2d3581bdaa4fad21aa97042f8e111b88406481a2a` |

The schemes for n = 13, 22, 25, 28, 29 build on an idea in the witnesses published by karma012382,
https://github.com/karma012382/finite-field-tensor-decompositions-v1 (v1.3.3, CC BY 4.0;
doi:10.5281/zenodo.25573159). Our thanks.

## Witness for a value already published

This one is **not** an improvement. It uses exactly the number of multiplications already published for
n = 14; it is here because no explicit algorithm was published alongside that value, so until now the
value could not be checked against one. viftode4/SLIME checked this file independently on issue #2
(comment 8067925955).

| n | published value | listed in | this witness | Bitcoin block | sha256 of the .json |
|---:|---:|---|---:|---:|---|
| 14 | 47 | arXiv:2612.34217, Table I | 47 | 981549 | `5accc95a09f506f391aa8c4b75f967fc538760a5e23995868c318b1d188af49c` |

## File format

`t<n>_rank<R>.txt`: each line `A B C` in hex. The scheme outputs the bits `C` whenever the parity of the
bits of `a` selected by `A` and the parity of the bits of `b` selected by `B` are both 1. This is the format
of `upper_bound/gf2_truncated/` (PR #9).

`f2_T<n>_R<R>.json`: the same scheme as lists `u`, `v`, `w` of `[index, coefficient]` pairs. These are the
exact bytes the Bitcoin timestamps cover; the `.txt` files are the same products in the format above.

## Check

`check_truncated.py` is the checker from `upper_bound/gf2_truncated/` (PR #9), copied here unchanged so this
directory stands alone; its sha256 is below. For every pair of basis vectors (x^i, x^j) it compares the
scheme with a*b mod x^n. The map is bilinear, so those n^2 pairs decide correctness.

    python3 check_truncated.py t13_rank42.txt  13
    python3 check_truncated.py t14_rank47.txt  14
    python3 check_truncated.py t22_rank83.txt  22
    python3 check_truncated.py t25_rank98.txt  25
    python3 check_truncated.py t28_rank113.txt 28
    python3 check_truncated.py t29_rank118.txt 29

Output is in `check_output.txt`: `OK: rank 42 scheme computes a*b mod x^13 over GF(2)`, and so on.
Add `--all` to test all 2^(2n) input pairs directly (only feasible for the smaller n here).

That the check bites, on this same checker and these same files: changing one bit of the first output mask
of `t13_rank42.txt` gives `FAIL a=20 b=20`, and deleting any one of the 42 products gives `FAIL a=10 b=2`.
Both exit non-zero.

## Timestamps

Each `.json` is timestamped with OpenTimestamps; the proofs (`.ots`) are in
https://github.com/pallav0107/gf2-truncated-products next to the files, and are not duplicated here.
Without a Bitcoin node, `ots info` prints the block height and the merkle root the proof commits to, in the
byte order block explorers use. Block 981434 (2026-12-24 13:33:11 UTC) merkle root
`68d6593b36b898429c1d95a55e88092f7af031219d51c70abf2b4fbb024f757c`; block 981499 (2026-12-25 02:45:17 UTC)
`12e340805a14ee16c59175170ce777094b6b907a974e08bc1a33e48d2388d7ff`; block 981503 (2026-12-25 02:55:13 UTC)
`b61b4161724b404c9f4bd7616ce0342cd5d4a27d361c1d7e5ecb414f57dcd17d`; block 981549 (2026-12-25 11:52:22 UTC)
`4eff15bf33982f0f7232c1ae91fab6f6a7c255c32265b9ccaab1b5f53fabe804`.

## Scope

This directory is outside the Bazel build. It changes no existing file: not the verifier, not the lower-bound
certificates, and not `prev_results.csv` — the table rows are left to the maintainer, as in PR #14.
Valid over F2 only; no integer identity is claimed. `SHA256SUMS.txt` hashes every file here.

Context: P. Pokhriyal, *Fewer Multiplications for Truncated Binary Polynomial Products: New Bilinear Upper
Bounds with Lean Certificates*, arXiv:2612.34217 (submitted to IEEE Transactions on Computers).
Discussion: issue #2. Licence: CC BY 4.0 for the schemes; `check_truncated.py` is from PR #9.

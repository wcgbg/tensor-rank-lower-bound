# Twelve multiplication schemes over GF(4) and GF(5)

Kangsu Kim (KΛRMA Research) · [ORCID 0009-0003-3133-8151](https://orcid.org/0009-0003-3133-8151) · KARMA082@proton.me

These explicit bilinear schemes lower twelve entries in the [polynomial multiplication table](https://github.com/wcgbg/tensor-rank-lower-bound/blob/9db3d215267932ba3e8801a10655a2d538ed13d8/summary/prev_results_polynomial/prev_results.csv) by a total of 14. Each scheme uses `3n − 5` products in the base field.

| Product | n | Previous upper bound | Products | Reduction |
|---|---:|---:|---:|---:|
| GF(4) truncated | 6 | 14 | 13 | 1 |
| GF(4) truncated | 7 | 17 | 16 | 1 |
| GF(4) truncated | 8 | 20 | 19 | 1 |
| GF(4) truncated | 9 | 23 | 22 | 1 |
| GF(4) truncated | 10 | 27 | 25 | 2 |
| GF(4) truncated | 11 | 30 | 28 | 2 |
| GF(5) extension | 7 | 17 | 16 | 1 |
| GF(5) extension | 8 | 20 | 19 | 1 |
| GF(5) extension | 9 | 23 | 22 | 1 |
| GF(5) extension | 10 | 26 | 25 | 1 |
| GF(4) cyclic | 8 | 20 | 19 | 1 |
| GF(4) negacyclic | 8 | 20 | 19 | 1 |

The [CSV](upper_bounds_karma_f4_f5.csv) records both endpoints of each previous interval. Its `delta` is the previous upper bound minus the number of products.

## Coordinates and construction

Each line of a witness gives three comma-separated vectors in the form `a|b|c`. Its contribution on inputs u and v is (a · u)(b · v)c. All vectors use the power basis in ascending degree. In GF(4), the digits 0, 1, 2, 3 denote 0, 1, ω, ω + 1 with ω² + ω + 1 = 0. In GF(5), digits denote residues modulo 5.

**Truncated products.** The six symmetric schemes compute modulo xⁿ. With s = n − 2, write eᵢ for coefficient extraction, z = eₛ and w = eₛ₊₁ + e₂. The five forms z, z + e₀, z + e₁, w and w + e₀ complement evaluations of the first s coefficients. The output vectors recombine the products into the first n coefficients.

**Field extensions.** The moduli in increasing dimension are x⁷ + x + 1, x⁸ + 2, x⁹ + x² + 2x + 3 and x¹⁰ + x² + x + 3. Each is the first monic irreducible in lexicographic order on the coefficients from degree n − 1 down to 0. We found no earlier explicit schemes for these four entries in that basis in the repository, its open pull requests or the arXiv and Zenodo records we reviewed.

The bounds follow from elliptic interpolation as in H. Randriambololona, [Bilinear complexity of algebras and the Chudnovsky-Chudnovsky interpolation method](https://arxiv.org/abs/1107.0336), *Journal of Complexity* (2012), Proposition 4.3(b). The curve y² = x³ + 3x over GF(5) has ten rational points and five places of degree two. Using all ten rational points and n − 5 quadratic places gives total degree 2n and cost 10 + 3(n − 5). The witnesses for n = 7, 8, 9 are symmetric. For n = 10, the displayed scheme is asymmetric with a ≠ b in 22 of its 25 terms.

**Two derived entries.** In characteristic two, x⁸ − 1 = x⁸ + 1 = (x + 1)⁸. Substituting x ↦ x + 1 in the inputs and the output transports the truncated scheme for n = 8 to the cyclic product. The same file contents give the negacyclic product. The substitution is its own inverse.

## Verification

Run from this directory with Python 3.9 or later. Only the standard library is required.

```sh
python3 -I -B -X utf8 verify.py
```

The checker verifies the 15 digests in `SHA256SUMS.txt`, the CSV, the first irreducible moduli and the translation term by term. It checks 873 ordered basis pairs and all 7,739 output coordinates using integer arithmetic. Bilinearity extends the identities to arbitrary inputs.

For each file the columns a ⊗ b have full column rank. Each of the 243 single-term deletions changes at least one coordinate. These tests certify upper bounds and irredundancy of the displayed sums. The minimum ranks remain open.

The normal run exits with code 0 and `BAD=0`. Adding `--force-fail` changes the first output coefficient of one term per file in memory and yields exit code 1.

## AI assistance

AI tools assisted with scheme search, exact integer verification, independent checks, and drafting. The author directed the research, reviewed all results, and takes full responsibility for the content.

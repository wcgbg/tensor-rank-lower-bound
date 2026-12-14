# Community upper bounds

Upper bounds found by others (flip-graph searches and curve-interpolation constructions) that are below the
`ub` in `../prev_results_polynomial/prev_results.csv`. `upper_bounds.csv` has the same keys (problem,p,m,q,n),
the previous `ub` and its reference copied from `prev_results.csv`, the new `ub`, the witness file and who found it.
These are not published results; the discussion is in issue #2. `prev_results.csv` is untouched.

Recheck (standard library only, about a second):

    python3 summary/community_upper_bounds/verify.py

Each witness is a list of rank-one terms; the checker evaluates all basis pairs (i,j), which proves the
bilinear identity, and checks the term count equals the stated rank. Formats: `gf2_*` lines `a b c` as hex
bitmasks over F2[x]/(x^n); `f3_*` lines `a|b|c` (or three digit strings), entry k is the coefficient of x^k,
T = mod x^n, C = mod x^n-1, N = mod x^n+1. T12 over F2 (rank 38) is from pallav0107's comment of 10 Dec; the
prior value is left blank because it was compared there with derived formulas rather than a table entry.

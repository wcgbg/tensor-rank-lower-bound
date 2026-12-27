# GF(2) truncated-product schemes from KARMA Research (Kangsu Kim, karma012382)

Four bilinear schemes for the truncated product modulo x^N over GF(2), from the KΛRMA Research release v1.3.3 of finite-field-tensor-decompositions-v1 (https://github.com/karma012382/finite-field-tensor-decompositions-v1, tag v1.3.3). The schemes were found and verified by Kangsu Kim (KΛRMA Research, karma012382); this PR adds them here with their attribution, at karma012382's request in issue #2.

| file | N | rank |
|---|---|---|
| t16_rank56.txt | 16 | 56 |
| t19_rank69.txt | 19 | 69 |
| t20_rank74.txt | 20 | 74 |
| t21_rank79.txt | 21 | 79 |

Format: one term per line, `A B C` in hex. Bit i of A selects a_i, bit j of B selects b_j, and C is the set of output bits added when the two selected sums are both odd. This is the same format as upper_bound/gf2_truncated/check_truncated.py.

Check (all n*n basis pairs; complete by bilinearity):

    python3 check_truncated.py t16_rank56.txt 16
    python3 check_truncated.py t19_rank69.txt 19
    python3 check_truncated.py t20_rank74.txt 20
    python3 check_truncated.py t21_rank79.txt 21

Output is in check_output.txt (all four print OK). SHA-256 hashes are in SHA256SUMS.txt.

The source witnesses (JSON, bitmask triples) and karma's own verifier are in karma's release. Running `python3 -I -B -X utf8 -W error verify_witnesses.py` from that release gives WITNESSES PASS, TOTAL_BAD=0 for these rows.

This PR changes no existing file and does not edit prev_results.csv. Whether to update the table rows is up to the maintainer.

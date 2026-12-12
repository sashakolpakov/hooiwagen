# Independent review of the exploratory B=32 extension

The peer's `unitary-neighbor-dp/check.py` correctly computes the theta section
through squared energy 32 for the supplied degree-32 neighbor. This was a
subsequent exploratory extension of the separately frozen B=4 main run, not a
predeclared B=32 holdout. The original source and results were not modified.

`review_peer_extension.py` imports neither DP implementation. It verified the
first five total coefficients against the frozen B=4 output, and also compared
the integral fiber and all three nonzero representative fibers separately:

    [1, 0, 0, 1024, 73152].

It independently formed Delta_8 as theta_2^4 theta_4^4/16, using

    theta_2=2 q^(1/4) sum_(k>=0) q^(k(k+1)),
    theta_4=1+2 sum_(k>=1) (-1)^k q^(k^2).

This checks the peer's product normalization under the convention
q^(squared energy). Solving the five leading triangular equations from the
frozen B=4 coefficients gives [1,-64,576,0,0]. That expression reproduces every
saved coefficient through energy 32 exactly. The coefficients beyond four
are therefore an independent consistency check of the exploratory DP.

All four saved witnesses passed actual numerator-energy and full p^2 ideal
membership checks. The integral witness has energy three; nonzero residues
t=1,2,4 have genuinely fractional witnesses of energies 3,4,3 respectively.
The code's finite coordinate-option bound was also compared to the exact
integer-square-root interval at each coordinate and each relevant cap.

## Work-accounting correction

The original elapsed time, 0.932691 seconds, includes witness-acquisition
reruns. Its stored transition totals count only the main cap-32 DPs. The
additional work is:

| Traceback acquisition | Cap | Scanned transitions | Positive updates |
| --- | ---: | ---: | ---: |
| t=1 fractional fiber | 3 | 6,362 | 1,399 |
| t=2 fractional fiber | 4 | 6,793 | 3,319 |
| t=4 fractional fiber | 3 | 3,374 | 840 |
| Integral fiber | 3 | 61,760 | 21,613 |
| Additional total | | 78,289 | 27,171 |

Including those reruns gives **5,581,052 scanned DP transitions** and
**4,519,812 positive updates**, rather than the main-pass totals 5,502,763
and 4,492,641. These are DP-loop counts, not a count of every arithmetic operation
in preprocessing, traceback and modular-series verification.

Only the four small traceback DPs were replayed to recover the missing positive
update counts. Their scanned counts were independently obtained from exact
loop lengths. The cap-32 performance run was not repeated. The source snapshots,
all comparisons and corrected totals are saved in
`peer_extension_review_results.json`.

No correctness defect was found in the theta computation or witness extraction.
The accounting omission does not change the recorded elapsed time, coefficients
or conclusions. The family and numerical-p limitations remain as stated in the
original audits.

# Exact joint-row certificate attempt

The frozen primitive-row search certifies the identity control, but does not
certify either previously failed dense graph. The degree-eight failure is
decisive for the discovered portfolio: its exact trace-only upper ceiling is
5120/317, below the threshold 26 needed to certify its incumbent 27. No choice
of positive semidefinite weights on these same rows can close that gap.

| Public graph | Rows / projective groups | Incumbent | Exact verified lower bound | Exact portfolio ceiling | Outcome |
| --- | ---: | ---: | ---: | ---: | --- |
| identity, n=4, Q=16 | 7 / 7 | 2 | 99999899000001/50000000000000 | 256/65 | Certified |
| dense, n=8, Q=16 | 92 / 91 | 27 | 277806097221939/20000000000000 | 5120/317 | Insufficient |
| dense, n=16, Q=4 | 263 / 263 | 12 | 266705697332943/100000000000000 | 160/51 | Insufficient |

The degree-sixteen incumbent 12 is merely the LLL witness from this experiment;
an earlier solver already found energy 11. It is not a claimed minimum. Every
incumbent here is computed from the public graph, without a supplied short word.
Whole-process times were about 6.0, 6.8 and 27.6 seconds respectively. Discovery
made 17, 33 and 33 exact LLL calls and checked 136, 528 and 1,056 returned rows.
All generated work, rejected rows, numerical proposals and exact verification
outcomes are retained in `results.json`; its source hashes are in `freeze.json`.

## Certificate and ceiling

For a primitive integral row r=(a,b), its image on the graph is
(a+bH,Qb)=(a+bH,Q)=pi^e R. Its exact nonzero squared minimum is
d=2^ceil(2e/n). Group rows proportional over the cyclotomic field. A nonzero
physical vector can lie in kernels from at most one such group. Thus rational
c_i >= 0 with sum c_i R_i^T R_i <= I prove the lower bound
B=sum c_i d_i - max_g sum_(i in g) c_i d_i.
An integral incumbent is globally optimal when B>incumbent-1.

Write z_i=c_i d_i and beta_g=min_(i in g) ||r_i||^2/d_i. The trace constraint
implies sum beta_g z_g<=2. Its exact best possible objective is
max_k 2(k-1)/(beta_1+...+beta_k), with beta sorted ascending. To see this,
decompose the group charges into nested equal-height layers. A layer using k
groups has objective k-1 and weighted cost at least the sum of the k cheapest
beta values. Equal charges on those k cheapest groups attain the displayed
trace relaxation. This bounds only this finite portfolio; it is not an upper
bound on all possible integral-row certificates.

`independent_trace_check.py` independently reconstructs every row norm, image
valuation, dyadic price, pairwise proportionality group and trace ceiling.
`check_certificate.py` independently checks every primitive ideal, the exact
rational residual using positive principal determinants, all stored lower
bounds, and the attaining graph witnesses. Neither replay imports the discovery
code or numerical optimizer. Numerical SDP output is only a proposal.

## Limits

This experiment does not enumerate the original graph's coefficient ball. Its
restricted basis-row discovery does not guarantee finding a sufficiently strong
portfolio. Exact LLL, primitive checks and a numerical SDP proposal with rational
verification are useful implementation components, but they do not establish an
unconditional quasipolynomial algorithm. All earlier generic-search failures
remain unchanged. Any posthoc extension is recorded under a separate protocol
and output file.

## Posthoc nonprimitive-row assessment

The separately frozen `NONPRIMITIVE_ASSESSMENT_PROTOCOL.md` retained all rows
from exactly the same basis discovery schedule and computed their image ideals
J=(a+bH,Qb), without assuming primitivity. Each image received only a readily
verified upper bound u on its squared minimum: the energy of an exact LLL basis
vector. Replacing d by u makes the trace ceiling optimistic. Exact image-SVP
pricing could only decrease this ceiling.

| Public graph | All rows / groups | Distinct images | Optimistic trace ceiling |
| --- | ---: | ---: | ---: |
| identity, n=4, Q=16 | 29 / 7 | 17 | 256/65 |
| dense, n=8, Q=16 | 185 / 120 | 35 | 5120/301 |

The dense-case ceiling is about 17.010, still below 26. Therefore this extension
stopped before any exact image-SVP calls or additional SDP proposals. The
assessment charged 29 and 185 image HNF computations and 17 and 35 image LLL
calls. `nonprimitive_assessment_results.json` retains all rows and image bases;
`check_nonprimitive.py` independently reconstructs every image, checks an
attaining nonzero image vector for every upper bound, compares all projective
groups, and recomputes the optimistic ceiling. This excludes reweighting only
these discovered rows, including previously rejected nonprimitive rows. It
does not exclude a stronger row discovery method or a different certificate.

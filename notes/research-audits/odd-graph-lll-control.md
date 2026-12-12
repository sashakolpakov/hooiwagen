# Testing LLL columns as supplied words

One of three marked graphs yielded its native binary lattice from a column of a single metric-LLL basis. The two earlier degree-16 fixtures yielded no matches. The test used PARI's default `qflllgram(G)` on the scrambled Gram, took every column in its returned order, and tried both primes on every column. No native data entered candidate generation. [Replay](../../code/experiments/one_word_lll_selector.gp) · [One-word theorem](../ODD_GRAPH_WEAK_WORD.md)

| Ring degree | Native prime | Prime–column probes | Native preimages found | Cheapest LLL energy | Parent minimum |
|---:|---:|---:|---:|---:|---:|
| 16 | 3 | 64 | 0 | 2 | 2 |
| 16 | 11 | 64 | 0 | 2 | 2 |
| 32 | 3 | 128 | 3, all the same preimage | 6 | 6 (subsequent parity check) |

Each trial normalized the column at its trial prime, took the first nonzero CRT component in factor order, and adjoined its opposite annihilator. All columns were primitive, as expected for a basis. After acquiring all 256 preimages, the check compared each one with the native lattice. Exactly three contained the tested column. They were columns 1, 2 and 3 of the degree-32 basis at the correct prime, each with squared energy 6. One norm-two query produced all 128 signed roots spanning 64 dimensions. The other two hits reused that answer. Membership rejected all 253 remaining trials. Even if membership had been ignored, none of those 253 preimages equaled the native one.

On the fresh fixture, taking any cheapest LLL column sufficed. The frozen full-Gram search hit its three-second limit. A separate parity-block calculation subsequently proved that those columns are genuine shortest vectors. For the degree-16 cases, the six and seven shortest LLL columns respectively had energy two, and none yielded the native preimage. Independent earlier enumeration also shows that every degree-16 parent minimizer lies outside the target binary sublattice. [Degree-32 parity certificate](fresh-odd-graph-parity.md) · [Degree-16 full-shell checks](../../code/experiments/one_word_binary_frame.gp)

The degree-16 slopes were previously selected to make their parent shells inexpensive to enumerate. The single fresh degree-32 slope, fixed before seeing the LLL basis, was

\[
 X^5(1+X^{16})(1+X+X^3)/(1+X^{-1}+X^{-3})\pmod 3 .
\]

It used the previous scramble rule and the degree-16 binary seed evaluated at \(X^2\). The observed positive result uses the membership alternative of the one-word theorem. It does not test the high-distance family: the displayed denominator and numerator themselves give an odd-code word of Hamming weight nine, below the required distance greater than 36. The earlier fixtures have exact odd distances nine and six.

The frozen protocol allowed at most sixteen distinct root queries per fixture and two seconds per query. It was saved before selection on 6 December 2026. Its archived copy has SHA-256 `b4a2d25388b34c3f1fdbce92f89562d9333bbbed457aef7c86e6811e987628ef`. One root query ran, with no root timeout or skipped eligible preimage. The original run took 5.96 seconds including the parent-minimum timeout. [Archived protocol](../../code/research-audits/odd-graph-lll-protocol.txt)

The minimum certificate also gives an exact count of how often uniform sampling from the shortest shell would satisfy the membership test on the degree-32 fixture. Its ordinary lattice is even unimodular of dimension 64. With minimum six, its theta series is the unique weight-32 modular form with constant coefficient one and vanishing first two positive coefficients. In the convention where squared energy six contributes to \(q^3\), this form is
\[
E_4^8-1920E_4^5\Delta+627840E_4^2\Delta^2.
\]
Its \(q^3\) coefficient is 2,611,200. Exactly 128 of those shortest vectors belong to \(3A\), since after dividing the metric there by three its norm-two vectors are precisely the signed double axes of the binary lattice. A shortest vector is primitive at three. Thus exactly one shortest vector in 20,400 passes the true-prime membership test under uniform sampling. This fraction concerns that sampling rule on this particular fixture. The LLL trial used a different distribution. [Extremal theta series](https://www.ams.org/mcom/2014-83-287/S0025-5718-2013-02750-0/S0025-5718-2013-02750-0.pdf#page=6) · [Tabulated coefficient](https://oeis.org/A004674)

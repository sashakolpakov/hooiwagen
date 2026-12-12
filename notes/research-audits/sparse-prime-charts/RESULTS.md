# Recovering a one-prime coefficient chart from a scrambled marking

The replay constructs a scrambled degree-32 input from the canonical ideal $P/\bar P$, with $P=(193,\zeta_{64}-94)$. The chart search receives just its Gram matrix $G$ and marked action $J$. The fixture's generating prime, evaluation root, native basis and shortest vectors are local to fixture construction or independently computed after chart selection. [PARI/GP replay](../../../code/research-audits/sparse-prime-charts/check.gp)

The selector uses the scalar orbit of the first written basis vector as a rational power basis. Its columns form $C$, and $I=C^{-1}\mathbb Z^{32}$ is the written ideal in those coordinates. The first column of $C^tGC$ gives the coefficients of $\alpha$ for the metric $q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/32$. The full Gram equality is verified.

The search runs through $1\pm X^a\pm X^b$ with $0<a<b<32$. Every integral word of squared norm three has such a representative after a signed rotation. For each polynomial $f$ it factors its absolute resultant with $X^{32}+1$. For each rational prime $p$ in the factorization it factors $\gcd(f,X^{32}+1)\bmod p$, giving the actual prime ideals above $p$ that divide this particular probe. The 1,860 trials give 90 unit-norm probes, 24 distinct resultant norms, 550 distinct prime ideals and 325 distinct integral Hermitian profiles.

The candidate prime ideals $D$ are sorted by absolute norm, rational prime and coefficient vector of the monic residue polynomial. Put $U=D/\bar D$. The verifier searches the entire $q_\alpha$-ball of radius squared one in $I/U$. A trial generator $w$ must satisfy both $wU=I$ and $\alpha w\bar w=1$. These equations certify the marked isometry and its inverse. The finite ellipsoid search is a substitute for the general Lenstra–Silverberg prescribed-generator algorithm, with dimension-specific cost. [Exact ellipsoid implementation](../../../code/experiments/exact_gram_ball.gp) · [Lenstra–Silverberg](https://arxiv.org/abs/1706.07373)

The seventeenth candidate succeeds after sixteen certified rejections. It has $p=193$ and residue polynomial $X+99$, recovering the planted prime. Its stored anchor is $f=1-X^2+X^8$ with $|Nf|=193^2$. The Hom lattice has 64 norm-one points. The transported anchor is an integral physical vector of squared norm three.

For the final shell, form the integral ideal $Y=\bar fU\subset R$. Its exact ellipsoid of squared radius three for $q(y/\bar f)$ gives the signed words by division and transport. Independent exact enumeration on $G$ agrees on every written vector. This finite enumeration uses the exact product ideal; the proof's complexity via listing an ambient integer coefficient ball is a separate argument.

| Result in the recovered chart | Count |
| --- | ---: |
| Physical vectors of squared norm one or two | 0 |
| Physical vectors of squared norm three | 1,024 |
| Shortest vectors themselves integral in this chart | 192 |
| Shortest vectors whose Hermitian value is represented by some integral word | 448 |
| Shortest vectors whose Hermitian value has no integral representative | 576 |

Run `gp -q -f -s 256000000 research-audits/sparse-prime-charts/check.gp` from the repository root. The counts of integral Hermitian representatives agree with the independent inventory in the earlier trace-three audit. [Prior inventory](../trace-three-classes/RESULTS.md)

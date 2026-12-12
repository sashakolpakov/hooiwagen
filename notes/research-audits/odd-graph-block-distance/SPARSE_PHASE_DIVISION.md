# Recovering a short scalar factor from its negacyclic autocorrelation

Both higher-energy public words in the degree-512 holdout yield an actual squared-norm-six axis in their own written coordinates. The inputs are the integral Gram \(G\), scalar marking \(J\), and one previously selected integer word \(z\). The recovered relation is \(z=f(J)x\). In each case exact division and independent verification of all \(512^2\) entries of the orbit Gram gave \(6I\). [Public phase solver](../../../code/research-audits/odd-graph-block-distance/phase_division.py) · [Held-out word provenance](../cm-packet-audit/rounded-gs-scramble-holdout/orbit-lifts/RESULTS.md)

| Presentation ending | \(q(z)\) | Accepted \(f\) | Divisions tried | Bits in denominator of \(f^{-1}\) | Seconds |
|---|---:|---|---:|---:|---:|
| 402 | 24 | \(1-X^2-X^{91}+X^{286}\) | 1 | 315 | 2.901 |
| 403 | 36 | \(1+X^{30}+X^{105}+X^{270}-X^{309}-X^{452}\) | 2 | 454 | 2.937 |

The returned axes have 71 and 73 nonzero written coordinates. In the second case one factor with the correct autocorrelation produced a nonintegral quotient and was discarded. The two integral markings came from the fixture owner; their mod-three reductions agree with the earlier archive. The solver reads three public arrays per trial. The third holdout's cheapest proposal had energy 512 and missed the earlier target-membership test. The runs here concern the two already selected words. [First public axis and input hashes](../../../code/research-audits/odd-graph-block-distance/fresh-phase-results/20261206512402.axis.json) · [Second public axis and input hashes](../../../code/research-audits/odd-graph-block-distance/fresh-phase-results/20261206512403.axis.json) · [Original three-presentation comparison](../cm-packet-audit/rounded-gs-scramble-holdout/RESULTS.md) · [Independent certification of the actual minimum](small_cap/RESULTS.md)

## The practical test

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\) and \(\zeta=\zeta_{2n}\). Suppose \(x,Jx,\ldots,J^{n-1}x\) are perpendicular and have common squared length \(m>0\). For \(z=f(J)x\), the coefficients of \(h=f\bar f\) are precisely \(h_j=\langle z,J^jz\rangle/m\). In particular the coefficient energy of \(f\) is \(E=h_0=q(z)/m\). For any proposed \(f=\sum_i a_i X^{t_i}\), with distinct sites \(t_i\bmod n\), one has
\[
       \sum_{j=1}^{n-1}|h_j|\le\left(\sum_i|a_i|\right)^2-E .
\]
In case of equality, every pair of distinct occupied sites contributes to a visible lag, with all contributions to each lag having the same sign. Rotate a largest coefficient to site zero and make it positive. The remaining sites then form part of the visible-lag list, all pairwise differences are visible, and the sign at site \(j\) is \(\operatorname{sgn}h_j\). The check enumerates the finite absolute-coefficient patterns of energy \(E\) and compatible supports and verifies \(f\bar f=h\) exactly. The off-diagonal absolute masses were 12 and 30. Each ruled out the other possible magnitude pattern and attained equality for the all-unit pattern of support four or six.

For each surviving \(f\), polynomial extended Euclid in \(\mathbb Q[X]/(X^n+1)\) gives \(f^{-1}=g/c\) with \(c>0\) integral. The stored orbit of \(z\) gives \(g(J)z\) exactly. Retain the quotient only if all its coordinates are divisible by \(c\), then check the equation and the whole physical orbit Gram. Every returned word is certified by these integer calculations, including on inputs that do not obey the proposed factorization. The practical visible-lag path can miss solutions when cancellations erase a necessary lag. [Public full-frame completion on these axes](fresh-frame-results/RESULTS.md)

## A complete support search in the presence of cancellations

**Theorem.** Given \(h\in R\) with positive integer constant coefficient \(E\), all \(f\in R\) with \(f\bar f=h\) can be listed up to signed scalar rotation in deterministic \(\exp(O(E\log(E+1)))\operatorname{poly}(n,\operatorname{bits}(h))\) time. The proof also bounds the size of the list after taking rotations into account. In particular \(E\log(E+1)=O(\log^2 n)\) gives a quasipolynomial algorithm.

Fix the number \(s\le E\) of nonzero coefficients. After rotation write \(t_1=0\), where \(t_i\) are the distinct sites of the nonzero coefficients. Work modulo \(n\) on the sites; reduction of a power modulo \(X^n+1\) supplies the sign in each coefficient calculation. Let \(V\) be the nonzero lags with \(h_j\ne0\). Reject this support size if \(|V|>s(s-1)\). Form the following collection of linear congruences on \(t_2,\ldots,t_s\):

* \(t_i-t_j=b\pmod n\) for distinct \(i,j\) and \(b\in V\).
* \(t_i-t_j-t_k+t_\ell=0\pmod n\) for two ordered pairs of distinct indices.

For **every actual solution**, the rows of the congruences it satisfies have rational rank \(s-1\). To see this, suppose there were a nonzero rational null direction. Clear its denominators and write it as \(v_1=0,v_2,\ldots,v_s\). In the Laurent polynomial ring \(K[U,U^{-1}]\), \(K=\mathbb Q(\zeta)\), put
\[
              P(U)=\sum_i a_i\zeta^{t_i}U^{v_i},\qquad
              P^*(U)=\sum_i a_i\zeta^{-t_i}U^{-v_i}.
\]
Group the terms of \(PP^*\) by \(t_i-t_j\bmod n\). At a visible lag each \(v_i-v_j\) is zero by the first congruences. Diagonal terms also have exponent zero. At every other lag the second congruences make \(v_i-v_j\) constant throughout the group; the group's coefficient sum is \(h_j\zeta^j=0\), including the negative signs from wraparound. Thus \(PP^*=h(\zeta)\), a nonzero constant. The only units of this Laurent polynomial ring are scalar monomials, so \(P\) is a monomial. For each attained \(v_i\) its coefficient is a nonzero rational linear combination of distinct elements of the power basis \(1,\zeta,\ldots,\zeta^{n-1}\); it cannot vanish. All \(v_i\) must therefore agree, contradicting \(v_1=0\) and the nonzero choice. This proves the rank assertion also for an autocorrelation supported only at zero.

Enumerate \(s-1\) rows from the collection of \(O(s^4+s^2|V|)\) congruences. For a nonsingular square matrix \(T\), Smith reduction modulo \(n\) either rejects its prescribed right-hand side or lists at most \(|\det T|\) solutions: the kernel size is the product of the gcds of the Smith invariants with \(n\). Each row has Euclidean norm at most four, hence \(|\det T|\le4^{s-1}\). Enumerate the candidate sites and signed integer coefficients of squared sum \(E\), check the complete field identity, and remove duplicate rotations. The coefficient choices are at most \((2\lfloor\sqrt E\rfloor+1)^s\). These bounds give the stated running time. For \(s=1\) only a constant times a signed rotation is possible. A division through any listed nonzero \(f\) uses standard exact polynomial and lattice arithmetic with polynomially bounded bit growth.

The executable exposes the complete search as the optional argument `--complete`. Its self-test checks all 38 degree-four words with coefficients in \(\{-1,0,1\}\), nonzero constant coefficient, and energy at most three and a degree-16 example whose only occupied off-zero lag vanishes from the autocorrelation. The latter recovers the factor \(1-X^8\) and certifies a unit axis. The saved holdout timings use the shorter equality-case search above. Acquiring the initial sparse scalar multiple from an arbitrary input Gram remains a separate problem. [Complete collision-row search and self-test](../../../code/research-audits/odd-graph-block-distance/phase_collision_rows.py) · [Axis recovery entry point](../../../code/research-audits/odd-graph-block-distance/phase_division.py)

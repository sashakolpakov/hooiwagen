# A deterministic shortest-shell certificate for all orientations

Let \(n\) be a power of two, \(s<\log_2 n-1\), \(d_l=n/2^l\) and \(K_l=\mathbb Q(\zeta_{2d_l})\) with compatible roots, integer ring \(R_l\) and squared coefficient length \(q_l\). Take disjoint cohorts of completely split odd rational primes at levels \(0\le l<s\). At each prime choose any one prime of \(K_l\) above it, or its complex conjugate, and extend to \(K_0\). Write \(A\) for the product of these extensions. The physical lattice is \(A^{-1}\), in the coefficient metric possibly multiplied by a positive rational. Define the actual loads and their suffix sums by
\[
 h_l=d_l^{-1}\sum_{p\text{ at }l}\ln p,\qquad H_l=\sum_{j=l}^{s-1}h_j.
\]
Only the rational primes enter these numbers. Their locations above each rational prime and the conjugate orientations can be adversarial.

**Certificate.** Fix \(E\ge1\). Suppose that for every nonempty cohort \(l\) at least one of the following tests holds.

* \(H_l<(\ln2)/(4E)\).
* Some \(l<m\le s\), with \(e=2^{m-l}\), satisfies
\[
 \tfrac12\ln(e/E)>
   \sum_{j=l}^{\min(m,s-1)}2^{m-j}h_j+\sum_{j=m+1}^{s-1}h_j.                 \tag{1}
\]

Then every word in \(A^{-1}\) through squared length \(E\) has integral coefficients for every choice of prime locations and orientations. For fixed rational \(E\) the tests can be performed in polynomial bit complexity by clearing exponents and comparing positive integers. At cap one the shell is precisely the \(2n\) signed axes.

**Proof.** For a nonintegral word \(y\) through this cap, let \(l\) be the earliest level at which its denominator uses a prime. All of its allowed denominators thereafter extend from \(K_l\). Choose a coefficient \(z\) in its power expansion over \(K_l\) having a pole at a prime born at \(l\). Such a coefficient exists by localizing the relative integral power basis. Orthogonality gives \(q_l(z)\le E\). Its denominator norm is at most \(\exp(d_l H_l)\), which contradicts the first test by the sharp denominator-energy theorem. [Denominator-energy theorem](SHARP_DENOMINATOR_ENERGY_GAP.md)

For the second test expand \(z\) in the \(e\) power blocks over \(K_m\). Every block has a pole at the contraction of the designated rational prime \(p\). Among the evaluations of \(pz\) at the \(e\) sites over this contraction exactly one is nonzero modulo \(p\). The inverse finite Fourier transform of this singleton has full support, since the relative roots are \(w\xi^j\) with \(\xi\) of order \(e\) and \(w,e\) nonzero modulo \(p\). Thus each coefficient block is nonzero, and some block \(v\) has \(q_m(v)\le E/e\). Writing \(J=\{a\in R_m:av\in R_m\}\), integrality of \((v)J\) and AM–GM give \(NJ\ge |N v|^{-1}\ge(e/E)^{d_m/2}\), also when \(NJ>2^{d_m}\). A prime at level \(j\le m\) contributes at most one site to the denominator in \(K_m\). A prime at \(j>m\) contributes at most \(2^{j-m}\) sites. Their exponents are at most one and every site has norm \(p\). Their combined log norm divided by \(d_m\) is at most the right side of (1), proving the contradiction. [Details of the block projection](HIDDEN_TOWER_ORIENTATION_SVP.md#a-fractional-short-word-needs-many-orientations)

## A growing family with deterministic prime selection

For \(E=1\), take \(s=\lfloor\tfrac12\log_2n\rfloor\) and target loads
\[
 u_l=\tfrac12\ln\frac{128+s-l}{127+s-l},\qquad
 U_l=\sum_{j=l}^{s-1}u_j=\tfrac12\ln(1+(s-l)/128).
\]
At each level use unused primes from the deterministic Linnik progression list until the target is first reached. All primes lie between \(n^4\) and \(n^C\) for a fixed \(C\). Thus \(u_l\le h_l\le u_l+C\log n/d_l\), and the sum of the errors over any suffix is \(O(\log n/d_s)=o(1)\). The stopping rule is an integer comparison using the displayed rational ratio. [Construction and bit cost of the prime list](HIDDEN_TOWER_ORIENTATION_SVP.md#rational-primes-and-independent-orientations)

Write \(k=s-l\). If \(k<8\), then \(H_l\le\tfrac12\ln(1+7/128)+o(1)<(\ln2)/4\). If \(k\ge8\), set \(q=\lceil\log_2(4(1+k/128))\rceil\), \(m=l+q\). We have \(q\le k/2\) since \(4(1+k/128)\le2^{\lfloor k/2\rfloor}\) for every \(k\ge8\). Also \(4(1+k/128)\le e=2^q<8(1+k/128)\). For \(l\le j\le m\),
\[
 u_j\le [2(127+k-q)]^{-1}\le(128+k)^{-1}.
\]
Consequently \(\sum_{j=l}^m 2^{m-j}u_j<2e/(128+k)<1/8\). The remaining sum is bounded by \(U_l\). The total error from the actual prime choices, including the weights in the first sum, is at most \(e\,O(\log n/d_s)=o(1)\) uniformly. The left side of (1) is at least \(\ln2+U_l\). Thus for every sufficiently large dyadic \(n\) the strict tests succeed at all levels. On a finite instance the tests themselves determine whether this certificate applies.

The number \(b_n\) of selected rational primes is \(\Theta(n/\log^2 n)\). In fact \(u_l\asymp1/(128+s-l)\). In summing the cohort sizes \(\Theta(d_lu_l/\log n)\), levels \(l\le s/2\) are bounded by a geometric series with first term of the asserted order; the remaining levels contribute less by a power of \(n\). On all masks,
\[
 \frac{\mu}{(\det G)^{1/n}}=\exp(2H_0)=(1+s/128)(1+o(1))=\Theta(\log n).
\]
The common shell, with precisely \(2n\) vectors, distinguishes \(2^{b_n}\) marked similarity classes. After forgetting the marking there are \(2^{b_n-1}\) ordinary similarity classes, all orthogonally indecomposable. Here one fixes the initial prime locations and counts the independent conjugate orientations. [Signed-permutation and indecomposability argument](HIDDEN_TOWER_ORIENTATION_SVP.md#ordinary-similarity-and-orthogonal-indecomposability)

On a hidden marked Gram with arbitrary rational scale \(\lambda>0\), the value ideal is \(V=\lambda(A\bar A)^{-1}\). Its rational intersection gives \(\lambda\mathbb Z\), since every rational prime has a site outside \(A\bar A\). On these inputs the fixed rational-prime schedule is computable from \(n\) alone; alternatively \(D=\lambda V^{-1}\) reveals the support and cohort levels. Indeed at a level-\(l\) rational prime the support comprises precisely two complete fibers of size \(2^l\), hence their count recovers \(l\). Every axis has per-edge phase charges \(\exp(h_l)\), uniformly below \(\sqrt2\). Prescribe its recovered Hermitian value and run the existing asymmetric norm-completion solver. Any verified solution is shortest; its rotations give the whole shell. Repetition gives zero-error expected quantum quasipolynomial time on the described family, and a fixed time budget gives the bounded-error version. The certificate needs neither a lattice-point listing nor a good random orientation. [Marked acquisition](HIDDEN_TOWER_ORIENTATION_SVP.md#recovering-the-axis-orbit-from-the-marked-input) · [Asymmetric norm completion](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md)

A recovered witness also makes shortestness independently checkable without a model promise. For a field chart \(I,\alpha\), verify \(\alpha x\bar x=\lambda\), compute \(B=(x)I^{-1}\), and verify that \(B\) has exactly one complete fiber over a single prime of its assigned \(K_l\) at every occupied rational prime, with all exponents one. This tests the actual orientation pattern, including constancy across the fiber. The change of coordinates \(y\mapsto y/x\) now identifies the given lattice exactly with \(B^{-1}\) in metric \(\lambda q_0\). Checking the inequalities above on the actual loads certifies the reported shell. On the polynomial-size prime schedule all rational primes, split sites, ideal products and comparisons can be verified deterministically in polynomial bit complexity.

## How far the certificate reaches

Its order of growth is optimal for the two tests above. For a fixed nonempty level put \(h=h_l\), \(H=H_l\). The right side of (1) is at least \(H+(e-1)h\). At cap one a passing instance of (1) therefore has \(H<\max_{e\ge1}\{\tfrac12\ln e-(e-1)h\}\). If \(h\ge1/2\), the maximum is zero; otherwise it is \(\tfrac12\ln(1/(2h))-\tfrac12+h\). Hence \(h e^{2H}=O(1)\). The first test instead bounds both \(h\) and \(H\) absolutely. In either case
\[
 e^{2H_l}-e^{2H_{l+1}}\le 2h_l e^{2H_l}=O(1),
\]
also trivially at empty levels. Telescoping gives \(e^{2H_0}=O(s+1)=O(\log n)\). This is a bound on these full-budget AM–GM and denominator tests. The probabilistic tower theorem reaches polynomial normalized minimum for most masks by retaining their actual orientation constraints. [Growing-minimum ensemble](HIDDEN_TOWER_ORIENTATION_SVP.md)

## Exact degree-1024 control

Take \(n=1024\), \(s=4\), and the following four cohorts (a smaller numerical prime range than the asymptotic construction).

| Level | Rational primes | Test |
|---:|---|---|
| 0 | 1004535809, 754974721, 1224736769 | \(m=2\) |
| 1 | 469762049, 167772161 | \(m=3\) |
| 2 | 998244353 | \(m=3\) |
| 3 | 2013265921 | Denominator-energy test |

All seven integers are prime by trial division and equal one modulo 2048. With \(P_j\) the product in row \(j\), form \(X_{lm}=\prod_{j=l}^3P_j^{2^{\max(j-m,0)}}\). The squared integers \(X_{lm}^2\) in the first three tests have bit lengths \(475,234,122\), below the respective bounds \(2^{512},2^{256},2^{128}\). The last test is \(P_3^4<2^{128}\). These exact integer checks prove that all \(2^7=128\) masks have exactly 2048 signed shortest vectors for any fixed starting sites. Their normalized squared minimum is \((P_0P_1^2P_2^4P_3^8)^{1/512}=2.15950437\ldots\). The calculation verifies the exclusion inequalities directly; it does not enumerate a 1024-dimensional lattice or run the quantum solver.

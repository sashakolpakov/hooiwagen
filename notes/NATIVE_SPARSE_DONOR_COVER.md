# Sparse quotients from one native donor

Let \(K=\mathbb Q(X)\), \(X^n=-1\) with \(n\) dyadic. Write \(F=\mathbb Q(X^k)\), \(m=n/k\) and \(S=\mathbb Z[X^k]\). Let \(q\) denote squared coefficient length in the respective power bases. Suppose one written donor \(g\ne0\) satisfies \(q(g)\le A\), and an unknown word \(f\ne0\), \(q(f)\le B\), satisfies
\[
                     g=f\sum_{j\in J} a_j X^j,\qquad
                     a_j\in F,\quad 0<|J|\le s .
\]
The coefficients and support are unknown. The following search covers this promise without a second donor or a modular root of the quotient. It tests each candidate in the original lattice and objective. For an arbitrary metric it needs a valid upper bound on the physical coefficient norms.

## A bounded simultaneous quotient representation

For a support \(J\) of size \(t\), the columns \(X^j f\), \(j\in J\), are \(F\)-independent, because multiplication by \(f\) is invertible and the \(X^j\) are independent for \(0\le j<k\). In the physical slot coordinates there exists a \(t\)-row square minor having nonzero determinant \(\Delta\). Cramer's rule expresses the coefficients as \(a_j=b_j/\Delta\), with \(b_j\in S\) the determinant obtained by putting the indicated donor rows in column \(j\). The support, pivot rows and minors are used only in this proof.

Every slot in a shifted physical word has coefficient energy at most \(B\), since monomial shifts act by signed permutation. Negacyclic convolution in \(S\) has \(\|uv\|_2\le \sqrt m\,\|u\|_2\|v\|_2\). A determinant expansion then gives the common cap
\[
 q(\Delta),q(b_j)\ \le\ C_t=(t!)^2m^{t-1}B^{t-1}\max(A,B).
\]
For each of the \(\binom kt\) supports enumerate \(t+1\) elements of \(S\) through that cap. Test the nonzero exact quotient \(f=g\Delta/\sum_j b_jX^j\), including integrality and native membership. There are at most
\[
                 \sum_{1\le t\le s}\binom kt
                 (1+2\lfloor\sqrt{C_t}\rfloor)^{m(t+1)}
\]
trials per donor, with polynomial arithmetic overhead in the written input. When \(m,s,\log A,\log B\) are polylogarithmic, the cost is quasipolynomial. The degree-two resolvent family is the case of two fixed support sites, including arbitrary scaling in \(F\). [Two-donor line intersection](NATIVE_RESOLVENT_PAIR_INTERSECTION.md)

## A restriction on cross-prime donor diversity

Fix the degree and field split, the caps and the support limit. Suppose, across a family of native primes, the bounded donors occupy only \(M\) distinct \(F\)-projective directions. Select one bounded integral representative per direction from the entire family, for this counting argument only. Since multiplying a donor by an \(F\)-scalar preserves the support in the displayed expression, these representatives give all targets that any original donor could cover. In particular the total number of candidate physical words is at most \(M\) times the trial bound, even if each prime can choose arbitrarily many different \(F\)-multipliers. The representative argument requires no uniform procedure to find that cross-prime collection.

For the native interval \(2^{n/4}\le p<2^{1+n/4}\), each nonzero candidate \(f\) accounts for at most \(2\log_2 B\) distinct primes. The congruence \(f(\omega)=0\bmod p\) implies \(p\mid N_{K/\mathbb Q}f\), and \(|Nf|\le B^{n/2}\) by Parseval and AM–GM. This bound holds simultaneously for every choice of the distinguished root. Hence a quasipolynomial library of projective directions covers at most quasipolynomially many hard native primes at bounded small-field support. A supplier using only \(b\) bits of a prime-dependent descriptor and generating at most \(T\) projective templates per descriptor has \(M\le2^bT\). In a prime family of size \(2^{n/4-o(n)}\), constant-fraction coverage with quasipolynomial \(T\) needs \(b\ge n/4-o(n)\). The restriction concerns the actual dependence of the *directions* on the prime. The input-derived LLL banks can have larger diversity. [Size of the split native interval](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Native signed-trinomial control

On the published degree-32 fixture, native LLL computes cap 199. Enumerate all original basis rows and two signed-rotation sums through \(\lfloor3\cdot199/2\rfloor=298\). The cap was selected while studying this fixture. Among 33,824 candidate constructions, the retained donor bank has 386 signed rotation orbits. Search all divisors of support at most three with coefficients \(\pm1\), normalized to have constant coefficient \(+1\) by simultaneous signed rotation of the quotient. This is 1,923 divisors and 742,278 donor-divisor pairs. The search neither takes a shortest vector nor guesses a successful donor index.

The finite implementation works at a full split auxiliary prime \(43{,}047{,}617>3^{16}\). Every tested divisor is invertible at all 32 sites by its absolute norm bound. Negacyclic Fourier inversion yields the quotient's coefficient residues and bounded-energy candidates are uniquely centered at this modulus. There are 43,676 constant-coordinate survivors and nine complete energy survivors. All nine are checked exactly by integer multiplication and the original native equation.

Monomial and binomial divisors reach only energy 199 in this bank. The trinomial \(1-X^7+X^{22}\) divides the energy-292 donor \(a_{12}+X^{56}a_{19}\), using zero-based row indices, and returns an original word of energy 190. An independent exact enumeration of the original lattice through 189 excludes lower energy. The prior two-donor resolvent replay used the same input and reached 190 with a larger donor cutoff, using its energy-358 and energy-414 pair. These finite searches do not establish universal sparse cover. [Exact replay](../code/experiments/native_sparse_donor_division.py) · [Independent minimum certificate](AFFINE_CHART_RENEWAL.md#a-strict-comparison-at-degree-32)

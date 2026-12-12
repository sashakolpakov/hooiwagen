# Degree-64 coupling between the two CM half-field classes

Two explicit unitary ideals from the distinct CM half-fields of \(\mathbb Q(\zeta_{128})\) give the following **exact canonical squared minima**. Rows choose \(R\) or \(U_F\), columns choose \(R\) or \(U_E\), and each cell uses the product of its row and column ideals.

| | \(R\) | \(U_E\) |
|---|---:|---:|
| \(R\) | 1 | 5 |
| \(U_F\) | 3 | 4 |

Testing \(\mu\le4\) and ordering the rows \(U_F,R\) gives \(\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\), the one-bit disjointness matrix. At the single exact grade 4 the signed coefficient matrix in the displayed table order is \(\left(\begin{smallmatrix}10166144&0\\146304&256\end{smallmatrix}\right)\), of rank two. The example gives a finite test for treating the two class coordinates independently. Its scope is one quartet, one bit and the canonical metric. [Half-field factorization](../DETERMINISTIC_HALF_FIELD_FACTORS.md)

## Ideals and prescribed values

Write \(R=\mathbb Z[X]/(X^{64}+1)\), \(q_0(w)=\sum_{j=0}^{63}w_j^2\) in the power basis, and \(P_s=(257,X-s)\). The four entries of the following vectors refer in order to \(s=9,248,200,57\), namely \(a,-a,a^{-1},-a^{-1}\) modulo 257. The ideals \(U_F,U_E\) have valuation vectors \((1,1,-1,-1)\) and \((1,-1,-1,1)\) there, and valuation zero elsewhere. Both satisfy \(U\bar U=R\). The first extends from \(F=\mathbb Q(X^2)\) since its exponents are constant on the pairs of \(X\mapsto-X\). The second extends from \(E=\mathbb Q(X-X^{-1})\) by the same argument for \(X\mapsto-X^{-1}\). The prime 257 splits completely and is unramified. Their product equals \((P_9/P_{200})^2\). The four minima distinguish even the ordinary isometry classes. For the interpretation as four distinct upstairs ideal classes, a principal unitary ideal in this field has a norm-one generator, so same-class unitary ideals are isometric. [Justification of the unitary class normalization](../DETERMINISTIC_HALF_FIELD_FACTORS_AUDIT.md)

The product has exactly two signed-rotation orbits at its minimum. Representatives are

\[
 f_1=-1+X^6-X^{21}-X^{53},\qquad
 f_2=-1+X^7+X^{30}-X^{40}.
\]

For either fixed \(h_i=f_i\bar f_i\), the matrix of **existence of a word of that precise Hermitian value**, in the original row order, is the identity. Each \(f_i\) belongs to \(R\) and to \(U_FU_E\). The product has 128 words of each value. The \(U_E\) fourth shell is empty. The \(U_F\) fourth shell has 146,304 words, and testing their exact negacyclic autocorrelations gives zero matches for both values. Thus even allowing a different word with the prescribed value does not change the zero entries. [Exact output](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/check.out) · [Independent witness membership tests](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/ideal_control.out)

## Exhaustive fractional enumeration

For each nontrivial corner let \(Q=257\) or \(257^2\). Each of its negative prime sites has allowed pole order \(v_{257}(Q)\), and each positive site has the same required zero order. If \(w\) has no other poles then \(w=y/Q\), \(y\in R\). Reduction of \(y\) modulo \(Q\) is supported on the negative sites in the split evaluation ring. For each such site let \(r\) denote its Hensel lift satisfying \(r^{64}=-1\bmod Q\). The coefficient vectors of all possible envelope residues are exactly

\[
     y_j=\sum_{r}a_r r^{-j}\pmod Q,\qquad a_r\in\mathbb Z/Q\mathbb Z.
\]

Indeed the evaluation of \(\sum_jr^{-j}X^j\) at \(r\) is 64, a unit modulo \(Q\). It vanishes at every other lifted root by the geometric sum, since the roots are distinct already modulo 257. The amplitudes therefore parametrize all envelope residues bijectively. This gives \(257^2\) classes for each nontrivial corner, including the single double pole in the product. Multiplication by \(X\) rotates the amplitudes to \((ra_r)_r\) and preserves cost, ideal membership and \(w\bar w\). The program marks all classes in each orbit, enumerates one representative and applies its exact multiplicity. The zero class has size one and every other orbit has size 128.

Let \(c_j\) be the unique centered representative of \(y_j\bmod Q\). The least squared numerator length over that entire residue class is \(\sum c_j^2\). At cutoff \(B\) the remaining candidates are exactly \(c+Qk\) with squared length at most \(BQ^2\). The search selects the nonzero sites of \(k\) in increasing order. In each sign its marginal cost \(Q^2k_j^2+2Qk_jc_j\) is positive and strictly increases with \(|k_j|\). This justifies both the pruning and the exact signed count. At a positive site \(s\), lift \(s^{64}=-1\bmod Q^2\). The congruence \(y(s)=0\bmod Q^2\) is necessary and sufficient for the additional positive valuation. The envelope already gives \(c(s)=0\bmod Q\), so this final check uses the syndrome \(c(s)/Q+k(s)\bmod Q\). Modular multiplication uses widened integer intermediates. The grading, syndrome tests and profile comparisons use integer arithmetic throughout. [Complete enumerator](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/check.cpp)

| Ideal | Highest grade examined | Fractional envelope classes including zero | Classes passing the centered bound | DFS nodes after rotation | Signed shortest words |
|---|---:|---:|---:|---:|---:|
| \(R\) | 4 | 1 | 1 | 10,507,649 | 128 |
| \(U_F\) | 4 | 66,049 | 513 | 10,616,959 | 2,048 |
| \(U_E\) | 5 | 66,049 | 18,945 | 254,841,936 | 9,344 |
| \(U_F U_E\) | 4 | 66,049 | 1,025 | 10,507,769 | 256 |

Only 256 of the \(U_F\) shortest words and 4,480 of the \(U_E\) shortest words have integral coefficients. All 256 product minima are integral. The full output records counts at every examined grade, including zero. The \(R\)-corner fixed-value test uses the displayed witnesses; it does not count all their representations in \(R\).

## Reproduction and bounded attempts

From this directory run

~~~sh
clang++ -O3 -std=c++17 -Wall -Wextra check.cpp -o /tmp/half-class-coupling-check
/tmp/half-class-coupling-check > /tmp/half-class-coupling.out
diff -u check.out /tmp/half-class-coupling.out
gp -fq -s 600000000 ideal_control.gp > /tmp/half-class-coupling-gp.out
diff -u ideal_control.out /tmp/half-class-coupling-gp.out
shasum -a 256 -c SHA256SUMS
~~~

The initial residue run examined all four corners through 4 in 1.58 seconds, then extended \(U_E\) alone through 5 in 5.78 seconds. The fixed-profile pass found zero matches in \(U_F\) for both product profiles. An attempted general PARI enumeration of all three nontrivial corners reached its 45-second limit on \(U_E\), after confirming the \(U_F\) minimum 3 with 2,048 signed words and emptiness of the \(U_E\) nonzero ball through 2. The fractional enumeration supplied the completed \(U_E\) and product results.

The consolidated C++ run above took 11.94 seconds wall time on arm64 with Apple clang 21.0.0. The bounded PARI 2.17.4 control took 1.31 seconds. It constructs all ideals by ideal arithmetic, checks the product and all four integral determinant-one Grams, verifies literal membership for both displayed words, and checks the ordinary \(U_F\) nonzero counts through grades 2 and 3. Timings exclude compilation and depend on the machine. The checks establish a concrete interaction of the half-field classes at the true minimum and at fixed Hermitian values. They do not measure asymptotic disjointness rank or bound the complexity of a joint class algorithm. [PARI control](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/ideal_control.gp) · [File hashes](../../../../code/research-audits/dyadic-single-row/half-class-coupling-replay/SHA256SUMS)

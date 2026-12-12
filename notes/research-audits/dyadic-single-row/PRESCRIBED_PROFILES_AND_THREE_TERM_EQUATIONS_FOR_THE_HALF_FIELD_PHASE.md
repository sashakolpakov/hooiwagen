# Prescribed profiles and three-term equations for the half-field phase

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), let \(I\) be a nonzero fractional ideal, and supply a totally positive \(h\in K^+\). Write \(\sigma(\zeta)=\zeta^5\), \(m=n/2\), and \(\tau=\sigma^{m/2}\), so \(\tau(\zeta)=-\zeta\). A protected word \(x\in I\) of profile \(x\bar x=h\) has phase \(a=x/\tau x\), with
\[
                   a\,\tau a=1,\qquad a\bar a=h_a=h/\tau h .
\]
A field equation with at most three conjugate monomials of \(a\), involving two distinct exponents after the reductions below, suffices to list at most \(4n\) candidate phases. The algorithm is deterministic classical. It gives half-field lines in the original coordinates at any profile size. Its input includes the equation or a written span from which the stated support can be extracted. [Prescribed-profile half-field descent](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md)

## Reducing the exponents

Every Galois automorphism is \(\sigma^j\) or the composite of \(\sigma^j\) with complex conjugation. In a Laurent monomial replace \(\overline{\sigma^j a}\) by \((\sigma^j h_a)/(\sigma^j a)\). Absorb the known factors into the coefficient. Write the remaining monomial as \(\chi_D(a)=\prod_j(\sigma^j a)^{D_j}\) for \(D(T)=\sum_jD_jT^j\). The identity \(a\,\tau a=1\) allows reduction of \(D\) modulo \(T^{m/2}+1\) to a signed integral polynomial of degree below \(m/2\). Merge equal reduced exponents and discard zero coefficients. These operations preserve the exact evaluations on every protected phase.

For any nonzero difference \(D\) between reduced exponents, one exact value of \(\chi_D(a)\) gives at most \(2n\) candidate phases. To see this, put \(C=1+\sum_j|D_j|\) and \(A=D(\sigma)+C(1+\tau)\). The operators \(A\) and \(D(\sigma)\) have the same multiplicative value on \(a\). At every character of \(\langle\sigma\rangle\) of exact order \(m\), the added term vanishes and \(D\) is nonzero, since \(T^{m/2}+1=\Phi_m(T)\) is irreducible. At every lower-order character, \(2C\) strictly exceeds the modulus of \(D\). Thus \(A\) acts invertibly on \(\mathbb Q[\langle\sigma\rangle]\) and on its two copies in the full regular representation.

The capped regular-character reader can use the following explicit source without knowing \(x\). Compute \(\mathfrak D=(h)/(I\bar I)\) and reject a nonintegral ideal. For \(T_x=(x)/I\) one has \(T_x\bar T_x=\mathfrak D\), so \(T_x\) is integral and \(\tau T_x\) divides \(\tau\mathfrak D\). In particular
\[
             a\in J=(I/\tau I)(\tau\mathfrak D)^{-1},
             \qquad q_0(a)=n^{-1}\operatorname{Tr}(h_a).
\]
Run the regular-character reader on this ideal with that squared cap. Check both displayed phase identities on every output. All false right-hand sides are covered by the same cost. [Classical capped regular-character inversion](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md) and [binary power-product verification](../global-unconditional-audit-2026-12-06/CLASSICAL_BINARY_POWER_PRODUCT_VERIFICATION.md)

## Extracting a sparse equation and reading it

Reduce every row of the supplied vanishing span as above and take the \(K\)-linear span \(V\) of the resulting rows on the merged dictionary \(\mathcal M\). For each subset \(S\subset\mathcal M\) of size at most three, solve for a row combination zero at **every coordinate outside \(S\)**. Take a nonzero resulting coefficient vector when one exists. This costs \(O(|\mathcal M|^3)\) field linear systems. Written monomial multiples and Galois translates valid on the protected phases can enter the span before the reduction. Charge their actual expanded size.

A one-term row excludes every protected word, since all phase monomials are nonzero. A binomial gives a monomial ratio immediately. For a three-term row put \(U_j=c_j\chi_{D_j}(a)\), with nonzero \(c_j\) and \(U_1+U_2+U_3=0\). Compute the known positive elements \(A_j=U_j\bar U_j=c_j\bar c_j\,\chi_{D_j}(h_a)\). For \(z=U_1/U_2\),
\[
       z\bar z=A_1/A_2,\qquad (1+z)(1+\bar z)=A_3/A_2 .
\]
Consequently \(z\) is a field root of
\[
       Z^2-(A_3/A_2-1-A_1/A_2)Z+A_1/A_2 .
\]
Factor over \(K\), including the repeated-root case. Each root supplies the trial value \((c_2/c_1)z\) of \(\chi_{D_1-D_2}(a)\). The reduced exponents are distinct, so regular-character inversion applies to both trials. Check the actual equation and all supplied rows on the candidates. These steps have polynomial bit cost in \(n\), the sizes of the written matrices, the numerical Laurent degrees, and the coefficient bit length. The numerical degrees charge the construction of the explicit known profile products. [Number-field polynomial factorization](https://ir.cwi.nl/pub/2541/2541D.pdf)

This test includes arbitrary rank-two spans of reduced monomials. More precisely, take any set of at least three distinct dictionary coordinates whose images in \(K^{\mathcal M}/V\) have dimension at most two. Any three in the set are dependent in that quotient, giving exactly a supported row through the preceding linear systems. The set and its basis need not be supplied. This quotient test keeps the off-support constraints from the original equations. Two distinct coordinates of rank two alone supply no dependence.

## Returning to original words

At an admitted phase solve \(x=a\,\tau x\). If \(a\ne-1\), the nonzero \(z_0=1+a\) solves this equation. For \(a=-1\) take \(z_0=\zeta\). Dividing any two nonzero solutions gives an element of \(E=K^\tau\), so the field solution space is exactly \(z_0E\). Compute \(I\cap z_0E\) by rational linear algebra and integer saturation. The union of the returned lines contains every protected original word.

For prescribed-profile listing, the remaining problem on each line is the unary ideal \(\{y\in E:z_0y\in I\}\) with profile \(h/(z_0\bar z_0)\), rejecting values outside \(E\). For shortest-word search when at least one protected word is a global minimum, exact SVP in the inherited original metric on each section and comparison of the outputs suffices. Each section has ordinary dimension \(n/2\). A quasipolynomial full search requires a priced child solver or repeated successful reductions with controlled sizes and original-coordinate height resets. A single supplied sparse equation guarantees the phase list and one dimension-halving step. [Recursive original-coordinate reset and terminal completion](PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md)

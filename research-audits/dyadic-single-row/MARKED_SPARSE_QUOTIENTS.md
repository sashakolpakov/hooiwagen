# Sparse quotients in the physical metric of a marked lattice

Alexander Kolpakov

Let \(n\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta_{2n}]\). The input consists of a positive rational Gram \(G\) on the written integral lattice \(L\), an integral isometry \(J\) satisfying \(J^n=-I\), and a nonzero reference word \(v\in L\). Coefficients of a proposed numerator or denominator can have arbitrary rational height. We seek words \(x\) through a squared physical energy cap \(B\) satisfying
\[
                          x=f(J)g(J)^{-1}v, \qquad g(\zeta_{2n})\ne0.
                          \tag{1}
\]
Throughout, the cost of a menu of references includes the cost of finding them. The procedure below handles a specified reference and includes all support choices.

## Integral readings of bounded size

Set \(C=L\cap K v\). The columns \(v,Jv,\ldots,J^{n-1}v\) have rational rank \(n\), since \(X^n+1\) is irreducible and \(v\ne0\). Saturate their span in the written lattice by integer normal form. Restrict the original metric and scalar action to \(C\). This computes a marked unary lattice even if the original module has higher rank. All three operations have polynomial bit cost by the determinant bounds for the powers of \(J\) and integer normal form. Put \(g_C=(\det G_C)^{1/n}\), the squared normalized determinant of \(C\).

In the integral-coordinate dual \(C^\#\) use the Gram \(G_C^{-1}\) and marking \(J_C^{-t}\). A unary lattice and its dual are semistable. The first term of the canonical filtration is invariant under the scalar isometry, so its rational span is the entire space by irreducibility. Apply Theorem B(b) of *Galactic quasi-polynomial quantum algorithms for integral and module lattices* to the dual. Any first returned word \(y\ne0\) satisfies
\[
              q^\#(y)\le\Phi_n^2/g_C,\qquad
              \Phi_n=(\sqrt n+7)^2/(2\pi).
\]
The output is correct or reports failure, with success probability at least \(1/2\). Upon a reported failure repeat. The published time bound for rank one uses the parameter \(k+1=2\) in \(\mathrm{steps}(n,k+1,\kappa)\), with sampling rank \((2n)^{O(1)}2^{O(1)}\). It gives expected \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) time, where \(\beta\) is written input bit length. [Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423) · [Time parameters](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L50) · [Failure guarantee](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L136)

The readings \(d_j(x)=y(J_C^jx)\), \(0\le j<n\), are integers. The reading map is injective by irreducibility, its matrix is computable, and
\[
 |d_j(x)|\le U:=\lfloor\sqrt{B q^\#(y)}\rfloor
                  \le\Phi_n\sqrt{B/g_C}.
 \tag{2}
\]
Use the rational quantities \(B,q^\#(y)\) for the integer square root. No native coefficient-size assumption enters. At line rank one \(\mu(C)\le ng_C\) by Minkowski. Thus a cap of at most \(2ng_C\) suffices when looking for a parent minimum on this line, since such a word also minimizes \(C\). One may choose a dyadic rational between \(ng_C\) and \(2ng_C\) by integer comparisons. For listing *all* words through a larger supplied cap, retain the actual \(B\) in (2).

## Two supports and exact quotient testing

Let \(S,T\subset\{0,\ldots,n-1\}\) be allowable numerator and denominator supports, of sizes \(s,t\ge1\), and write \(k=s+t\). For a nonzero candidate \(x\in C\), form the rational matrix
\[
 M(x)=\left[(J^i v)_{i\in S}\ \big|\ -(J^j x)_{j\in T}\right].
\]
Each block is independently of full column rank. Thus (1) on these supports is equivalent to \(\operatorname{rank}M(x)<k\). Any nonzero kernel vector supplies rational coefficients on both sides, and its denominator acts invertibly on \(K v\). This tests exact membership over \(\mathbb Q\).

A direct algorithm writes \(M(x)\) in the \(n\) integral dual readings. Guess a maximal independent set of rows, of size at most \(\min(n,k-1)\), and the at most \(t\) unknown readings on each such row. The unknown entries are signed readings of \(x\), since multiplying by \(J\) rotates their list negacyclically. Guess each in \([-U,U]\). Compute a kernel vector of the resulting rows whenever there is one with nonzero numerator and denominator. For the correct maximal row set its kernel is the full kernel of \(M(x)\), so any nonzero vector gives exactly \(x\). Form the quotient from \(v\), then check nonzeroness, lattice membership, energy and the rank criterion. Even incorrect guesses cannot add an unrepresented word after these tests. For all supports of total size at most \(k\) the deterministic work after preparation is bounded by \([2n(2U+1)]^{O(k(1+t))}\operatorname{poly}(\beta)\). No loop ranges over coefficient heights.

## A smaller search and products of quotients

The prefix-indicator construction improves the exponent to \(O(k)\) for rational amplitudes. Its original sparse-quotient application used the bounded power-basis digits of a native coefficient lattice. The additional step here is the acquisition of the integral measurement alphabet (2) for every original metric and fractional ideal. [Native construction](../../SCATTERED_RESIDUE_RELATIONS.md#composing-hidden-multipliers) · [Polynomial prefix lemma](../../ALGEBRAIC_CHART_SEARCH.md#keeping-all-represented-words-in-a-polynomial-basis)

Allow any product of numerator factors divided by any product of denominator factors, using at most \(k\) monomial occurrences altogether. Optionally let amplitudes lie in a supplied subfield of rational degree \(d\), with a supplied rational field basis of charged bit length. Enumerate factors, sites and sides in \((4n)^{O(k)}\) ways. There are at most \(dk\) rational scalar parameters. Let \(N,D\) be the two resulting field expressions. In written coordinates the entries of the scalar operators \(N(J),D(J)\) are polynomials of degree at most \(k\). Cramer's rule expresses each \(d_j(D(J)^{-1}N(J)v)\) as \(P_j/Q\) of degree at most \(nk\), where \(Q=\det D(J)\). A denominator polynomial identically zero gives no admissible point. Construct expanded polynomials by interpolation on a rational integer grid of side \(nk+1\); determinants, interpolation and basis arithmetic have polynomial bit cost in the expansion size and input bit length. Field multiplication here is on \(C_\mathbb Q\), of ordinary dimension \(n\).

For each reading label \(a\in[-U,U]\cap\mathbb Z\) multiply the prefix polynomial by \(\prod_{b\ne a}(P_j-bQ)\), with \(b\) ranging over the same alphabet. Following each reading, keep an independent subset of the resulting polynomials, together with its corresponding original prefixes. At parameters producing an integral affordable word, only its true prefix is nonzero, and that prefix therefore survives. The degree never exceeds \(2Un^2 k\), so each retained basis has size at most \(\binom{dk+2Un^2k}{dk}\). At the end invert the dual reading matrix and test the original lattice and metric. This returns a physically verified superset of all represented words through \(B\). For one quotient the exact rank test removes all spurious entries. For factored products the physical verification alone may include an unrepresented word. Such a word still gives a valid upper bound.

Including all support choices, the deterministic bit cost after preparation is
\[
          [\,2n(1+U)(1+k)(1+d)\,]^{O(k+dk)}\operatorname{poly}(\beta).
 \tag{3}
\]
Coefficient sizes remain polynomial in the expansion and input sizes. Prefix indicators involve only \(O(nU)\) factors, and rational elimination operates on the charged polynomial-size matrices relative to the monomial count. At \(B/g_C\le n^{O(1)}\), rational amplitudes and \(k=O(\log n)\) give the literal \(n^{O(\log n)}\operatorname{poly}(\beta)\) total bound. Polylogarithmic \(d,k\) give the broader \(\exp(\operatorname{polylog} n)\operatorname{poly}(\beta)\) bound. With an arbitrary-rank parent these statements concern the saturated line of \(v\). To solve parent SVP by this argument, at least one tried line and one tried quotient chart must contain a parent minimum.

## Testing whether affordable references suffice

There is an input-computable way to test the limitation on *any* unary lattice. Interchanging numerator and denominator in the preceding count shows that, for any fixed nonzero \(w\), at most \(n^{O_A(k)}\) words \(v\) of energy at most \(n^A g_C\) have \(w/v\) represented by rational amplitudes on at most \(k\) sites in total, for \(k=\operatorname{polylog}(n)\). The notation \(w/v\) means the scalar sending \(v\) to \(w\). No bound on the coefficient heights is needed. Counting does not require knowing the winner. To obtain a random cheap reference on this same input, take a short \(u\in L\) by the primal version of Theorem B(b) and add \(u\sum_{j<n}a_j\zeta^j\) to a fixed polynomial-energy input pivot, with \(a_j\) independent uniform in \(\{0,\ldots,n-1\}\). These are \(n^n\) distinct polynomial-energy choices. There are at most \(3^n\) shortest words by ball packing. Consequently the probability of obtaining any winning quotient is at most \(3^n n^{O_A(k)-n}\). A randomly chosen physically affordable pivot alone provides little information about a winning ratio.

One may test a whole *written basis* at once. Use a rational basis of \(K\) identifying \(u\) with 1, so that \(L/u\) contains the standard integer lattice. A triangular rational HNF basis of this superlattice has diagonal entries at most 1: a coordinate axis is available at each elimination step. Reduce its off-diagonal entries by neighboring triangular columns to entries of absolute value at most 1. Returning to \(L\) gives a full integral basis \(B_0\) whose column lengths are at most \(n\sqrt{q(u)}\). This construction only uses rational arithmetic and normal form.

In fact every word through a universal search cap can be separated from a whole menu of pivots by nearly the trivial support threshold \(n+1\). Fix \(0<\delta<1\) and a list of \(M=\exp(\operatorname{polylog}n)\) nonzero written coefficient vectors with \(\|c\|_\infty\le n^D\), where \(D\) is fixed. The list may include the basis columns, all signed pair sums, or every polynomial-height vector of prescribed polylogarithmic support. It must be fixed before the change of basis. Set \(h=\lceil\log_2(2M)\rceil=o(n)\), for all sufficiently large \(n\).

Construct \(S=[I_h\mid A]\) with independent uniform binary entries in \(A\). For testing each \(c\) divide out its common power of two. If the remaining tail is nonzero modulo two, the \(h\) checks are independent uniform bits. If the tail is zero modulo two, the head is nonzero. With probability at least \(1/2\) every tested vector passes \(Sc\ne0\bmod 2\) after normalization. Check this condition and redraw if necessary. Hence \(Sc\ne0\) over the integers for every original \(c\). Put
\[
  E=\binom{-A}{I_{n-h}},\qquad
  T=I+E W S,\qquad B'=B_0T,
\]
where \(W\) has size \((n-h)\times h\) with independent entries uniform in \(\{0,\ldots,n^P-1\}\), for a fixed positive integer \(P\). Since \(SE=0\), the inverse of \(T\) is \(I-EWS\). For each named \(c\), conditioning on all but one entry per row in \(W(Sc)\) gives maximum point mass \(n^{-P(n-h)}\). The map \(B_0E\) is injective. All coordinates of \(S,E\) have magnitude at most one, so by the triangle inequality
\[
           \|B'c\|\le n^{P+D+O(1)}\sqrt{g_C}.
\]
The absolute constant in the exponent is independent of \(P,D,h\).

Let \(B_*\) be a rational cap in \([ng_C,2ng_C]\). Unary semistability gives \(\mu(C)\ge g_C\), so at most \((1+2\sqrt{2n})^n=n^{n/2+o(n)}\) words lie through \(B_*\), by ball packing. For each nonzero such word \(w\), use the reverse single-quotient chart to count polynomial-energy pivots with \(w/v=f/g\) of total support \(k\le(1-\delta)n\). Across all sizes there are at most \(4^n\) support pairs. By (2) the pivot reading bound is \(U\le n^{P+D+O(1)}\). Per pair the prefix-space dimension is at most \([e(1+2Un^2)]^k\), by \(\binom{k+2Un^2 k}{k}\le[e(1+2Un^2)]^k\). All represented pivots therefore occupy at most
\[
                 4^n\,n^{(P+D+C_0)(1-\delta)n}
\]
points per cap word, with an absolute \(C_0\) and sufficiently large \(n\). Multiply by \(M\), the ball count and the preceding maximum point mass. Choose \(P\) so that \(\delta P>1/2+(D+C_0)(1-\delta)\). The probability that any named pivot reaches any nonzero cap word by any such quotient is then \(n^{-\Omega_{\delta,P}(n)}\).

Thus even on an arbitrarily specified physical unary source, affordable written pivots can all require more than \((1-\delta)n\) monomials in numerator and denominator combined to reach *any* word through \(B_*\). A numerator with at most \(n\) sites and denominator \(1\) always suffices. The near-linear separation is a counting theorem. For a polylogarithmic support threshold, the absence can also be certified in expected quasipolynomial time: run the exact single-quotient test on every pivot, retain a verified empty presentation, and redraw if a pivot succeeds. Charge the cost of generating the explicit menu. For this certification, fixed \(P\) sufficiently large and all large \(n\) suffice. An adaptive choice among the listed pivots cannot help on a verified empty presentation. A new pivot fitted to the full Gram outside that menu could succeed; no lower bound for that operation follows.

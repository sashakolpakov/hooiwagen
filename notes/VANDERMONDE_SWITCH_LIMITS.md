# Which switch patterns force the lower-field minimum?

Use the notation of [the common-shell theorem](VANDERMONDE_SWITCH_SHELLS.md). Here \(m>8L\) is fixed, \(n=me\) is dyadic, \(p\equiv1\bmod 2n\), \(p\le n^L\), and \(D\subset R_m\) imposes both reciprocal lower checks. Put \(E=\mu(D)\). After division by the Jacobi generator \(a\), every switched check lattice \(J\) becomes \(U\) containing \(DR_n\). Its integral elements need only vanish at the checks actually added by that mask. The formula \(\mu(J)=pE\) uses two further facts. A protected interval of evaluations forces low-energy words to be integral. Enough added evaluations then force every integral block of such a word into \(D\). Hidden vector recovery additionally restricts unknown switches to a specified or canonically generated pool of \(O(n/\log p)\) pairs.

## Dense switches can give a strictly smaller minimum

Fix a power of two \(d\ge2\). Take \(n\) sufficiently large that \(2d\mid e\), and list the lifts in each lower fibre as \(r_i=r_0\theta^i\), where \(\theta\) has order \(e\). The eligible new checks have \(e/2\le i<e\). On **each** of the two eligible halves, add the checks with \(i\not\equiv0\bmod d\); retain the original checks in every other reciprocal pair. This switches a fraction \(1-1/d\) of each eligible half. The choices on the two halves concern disjoint reciprocal pairs.

In the intermediate degree \(dm\) ring write \(Y=X^{e/d}\). At the root \(r_i\) its value is \(r_0^{e/d}(\theta^{e/d})^i\), depending only on \(i\bmod d\). All the added checks thus contract to at most \(2(d-1)\) primes in \(R_{dm}\). Let \(C\) be their product. Any \(f\in C\) extends to an integral element of \(U\), since its positive checks hold and the removed checks are denominator allowances. We have \(NC\le p^{2(d-1)}\). Among coefficient words of length \(dm\) with digits between zero and \(T=\lceil p^{2(d-1)/(dm)}\rceil\), two distinct ones agree modulo \(C\). Therefore
\[
 \mu(U)\le dm\,T^2=O_{m,d}\!\left(p^{(4/m)(1-1/d)}\right),
 \qquad E\ge p^{4/m}.
\]
For sufficiently large \(p\) the minimum is strictly smaller than \(E\), even when the fixed switch density is chosen arbitrarily close to one. Already \(d=2\) gives a half-density mask with \(\mu(U)=O_m(p^{2/m})\). This rules out replacing the condition on the added evaluation positions by a density condition. It is compatible with the probability theorem for independent fair switches.

## Distinct marked classes can be ordinarily isometric

Let \(\sigma(X)=-X\) and put \(\kappa=\sigma\circ\mathrm{conjugation}\). On roots \(\kappa(r)=-r^{-1}\). On their exponents it sends \(u\) to \(n-u\bmod 2n\). It preserves the designated half-set, interchanges the lower fibres at \(\beta,\beta^{-1}\), and takes each consecutive eligible run to a consecutive run in reversed order. Choose the two prescribed runs to be \(\kappa\)-images of each other. On top reciprocal pairs the permutation is a fixed-point-free involution: \(\{r,r^{-1}\}=\{-r,-r^{-1}\}\) would imply \(r^2=-1\), which is impossible at order \(2n>4\).

Choose an even-size pool of \(s\) remaining pairs, stable under this involution, by taking complete orbits. One can use the hidden theorem's pool size rounded down by one when necessary. A switch mask \(T\) and its image \(\kappa T\) give ordinarily isometric check lattices: \(\kappa\) acts as a signed permutation of the coefficient basis and takes one ideal to the other. Whenever \(T\ne\kappa T\), the two marked ideal classes are distinct by the theorem's denominator estimate, since their unitary quotient is nontrivial with denominator norm at most \(p^s<1.23^n\). Both lattices are ordinarily indecomposable. Of the \(2^s\) masks, \(2^{s/2}\) are fixed by \(\kappa\). Hence there are **at most** \((2^s+2^{s/2})/2\) ordinary isometry classes in this symmetric version. Counting marked classes and establishing ordinary indecomposability therefore leaves open the size of the family up to ordinary isometry. [Class and indecomposability proof](VANDERMONDE_SWITCH_SHELLS.md)

## The large-prime and template obstructions

The finite integrality test in the common-shell theorem requires \(\lfloor Ep^{4/m}\rfloor\le e/2\). Since \(E\ge p^{4/m}\), it requires
\[
  \frac{\log_2 p}{n}<\frac{\log_2(1+e/2)}{8e}.
\]
At the native-prime benchmark \(p\ge2^{n/4}\), the quantity inside the floor is at least \(p^{8/m}\ge 2^{2e}\), so no choice of lower degree meets this test. A single primitive evaluation also lacks the long protected interval used to establish integrality.

Fix \(1<c_*<2\). Suppose one literal reference ideal \(F\) covers a collection of masks by \(F\subseteq J\) and \(N(F/J)^{2/n}\le c_*\). At every reciprocal pair where both orientations occur among those masks, \(F\) must impose both prime checks. Each such pair contributes at least \(p\) to \(N(F/J)\) for every covered mask. Thus a single \(F\) leaves at most \(s=n\log c_*/(2\log p)\) variable positions and covers at most \(2^{\lfloor s\rfloor}\) masks. Among \(t\) independently variable positions the fraction covered by \(Q\) such templates is at most \(Q\,2^{\lfloor s\rfloor-t}\). For the full half-rate ensemble, \(t=n/2\) and \(p\ge2n+1\); even \(Q=\exp((\log n)^{O(1)})\) covers at most \(2^{-n/2+o(n)}\) of the masks. The same argument applies to a full fixed-degree lower fibre with \(t=\Theta(n)\). This is a bound on a menu of mask-independent ideals in fixed coefficient coordinates. Adaptive selection from the input Gram and marked action, and scalar reidentification of a different chart for each mask, lie outside its hypotheses. [Reference-ideal recovery](HIDDEN_SIGNED_IDEAL_SVP.md)

## Questions for a stronger theorem

For coefficient ideals with a logarithmically growing lower degree and a fixed number of independently sampled partial fibers, an [all-draw algorithm](VANDERMONDE_SWITCH_SHELLS.md#complete-affine-lists-on-independent-partial-fibers) now has polynomial mean cost. The questions below concern the fixed lower degree and the paired switches defined above.

1. Can one efficiently certify that neither selected evaluation matrix has a nonzero kernel vector of support at most \(E\) on typical masks? This condition suffices for the second Vandermonde step. For instance, an arithmetic progression of \(E\) selected indices with odd step already suffices: raising \(\theta^j\) to that step preserves distinctness. A sharper test could use only residue coefficients attained by actual low-energy words.
2. Can one recover the common minimum shell from the hidden basis without identifying the full ideal? The shell is the span by rotations of shortest words in a fixed-dimensional lower ideal. The literal-template obstruction quantifies the cost of one route to locating it.
3. How many marked root actions can one ordinary lattice in this family carry up to its full automorphism group? The explicit Galois pairing shows that counting distinct marked classes does not settle this question.

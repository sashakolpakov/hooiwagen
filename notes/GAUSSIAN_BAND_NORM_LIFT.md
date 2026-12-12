# Lifting a selected norm in two opposite coefficient intervals

Let \(n\ge8\) be dyadic, \(R=\mathbb Z[\zeta]\) with \(\zeta^n=-1\), and let \(P\) be the kernel of evaluation at a root \(\omega\) of order \(2n\) modulo a prime \(p\). Put \(m=n/2\), \(i=\zeta^m\). Given an integral real \(h\) with constant coefficient \(B>0\) and \(h(\omega)=0\), assume some integral factor \(x\bar x=h\), after a rotation and an odd Galois substitution, has all occupied sites **modulo \(m\)** in an interval of width \(w\). Width is the difference of the endpoints. In the original array this allows two intervals separated by \(m\), with independent integer digits in both.

A classical algorithm returns a native integral factor under this promise. It tests every odd substitution and needs one Gaussian polynomial factorization per unfolded correlation. If \(w<m/2\) there is at most one correlation per substitution. For \(w=m/2+c<m\) the number tested per substitution is at most \((2B+1)^{2c+1}\). The remaining work is polynomial in \(n,B,\log p\). This is a quasipolynomial total bound for polynomial \(B\) and polylogarithmic \(c\) in the written input size. Failure at a given width excludes that paired interval chart. Global emptiness requires covering every possible factor or a separate certificate.

## Unfolding the norm

Write the rotated word as \(F(\zeta)\) with \(F\in\mathbb Z[i][T]\) of degree at most \(w\). Its coefficient at \(j\) pairs the physical digits at \(j\) and \(m+j\). Its ordinary Laurent norm is
\[
 H(T)=F(T)\overline{F(T^{-1})}=B+\sum_{j=1}^w(a_jT^j+\bar a_jT^{-j}).
\]
Each \(|a_j|\le B\) by Cauchy–Schwarz. In the power basis over \(\mathbb Z[i]\), evaluation at \(T=\zeta\) gives
\[
 h_j=a_j-i\bar a_{m-j},\qquad h_{m-j}=-i\bar h_j
 \quad(1\le j<m/2).
\]
Set \(a_j=0\) beyond the chosen width. The middle coefficient is \((1-i)(\Re a_{m/2}-\Im a_{m/2})\). Each overlapping pair therefore has one free Gaussian integer, and the middle has one free rational integer. The constant is the original energy because the physical coefficient at \(m\) of a real norm is zero. Signed rotation preserves the norm and moves the paired cyclic support into the chosen interval. Apply every Galois substitution on the original integral coefficients, including its action on \(i\).

## Choosing one factor

Let \(D\) be the largest nonzero lag, or zero for a constant. Factor \(T^DH\) over \(\mathbb Q(i)\). For a monic irreducible with nonzero constant coefficient, its mate is the monic associate of its reversed conjugate. A self-mate needs even multiplicity. Distinct mates need equal multiplicities. Choose half for a self-mate and the entire multiplicity of either member for a distinct pair. Clear denominators in the product and divide its Gaussian coefficient content to obtain a primitive \(G\).

Choose primitive integral representatives of all the irreducibles. Gaussian Gauss's lemma makes their products primitive. Replacing any such factor by its reversed conjugate preserves its Laurent norm. Replacing it by an associate multiplies it by a Gaussian unit. Given an integral solution, strip its monomial and separate its Gaussian content. Its endpoint distance is exactly \(D\), since those endpoints give the extreme nonzero Laurent coefficient. Its primitive part must have the allocations just described, possibly with different splits between mates. All splits give the same primitive Laurent norm as \(G\).

Test whether \(B/\sum_j|G_j|^2\) is a positive integer expressible as a sum of two squares. Trial of at most \(1+\sqrt B\) first coordinates gives a scalar with that norm when it exists. Check the full Laurent identity after scaling, evaluate at \(\zeta\), and undo the substitution. Test the word and its conjugate in the original lattice. Their product is \(h\), so evaluation in the residue field makes at least one vanish at the designated prime. Each has energy \(B\). This argument uses one forbidden root. Several simultaneous forbidden roots would require an additional orientation check. Polynomial factorization over the fixed number field has polynomial bit complexity. [Lenstra, factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541)

## End-to-end checks

The replay constructs the candidate norms afresh from physical-shell moments. At degree eight with \((p,\omega)=(337,191)\) the lower positive grades have empty lists. The single grade-six norm unfolds at paired width one and gives \(-1-2X^4+X^5\). At degree sixteen with \((1153,194)\) the lower grades again have empty lists. One of three grade-four norms gives \(X-X^8+X^{11}+X^{12}\) at paired width four, which needs one free integer. These searches recover a minimum using the specified search parameters and no physical path enumeration for the terminal lift. The independent path audit checks every minimum on both fixtures. At degree 64, \(p=65921,\omega=49840\), the prescribed-norm test at energy 21 and paired width ten uses a profile formed from a known native word. [Shell transfer and cost](CAPPED_NATIVE_NORM_LAGS.md) · [Live Gaussian replay](../code/experiments/gaussian_band_norm.py)

## A separation from ordinary interval lifting

An ordinary interval in \(\mathbb Z/n\) of width \(m+t\), \(0\le t<m\), contains at most \(t+1\) complete antipodal pairs, by intersecting it with its translate by \(m\). Rotations and odd substitutions preserve their number. For odd \(L<n/4\), put \(U=1+\zeta+\cdots+\zeta^{L-1}\). It is a unit since \(1-\zeta^L\) and \(1-\zeta\) generate the same ramified prime. Every integral factor of \(h=2U\bar U\), divided by \(U\), has norm profile exactly two. Energy two gives two distinct signed monomials. Their cross term vanishes exactly when their sites differ by \(m\), so the quotient is a rotation of \(1+i\). Every factor consequently has \(L\) complete pairs. Taking \(L\) proportional to \(n\) separates these prescribed norms from ordinary interval widths \(m+o(n)\). This family has dyadic norm support.

A native finite example has \(n=16,p=65537,\omega=2,L=3\) and \(h=2U\bar U(2-\zeta)(2-\zeta^{-1})\). The absolute norm of \(2-\zeta\) is the prime 65537. Every integral factor uses one of that prime ideal and its conjugate. Dividing by \(U\) and the chosen generator thus leaves an integral factor of two. Both \(U(2-\zeta)\) and \(U(2-\zeta^{-1})\) have four consecutive nonzero coefficients. Every factor has four complete antipodal pairs, while Gaussian lifting succeeds at width three. The native minimum need not have a covered paired width. [Ordinary interval method](PROFILE_REALIZABILITY.md)

## More bands and one joint class equation

The calculation extends to each proper dyadic conductor subfield \(F=\mathbb Q(\theta)\) of degree \(d\ge2\), where \(m=n/d\) and \(\theta=\zeta^m\). The power basis of length \(m\) is integral over \(O_F\). Grouping \(d\) physical sites at each index modulo \(m\) gives
\[
 h_0=a_0=\sum_r c_r\bar c_r,\qquad h_j=a_j+\theta^{-1}\bar a_{m-j}\quad(1\le j<m).
\]
Here \(c_r\) is a block coefficient of the rotated word. The full field element \(a_0\) is known and its rational constant coefficient is \(B\). Each physical coefficient of \(a_j=\sum_r c_{r+j}\bar c_r\) is bounded by \(B\), since it pairs signed digits in two subarrays by a partial permutation. For \(w<m/2\) there is at most one unfolded target per substitution, for every \(d\). For \(w=m/2+c\), guess the \(c\) upper lags and solve the middle equation. The map \(v\mapsto\theta^{-1}\bar v\) sends basis element \(\theta^k\) to \(-\theta^{d-1-k}\). There are \(d/2\) disjoint pairs, giving \((2B+1)^{dc+d/2}\) trials. Verify every folded equation.

Factor \(T^D H\) over \(F\). Construct a monic reference product \(A_0\) using half multiplicities for self-mates and one member \(P_j\) in each distinct pair of multiplicity \(e_j\). Reject if the required multiplicities or \(H=c A_0 A_0^\star\) with totally positive \(c\in F^+\) fail, where \(A^\star(T)=\overline{A(T^{-1})}\). Switch \(0\le b_j\le e_j\) copies of \(P_j\) to its **unnormalized** reverse conjugate \(T^{\deg P_j}P_j^\star\). This preserves \(A A^\star\) and the exact scalar \(c\).

Write \(\mathfrak c(W)\) for the ideal generated by the Laurent coefficients. Content is multiplicative, by localizing at each discrete valuation ring and reducing primitive polynomials modulo its maximal ideal. Put \(D_0=\mathfrak c(A_0)\), \(E_j=\mathfrak c(P_j)\). The switched product \(A_b\) has content \(D_b=D_0\prod_j(\bar E_j/E_j)^{b_j}\). Integral realization is equivalent to
\[
 J\subseteq O_F,\qquad J\bar J=\mathfrak c(H),\qquad [J D_b^{-1}]=0
 \quad\text{in the ideal class group of }F .
\]
Indeed an integral factor \(\alpha A_b\) gives \(J=(\alpha)D_b\). Conversely if \(J D_b^{-1}=(v)\), then \(c/(v\bar v)\) is a totally positive real unit, since \(\mathfrak c(H)=(c)D_b\bar D_b\). In the real dyadic cyclotomic subfield every such unit is a square of a real unit. Thus the fractional ideal has a generator \(\alpha\) of exact norm \(c\). Obtain it by prescribed-norm generation, scaling the ideal by a common denominator and the requested norm by its square when necessary. Then \(\alpha A_b\) is integral, has the required Laurent norm, and gives a physical word at the original prime after the orientation test. [Unit signatures and prescribed-norm generation](ALLOCATION_BRANCH_WIDTH.md)

Factor \(\mathfrak c(H)\). Fixed primes require even valuations, and conjugate pairs contribute bounded integer choices to \(J\). These choices and the \(b_j\) enter the same additive class equation. Compute a presentation on the joint support of all fractional contents and their conjugates, including primes canceled from \(\mathfrak c(H)\), by specified-prime quantum \(S\)-units. A subgroup-intersection tree on the combined charges prices all choices in quasipolynomial work when its optimal logarithmic overlap width is polylogarithmic. The field polynomial factors, their coefficient ideals and the monic reference product have polynomial written size. In the alias-free case the bound permits growing coefficient degree when this class test is affordable. It recovers the full norm and total native energy. Extra conditions on individual digits would require additional tests. [Class-tree acquisition and its time bound](ALLOCATION_BRANCH_WIDTH.md)

A prescribed-norm replay in degree 256 uses \(F=\mathbb Q(\zeta_{64})\), \(m=8\), width three, \(p=7681\) and \(\omega=7146\). Recovery receives the field element \(h\) alone from the fixture constructor. Its Laurent polynomial has primitive content and two pairs of non-self-mate irreducibles, of multiplicities two and one. For the first pair both endpoint allocations fail for both choices of the second pair. The inverse coefficient ideal is certified nonprincipal in all four cases. Splitting the first pair one copy each gives two integral orientations, one native. Original multiplication, integrality, membership and squared energy \(490287872137702796618\) are checked. This tests a case where Gaussian one-sided factor selection needs the coefficient-ideal calculation over the larger subfield. [Conductor-field replay in PARI/GP](../code/experiments/conductor_band_content.gp)

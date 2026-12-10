# Sparse quotient congruences from an ordinary primitive normal

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) an even power of two. Let \(L\) be an integral unimodular marked \(R\)-lattice of fixed ring rank, with mark \(J\). Write \(D=\operatorname{rank}_{\mathbb Z}L\). Given an ordinary primitive \(u\in L\), a dyadic integer \(m\), and a squared cap \(B\le m^2\), one can list all original words in that cap satisfying at least one relation
\[
           c(J)x\equiv f(J)u\pmod {4mL} .                        \tag{1}
\]
The two power-basis polynomials have at most \(k\) occupied sites each and at least one of the pair has an odd coefficient. Both supports and all coefficients may be unknown. The bounded-error expected quantum cost is
\[
    (4mn)^{2k+O(1)}\exp(O(\log^2 D))\operatorname{poly}(\beta,\log(1/\epsilon)).
\]
In particular \(k=O(\log D)\) and polynomial numerical \(m\) give strict quasipolynomial time with a fixed original-height exponent. For canonical unary input and first-word search take \(m^2\ge n\). A covering relation for one first suffices for minimum recovery. The written normal matters, even on linear-minimum canonical ideals.

## Two binary digits suffice for division

Enumerate the supports and coefficient residues modulo \(4m\), retaining the stated normalization. With the actual matrices on \(L\), find an integral solution \(x_0\) of (1) by Smith form, or discard the branch. At the unique dyadic place set \(\pi=1-X\) and normalize \(v_\pi(2)=n\). The module is free there. The minimum coordinate valuation of \(u\) in a local module basis is below \(n\) by ordinary primitivity. A power-basis polynomial with an odd coefficient is outside \(2R\) and also has valuation below \(n\).

On a consistent branch one always has \(v_\pi(c)<2n\). If \(c\) has an odd coefficient this is immediate. Otherwise \(f\) has one, so the minimum coordinate valuation of \(fu\) is below \(2n\), and the congruence forces the corresponding valuation of \(cx_0\) to be the same. This also discards \(c=0\) in that case. Consequently \(c(x-x_0)\in4mL\) implies \(x-x_0\in mL\) at the dyadic place. At all other places \(m\) is a unit, giving the global inclusion. For individually primitive \(c\) one may use \(2m\) in the starting congruence. These are implications in the actual module and do not discard a dyadic kernel by assuming \(c\) invertible modulo two.

Now query the ordinary integral unit ball on \(L\) at \(-x_0/m\). Scale back by \(m\), add \(x_0\), and test the original congruence and cap exactly. The list is complete on successful decoding. Use short dual advice once, amplify for the declared number of branches and deduplicate. Polynomial evaluation of the mark may be performed modulo \(4m\). Exact integer normal forms have polynomial bit complexity in the dimensions and lengths of these matrices. [Cyclic residue decoding](FILTERED_CYCLIC_RESIDUES_AT_A_LINEAR_FIRST_MINIMUM.md) · [Earlier search for exact sparse quotients in the physical metric](MARKED_SPARSE_QUOTIENTS.md)

## Binary-large precision in an arbitrary marked metric

For positive rational invariant \(G\) on a fixed-rank marked \(L\), put \(s=\operatorname{nd}_{\min}(L)^2\), the squared first normalized covolume. Use a rational cap \(B\le2Ds\). Such a cap containing a first is available from the canonical filtration and the cube bound on its first term, by rounding outward. Set \(m_0\) to the least power of two at least \(4\sqrt D\). Given **any** larger or equal dyadic \(m\), find all solutions through \(B\) to the original modulus \(4m\) with the same unknown sparse coefficients. Only the bit length of \(m\) enters this price.

First run the support and coefficient trials at \(4m_0\). On a consistent trial, the argument above puts every feasible word in one class \(x_0+m_0 L\). HNF and the dyadic division argument use only the integral module structure. Decode that class in the original metric by the fixed-rank arbitrary-target list on \(m_0 L\), whose squared first normalized covolume is \(m_0^2s\). The cap is at most one eighth of this scale, so a fixed slack, for instance the length factor two, suffices. The inherited bounded-error expected quantum list cost is quasipolynomial for fixed ring rank. [Marked list with a fixed slack](HN_DECODING_INDEX.md#computing-the-submodule-and-its-shifts) · [Small additive residue families](SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md)

For each returned \(x\) and the current supports, enforce the **full** congruence. Take the integer kernel modulo \(4m\) of the matrix with columns \(J^j x\) and \(-J^i u\) at those sites. There is a coefficient tuple with some odd entry exactly when an integral basis of this kernel lattice contains a vector with an odd entry. Smith or Hermite normal form tests this in polynomial bit time. The coefficients need not equal those in the coarse trial. The final check asks for some tuple on the named supports, which suffices for the stated union. Conversely any full witness survives reduction and its word is returned by the coarse trial with its actual reduced coefficients. The total cost, with joint amplification, is
\[
       (4nm_0)^{2k+O(1)}\exp(O_r(\log^2 D))\operatorname{poly}(\beta,\log m,\log(1/\epsilon)).
\]
This also includes nonfree modules and directions outside the rational scalar line of \(u\). The hypotheses on the precision, cap and ordinary primitivity are used in obtaining the unique coarse class. The small-precision counterexample below concerns original minimum coverage.

## A modular success with every exact quotient excluded

Use the four-packet linear-minimum unary ideals in the filtered cyclic residue construction. Set \(m^2\ge D\) and take any \(u\equiv(1-4J^2)z\bmod 4mL\), where \(z\) is any lower first used to construct the instance. The word \(z\) satisfies (1) with two sites in total on its denominator side and one on the other side. The earlier single named residue also recovers \(z\) here.

Fix a sparse support bound \(k\) with \(k^2<D\). There are arbitrarily many lifts \(u\) in this residue class for which **no** first word \(w\) admits an exact field equation \(g(J)w=f(J)u\) with nonzero rational polynomials \(f,g\) of support at most \(k\). Indeed, fix \(w\) and two nonempty supports \(S,T\). The columns \(J^s u,\ s\in S\), and \(J^t w,\ t\in T\), must be dependent for such an equality. At \(u=J^a w\) choose \(a\bmod D\) with \((S+a)\cap T=\varnothing\bmod D\), possible since \(|S||T|<D\). All the columns are then independent by irreducibility of the mark. At least one of their maximal minors is a nonzero polynomial in the coordinates of \(u\), of degree at most \(k\). Multiply one such minor per first and per pair of supports. The product is nonzero, and its pullback under any full-rank affine change is still nonzero. A full lattice coset is Zariski dense by univariate interpolation in each coordinate.

One can also require ordinary primitivity and polynomial written height. The original \(u_0=(1-4J^2)z\) is primitive. Use a unimodular change of coordinates taking \(u_0\) to the first basis vector and restrict further to the hyperplane with first coordinate \(1\). Each chosen minor is homogeneous in \(u\) (degree \(|S|\)), so its restriction to that hyperplane is nonzero. Vary the other coordinates in multiples of \(4m\). A grid \(0,\ldots,H\) with \(H\) the product polynomial's degree contains a point where it is nonzero. There are at most \(3^D\) first words by packing, giving \(\log(2+H)=O(D+k\log(2D))\) for \(k\le\sqrt D\). The unimodular coordinate change can be chosen with polynomial bit height by integer normal form. This establishes existence with bounded bits. It does not charge constructing an avoidance polynomial from an unknown shell to the search algorithm.

## A short primitive normal can miss every sparse congruence

Conversely, consider **any** canonical unary ideal \(I\), with the selfdual coefficient metric and squared minimum \(E\ge a n\) for fixed \(a>0\). Choose \(u\bmod 16I\) uniformly from the generators of \(I/16I\) as an \(R/16R\)-module. There are \(16^n/2\) generators by the single dyadic place and its binary residue field. For each fixed first \(w\), its local coordinate valuation is below \(n\), since \(w\notin2I\).

Fix reduced polynomials \(c,f\bmod16\) subject to the joint odd-coefficient condition. On a hit \(f u=c w\bmod16I\), the valuation \(v_\pi(f)\) is below \(2n\). This is immediate if \(f\) is outside \(2R\). In the other case \(c\) is outside \(2R\) and \(cw\) has valuation below \(2n\), which is visible modulo \(16\). Thus for this triple \(f,c,w\) at most \(2^{v_\pi(f)}\le 4^n\) residue inputs can solve the equation, by counting the multiplication kernel over the truncated discrete valuation ring. Packing gives at most \(3^n\) choices of \(w\). The chance of **any** hit is at most
\[
                 2(3/4)^n(16n)^{2k+O(1)}.                     \tag{2}
\]
This tends to zero exponentially for \(k=O(\log n)\), even after testing all supports on the supplied normal. Failure modulo 16 precludes a hit at every modulus divisible by 16.

Every generator class has a representative of squared norm \(O_a(E)\). In fact transference gives \(\rho(I)\sqrt E\le n/2\) for the selfdual lattice, so a closest representative modulo \(16I\) has length at most \(8n/\sqrt E\). Its ordinary coordinate gcd is odd. Dividing that gcd out retains dyadic generation and the failure property, since multiplying \(f\) by an odd unit modulo 16 preserves its support bound and joint normalization. The resulting normal is primitive and still satisfies the norm bound. Thus shortness within a constant factor, ordinary primitivity, and generation at two leave examples where the complete search in (1) misses every first. This counting argument is an existence statement for supplied normals; selecting a correlated normal from further input data is still open. The two-sided congruence test and the counting argument arose in the density and neighbor discussions. [Linear-minimum canonical classes](../../IDEAL_CLASS_MINIMUM.md) · [Transference for the covering radius and dual first minimum](https://arxiv.org/abs/1907.09020) · [Earlier limits for exact fractions](SPARSE_INCUMBENT_FRACTIONS.md)

## A short generating set with no joint sparse relation

Fix the same constant \(a>0\) and a canonical unary ideal \(I\) of squared minimum \(E\ge an\). For any positive integer \(k=o(n/\log n)\), in sufficiently large dimension there is an additive generating set \(u_1,\ldots,u_M\) for \(I\), of size \(M=O((k+1)n\log(2n))\). Each member is ordinary primitive, generates \(I/16I\) as a local module and has squared norm \(O_a(E)\). Nevertheless, no first \(w\) satisfies
\[
             \sum_{i=1}^M f_i(J)u_i\equiv c(J)w\pmod {16I}
\]
when at least one coefficient among all polynomials is odd and the **total** number of occupied power-basis sites over \(c,f_1,\ldots,f_M\) is at most \(k\). This also applies at any modulus divisible by 16. A generating set may have more than \(n\) members.

Let \(\rho=\rho(I)\le n/(2\sqrt E)\). The vectors between centers of adjacent Voronoi cells generate \(I\) and have length at most \(2\rho\). Indeed a segment between interiors, perturbed to cross one facet at a time, connects any two cells by adjacent cells. A point on a shared facet is within \(\rho\) of either center. Select \(n\) independent such vectors. Their subgroup has index at most \((2\rho)^n\) by Hadamard and unimodularity. While the subgroup is proper, append one of the same short vectors outside it. Its index falls by at least a factor of two each time. This gives generators \(b_j\) of length at most \(2\rho\), numbering \(O(n\log(2n))\). No Voronoi enumeration is charged to a search algorithm: these generators are used to prove existence of the counterexample.

The local generators in \(I/16I\) form the nonzero coset of the additive subgroup \(\pi I/16I\), of index two. For each \(b_j\) take a block of length \(l\in\{k+1,k+2\}\), odd if \(b_j\notin\pi I\) and even otherwise. Choose \(l-1\) independent uniform local generators and take the final residue so the block sum is \(b_j\bmod16I\). It too is a local generator. Any at most \(k\) entries of a block are independent and uniform: one omitted entry is determined by the sum after all others are fixed, and automatically belongs to the required coset. Use independent choices for different blocks.

Lift the partial residue sums within each block to representatives of length at most \(16\rho\) in their cosets modulo \(16I\), except that the endpoints are set to \(0,b_j\). Successive differences give actual normals of length at most \(32\rho\), summing exactly to \(b_j\). Their additive span is all of \(I\). This physical length bound does not increase with the block length.

For fixed reduced polynomials and one first \(w\), discard zero multipliers on the left. If none remain, joint oddness implies \(c\) is odd somewhere, so \(cw\ne0\bmod16I\) by its valuation below \(2n\). Otherwise choose a left multiplier \(f_i\) of least valuation \(v\). If one left multiplier has an odd coefficient then \(v<n\). If none has one, \(c\) does, and \(v_\pi(cw/I)<2n\) by primitivity of \(w\). Hence a hit still requires \(v<2n\), irrespective of cancellations among the other summands. Condition on the other active residues. At most \(k\) normals are active, so the remaining residue is uniform on the \(16^n/2\) local generators. Its linear equation has at most \(2^v\le4^n\) solutions even before restricting to generators. There are at most \(3^n\) first words and at most \((16n(M+1))^{k+O(1)}\) reduced sparse relations. The probability of any hit is thus at most
\[
               2(3/4)^n(16n(M+1))^{k+O(1)}=\exp(-\Omega(n)),
\]
since \(\log(n(M+1))=O(\log n)\). Fix an avoiding outcome. Divide every normal by its ordinary coordinate content, which is odd. This preserves local generation and the length bound and enlarges its additive span within \(I\). A relation after division would give one before division by multiplying each corresponding polynomial by the inverse of its odd content modulo 16, preserving its occupied sites and parity. This proves the claim.

The generating-set argument was developed in the density discussion from the single-normal count. It rules out guaranteed coverage from shortness and generation alone. An algorithm selecting its normals using additional source information is a different question.

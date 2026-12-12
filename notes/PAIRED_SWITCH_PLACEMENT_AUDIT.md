# Same switch counts and tower norms, different shortest lengths

## Verified degree-4096 pair

The two public check ideals \(J\) use \(n=4096\), \(p=114689\), and the same Jacobi generator \(a\), with \(a\bar a=p\). Write \(U=J/(a)\) and measure squared length in the coefficient basis. Both masks switch twelve reciprocal pairs above the same degree-64 pair. Their squared minima differ, although their kissing numbers agree. [Paired replay](../code/experiments/paired_switch_placement.py) · [Common-shell theorem and degree-64 replay](VANDERMONDE_SWITCH_SHELLS.md)

| First six positions, with their translates by 32 also switched | Lower degree | Squared minimum of \(U\) | Squared minimum of \(J\) | Shortest vectors of \(J\) |
|---|---:|---:|---:|---:|
| \(0,1,2,3,4,5\) | 64 | 6 | 688,134 | 24,576 |
| \(0,4,8,12,16,20\) | 256 | 5 | 573,445 | 24,576 |

I ran `python3 -B experiments/paired_switch_placement.py` and `python3 -B experiments/vandermonde_switch_shell.py`. I also formed each displayed witness times \(a\) directly and checked all 2,048 original evaluations and its integer squared length. For the first row, the exhaustive degree-64 enumeration gives 384 shortest words and the common-shell theorem gives 64 possible occupied blocks.

For the second row, the indices divisible by four select lifts of \(\beta'=\omega^{16}=97646\) or its inverse, of order 512. In degree 256 the mask prescribes six consecutive added checks on each of the two eligible half-fibers. The protected half has eight indices, and \(5^{256}p^4<8^{256}\). The first Vandermonde step therefore makes every original normalized word through energy five integral. The second puts every occupied block in the degree-256 ideal vanishing at both reciprocal roots. The word \(1+Y^{15}+Y^{-15}+Y^{117}+Y^{-117}\) witnesses energy five there. This proves an upper bound in the original lattice and reduces the lower bound to the two reciprocal checks. [Vandermonde transfer](VANDERMONDE_SWITCH_SHELLS.md)

For the lower bound, write each signed unit coefficient as an atom in \(\mu_{512}\subset\mathbb F_p^\times\). Distinct coefficient positions exclude repeated and opposite atoms. Both the atom sum and the inverse sum must vanish. One atom cannot vanish, and two would have to be opposites. Three atoms give \(e_1=e_2=0\), so their ratios would include a nontrivial cube root in \(\mu_{512}\). Four give \(e_1=e_3=0\), so their monic root polynomial is even and its roots occur in opposite pairs. The only other nonzero shape through energy four with a coefficient of magnitude two is a monomial. At energy five, a magnitude-two coefficient and a unit coefficient would give \(4=1\pmod p\) by the two checks. Thus all minimizers consist of five signed atoms on different positions.

The replay normalizes one of the five atoms to 1 and matches unordered pairs by their sum and inverse sum. The four remaining, sorted exponents have a unique split after the first two. The count in degree 256 is \(512\cdot15/5=1536\), and the 16 block locations give the stated 24,576. Both shells have three orbits under the \(2n\) signed rotations. The proof certifies the entire original shells using the lower-dimensional enumeration and transfer. [Exact counter and original-check tests](../code/experiments/paired_switch_placement.py)

## Which invariants agree

The normalized ideals have covolume one and twelve positive and twelve negative valuations, all of magnitude one above \(p\). Each has six positive and six negative valuations on either degree-64 fiber. The involution \(\sigma(X)=-X\) takes \(U\) to \(U^{-1}\), as does complex conjugation \(c\). Every relative ideal norm to a proper field in the standard dyadic tower is the unit ideal. In fact every proper subfield gives the unit norm ideal except \(K^{\langle c\sigma\rangle}\). Indeed \(G=\mathrm{Gal}(K/\mathbb Q)\simeq C_{n/2}\times\langle c\rangle\). Any subgroup of order at least four contains \(\sigma\), either as the involution power of an element of order at least four or as one of the three involutions of an elementary abelian subgroup of order four. The subgroup \(\langle c\sigma\rangle\) fixes \(U\), so its norm extended back to \(K\) is \(U^2\) and distinguishes the masks.

Contraction already distinguishes the two ideals *within* the standard tower. In degree 256 the occupied prime exponents are \(\pm(1+128i)\bmod512\). Each occupied prime has both signs upstairs, and its contracted valuation is the maximum, one. The first mask occupies all four residues of \(i\bmod4\), the second only one. Their contraction norms are consequently \(p^8\) and \(p^2\). In the known coefficient chart the immediate contraction \(U\cap K_{n/2}\) even determines the full mask. Each antipodal pair has one eligible root of valuation zero or one and one old root of valuation zero or minus one. Their maximum records exactly whether the eligible check was added.

Both ideals also have optimal marked cubic index \(p^{12}\). For a comparison \(uR\) with \(u\bar u=1\), let \(I=[U:U\cap uR]=[uR:U\cap uR]\), equal by covolume. The denominator ideal of \(uU^{-1}\) has norm \(I\), so the denominator norm of \(u\) is at most \(I p^{12}\). Taking \(u=1\) attains \(I=p^{12}\). Any competitor as good would have denominator norm at most \(p^{24}<2^{4096/4}\), forcing the unitary \(u\) to be a root of unity by the general denominator bound. This optimizes over cubic models respecting the specified ring action. [Denominator theorem](SMALL_DENOMINATOR_SVP.md)

## An infinite paired separation

Fix \(L>0\), a dyadic \(m>8L\), and a fixed dyadic stride \(d\ge2\). Let \(e=n/m\) and choose a split \(p\le n^L\). In \(K_m\) impose the reciprocal checks above \(\omega^e\) and its inverse, with lower minimum \(E_m\). In \(K_{dm}\) use \(\omega^{e/d}\) and its inverse and define \(E_{dm}\) likewise. The norm and collision bounds give \(E_t=\Theta_t(p^{4/t})\) for these two fixed degrees. For every sufficiently large eligible \(n\), choose

\[
 T_1=\{0,1,\ldots,E_m-1\},\qquad T_2=\{0,d,\ldots,d(E_m-1)\}.
\]

In each case switch \(T_i\cup(T_i+e/2)\). These are legal first-half placements because \(dE_m=o(e)\). Both masks have \(2E_m\) switches and the same relative unit norm ideals described above, with the same sole exceptional subfield. In the degree-\(m\) description the first mask supplies \(E_m\) consecutive checks per eligible side. In the degree-\(dm\) description the second mask supplies the same number of consecutive checks per side, since its stride becomes one and the antipodal shift becomes \(e/(2d)\). Eventually \(E_{dm}<E_m\), and the common-shell theorem applies in both degrees. The normalized minima are \(E_m\) and \(E_{dm}\), whose ratio is \(\Theta_{m,d}(p^{4(d-1)/(dm)})\). Taking \(L=6\) permits an infinite sequence by Linnik's theorem as in the common-shell construction. [Uniform bounds and prime existence](VANDERMONDE_SWITCH_SHELLS.md)

Since \(E_m\log p=o(n)\), the same denominator argument gives the common optimal marked cubic index \(p^{2E_m}\). It also excludes a unitary generator of the nontrivial quotient \(U/\sigma U=U^2\), whose denominator has norm \(p^{4E_m}\). An ordinary orthogonal decomposition would give such a generator by the top-involution argument, so both lattices are ordinarily indecomposable. Equality of the shell cardinalities above is a finite computation. The growing-family derivation establishes the separation in minimum, the common index and the stated norm identities. [Ordinary decomposition argument](INDECOMPOSABLE_REDUCTION.md)

## Post hoc check of the two eigenspaces

Let \(\kappa=c\sigma\), so \(\kappa(X)=-X^{-1}\). **Each eigenspace of \(\kappa\) contains six shortest vectors of the first lattice and two shortest vectors of the second.** The counts hold for every involution obtained by multiplying \(\kappa\) by a scalar root. Thus one such involution suffices to retain a shortest vector in a sublattice of dimension 2,048 on both known inputs.

The following table records representatives from the existing lower-shell enumeration. In degree \(t\), the exponent set \(A\) denotes \(\sum_{j\in A}Y^j\), with \(Y^t=-1\). Exponents are read modulo \(2t\), so a shift of \(A\) represents a signed rotation. To verify the table, test \(\sum_{j\in A}(\omega^{n/t})^{\pm j}=0\bmod p\), check the displayed orbit sets are inequivalent under shifts, and compare \(-A\) with the three sets up to shift. The shell counts above give exactly three orbits in each degree, so the table covers them all. The even strides \(n/t\) ensure that \(\kappa(Y)=Y^{-1}\). [Lower-shell enumeration](../code/experiments/paired_switch_placement.py)

| Lower degree | Orbit | Exponents \(A\) | Orbit of \(-A\) |
|---:|---:|---|---:|
| 64 | 1 | 0, 1, 25, 26, 71, 83 | 1 |
| 64 | 2 | 0, 5, 13, 24, 32, 37 | 2 |
| 64 | 3 | 0, 5, 21, 40, 93, 112 | 3 |
| 256 | 1 | 0, 15, 30, 132, 410 | 1 |
| 256 | 2 | 0, 31, 77, 384, 416 | 3 |
| 256 | 3 | 0, 31, 127, 159, 466 | 2 |

The Jacobi ideal and \(U\) are \(\kappa\)-stable. On passing from \(U\) to \(J=aU\), the multiplier \(\kappa(a)/a\) is a unit of absolute square one and therefore a scalar root. This preserves the orbit permutation. For any involutory twist \(T=X^b\kappa\), take \(v\) in a stable orbit and write \(Tv=X^h v\). Applying \(T\) twice shows \(h\) is even. Replacing \(v\) by \(X^jv\) changes \(h\) to \(h+(n-2)j\bmod 2n\). Since \(\gcd(n-2,2n)=2\), exactly two of the \(2n\) rotations attain each of \(h=0\) and \(h=n\). These give an antipodal pair in each eigenspace. An exchanged orbit gives neither sign. In particular, the existence of some stable orbit could already be deduced from the odd total of three.

In a hidden marked chart, any returned \(\kappa\)-semilinear self-isometry differs by a scalar root from the transported \(\kappa\), since a marked linear self-isometry is a unit of absolute square one. The square of the result is \(I\) or \(-I\), and multiplying by the known scalar action \(X\) toggles the sign. Integer kernels give the eigensublattices of the resulting involution. Multiplication by \(X^{n/2}\) interchanges the signs, so either child suffices. This diagnostic used the certified original shells after the masks were known. It establishes preservation of the optimum in a child for these inputs. Exact shortest-vector search inside that child over the nonstandard field \(K^{\langle\kappa\rangle}\) remains a separate task.

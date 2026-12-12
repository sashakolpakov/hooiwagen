# Selecting a shortest word from one translated phase

One translated phase can encode both real components of a short vector. For a lattice of field rank \(b\) and an allowed group of phase readings with \(r\) generators, the search reduces to exact SVP in at most \(2r+2b\) real dimensions. It does not enumerate the group. The guarantee requires that a shortest vector's reading belong to the supplied group at the specified precision.

## The translation

Let \(K=\mathbb Q(X)\) with \(X\) of order \(2n\), \(n\ge4\) dyadic, \(R=\mathbb Z[X]\), and \(i=X^{n/2}\). For one coordinate \(f\in R\) write
\[
       c(f)=f+\bar f,\qquad d(f)=(f-\bar f)/i,\qquad 2f=c(f)+i d(f).
\]
Both readings are real algebraic integers. Conjugation and multiplication by \(i\) are signed permutations of the physical coefficient basis. In particular \(\|c(f)\|_2^2+\|d(f)\|_2^2=4\|f\|_2^2\).

Choose a dyadic integer \(t\ge2\) and a power \(L\) of \(t\) divisible by \(t^2\). Set \(M=L^2\). Choose integral \(C\equiv t+i\pmod{MR}\). For a native ideal \(P=(p,X-\omega)\) choose \(C\in P\) by changing its constant coefficient by a multiple of \(M\). Then \(F=C+L f\) belongs to \(P\) exactly when \(f\) does. For a general input lattice use the affine image \(C+L\Lambda\) and impose the original lattice condition on \(f\). All lengths in the search are lengths of \(f\).

The denominator of the phase \(z=F/\bar F\) is invertible modulo \(M\). Set \(z_0=(t+i)/(t-i)\) there. Since the ideal \(L R/MR\) has square zero, exact multiplication gives
\[
   z/z_0=1+L\frac{i}{t^2+1}\big(t d(f)-c(f)\big)\pmod{M R}.                 \tag{1}
\]
Dividing the difference from 1 by \(L\) gives an element of \(R/LR\). Undo the known unit factor. For the coefficient energy cap \(B\), choose \(t>4\sqrt B\). Then the negative of the packed reading modulo \(t\) recovers \(c(f)\) by centering. Add \(c(f)\) to the reading, divide by \(t\), and center modulo \(t\) to recover \(d(f)\). Both components have coefficient bound \(2\sqrt B<t/2\). This recovers the whole word from a single written phase in polynomial time.

## An entire group of readings

Let \(\sigma X=X^5\), which fixes \(i\), and put \(W=(1-\sigma)^j\) for a specified integer \(j\ge0\). Its multiplicative counterpart takes a phase to \(z/\sigma z\), iterated \(j\) times. After applying this operator to the relative phase in (1), the reading is exactly \(i(t Wd-Wc)/(t^2+1)\) modulo \(L\). For \(j\ge1\) the known reference phase \(z_0\) has multiplicative difference 1. For \(j=0\) divide by it explicitly.

In field rank \(b\), use (1) on each coordinate. One group may constrain the whole tuple. Given a multiplicative subgroup on these coordinates with at most \(r\) generators, intersect it with the layer \((1+LR/MR)^b\). After dividing by \(L\) and undoing the unit factor in (1), this gives an additive subgroup \(G\subset(R/LR)^b\) with at most \(r\) generators. Every subgroup of a finite abelian 2-group on \(r\) generators has at most \(r\) generators by the structure theorem. The unit presentation and integer normal forms compute the intersection in polynomial time in the precision. One can also start with an additive group on this layer. For the purpose of finding an original shortest word covered by a coset, one may enlarge the allowed group by the coset representative and use \(r+1\) in the bound. [Local unit presentation](REAL_PHASE_DERIVATIVES.md)

For a written full lattice \(\Lambda\subset R^b\), form the integral sublattice
\[
     \Lambda_G=\{f\in\Lambda:t Wd(f)-Wc(f)\bmod L\in G\}.
\]
It contains \(L\Lambda\). Its basis follows by integer linear equations with auxiliary subgroup coefficients, projection and Hermite normal form. The original constraints and metric are retained.

## Bounding the dimension of the short vectors

Let \(N=bn\). Compute an integer bound \(U_0\ge1\) for each physical coefficient of \(Wc(f),Wd(f)\) whenever the original squared norm of \(f\) is at most \(2^N B\). For the ordinary coefficient metric one can use \(U_0=2^{j+1+\lceil N/2\rceil}\lceil\sqrt{B+1}\rceil\). For a positive rational input Gram \(G_0\) in lattice coordinates, each physical coordinate is a known rational row \(v\), with bound \(\sqrt{2^N B\,vG_0^{-1}v^t}\) before applying the coefficient operators. Conjugation and multiplication by \(i\) cost at most a factor two for either real reading, and applying \(W\) costs at most \(2^j\) in maximum norm. All bound bits are polynomial in the input, \(j\) and \(\log(B+1)\). Coordinates in \(R^b\) require no free integral module basis. In a rational module presentation select a field basis by linear independence of its scalar orbits, invert the resulting rational coordinate matrix and clear its denominators on the written lattice basis.

Put \(s=r+1\), choose a power of two \(t>2^{s+1}s!U_0^s\), and take \(L=t^{s+1}\). The bit length of \(L\) is \(O(s^2(1+\log U_0+\log(s+1)))\). Thus writing the precision costs polynomial time even for \(j\) polynomial in the input length.

Run exact \(3/4\)-LLL on \(\Lambda_G\) in the original metric. Keep the prefix through the last Gram–Schmidt vector of squared norm at most \(B\), or take the empty prefix if there is none. A lattice word through \(B\) belongs to this prefix by projecting its last nonzero coefficient. Every row of the prefix has squared norm at most \(2^N B\). Indeed the Lovász inequalities bound each preceding squared Gram–Schmidt norm by twice the subsequent one. Size reduction bounds the earlier coefficients in any row by \(1/2\), so the resulting geometric sum is at most \(2^N B\). The prefix rows generate the full intersection of their rational span with \(\Lambda_G\).

For these rows \(f_h\), write \(U_h=Wc(f_h)\), \(V_h=Wd(f_h)\) in all \(N\) physical coefficients. Every \(s\)-row, \(s\)-column minor of the matrix with rows \(tV_h-U_h\) vanishes modulo \(L\), because the rows belong modulo \(L\) to a group generated by fewer than \(s\) elements. This uses multilinearity of determinants over \(\mathbb Z/L\mathbb Z\), including at composite moduli. For each minor let \(P(T)\) be the same determinant with the formal variable \(T\) in place of \(t\). Its degree is at most \(s\) and each integer coefficient has absolute value at most \(2^s s!U_0^s<t/2\). Hence \(|P(t)|<t^{s+1}=L\), so \(P(t)=0\) in the integers. Successive reduction modulo \(t\) forces every coefficient of \(P\) to vanish. The constant and degree-\(s\) coefficients show separately that the matrices of the \(U_h\) and of the \(V_h\) each have rational rank at most \(r\).

The rational map \(f\mapsto(Wc(f),Wd(f))\) has kernel dimension \(2b\) for \(j\ge1\). Indeed \(\sigma\) is of finite order and diagonalizable in characteristic zero, with fixed field \(\mathbb Q(i)\). For \(j=0\) the kernel is zero. The prefix therefore has rank at most \(2r+2b\), or \(2r\) for \(j=0\). This controls the short part of the actual lattice even if the modular derivative has many solutions.

Compute the shortest vector in this prefix and check the original cap. In rank \(d\), size-reduced LLL followed by exact enumeration through the smaller of \(B\) and the squared length of its first row costs \(2^{O(d^2)}\) times polynomial bit arithmetic. The squared Gram–Schmidt norms are at least \(2^{-(d-1)}\) times that first-row squared length, so every level has at most \(2^{O(d)}\) integer choices. This gives a classical polynomial cost after group acquisition for fixed \(r,b\) and polynomial \(j\), and a quasipolynomial cost for polylogarithmic \(r,b\). The cost of acquiring the initial generators belongs to the total. It can, for instance, be paid by the specified prime-panel algorithm. [Acquiring compact groups from primes](REAL_SOURCE_PHASES.md)

Every shortest word with the tested reading survives in the prefix. A word from any other panel can still be verified as an original lattice word and compared with the incumbent. Proving that a small input-generated panel covers a shortest word at the specified precision remains open. The fixed-precision exhaustion bound for repeated Galois differences does not imply that coverage when the chosen precision grows with \(j\).

## Covering all bounded Gaussian translations together

Fix the split native input \((n,p,\omega)\), the physical cap \(B\ge1\), and \(j\ge1\). Put \(m=n/2\), \(i=X^m\), \(E=K^+\), \(T=O_E\), and \(W=(1-\sigma)^j\), where \(\sigma X=X^5\). Take an integer tag-height cap \(S\ge1\), given in binary. Consider **all** primitive integer pairs \((a,b)\) with \(a^2+b^2\) odd and

\[
   2D<\max(|a|,|b|)\le S,\qquad D=2\lfloor\sqrt B\rfloor .
\]

If this interval is empty there is nothing to price. A single subgroup \(H\subset (R/L^2R)^\times\) with at most \(r\) generators is used for every tag, at the common dyadic precision specified below. The subgroup may depend on the native input and that precision. For each pair choose \(C\in P\) with \(C\equiv a+i b\pmod {L^2R}\). For example take \(C=a+ib+L^2 u\) with \(u\equiv-(a+\omega^m b)(L^2)^{-1}\pmod p\). Its local class is a unit by the parity assumption. Thus both the translate \(F=C+Lf\) of a native word and its phase are defined at the required places.

The algorithm includes every native \(f\) through \(B\) for which at least one such tag satisfies \(\delta^j(F/\bar F)\in H\), with \(\delta(z)=z/\sigma(z)\). It costs \((2D+1)^{2r+O(1)}\operatorname{poly}(n,j,\log S,\log B,\text{written group size in bits})\) bit operations, where the written size measures the generator descriptions. It checks the energy, integrality, nonvanishing and native congruence of each output. A guarantee that some minimum satisfies the subgroup condition is a separate hypothesis.

Write \(c=f+\bar f\), \(d=(f-\bar f)/i\). The integral real basis \(1,X^s+X^{-s}\ (1\le s<m)\) reads their coefficients at sites \(0,\ldots,m-1\) directly from the physical power basis. Every coordinate of \(c,d\) has absolute value at most \(D\). The Gaussian phase of \(C\bmod L^2\) is fixed by \(\sigma\). Hence

\[
 \delta^j(F/\bar F)=1-iL\,W(bc-ad)/(a^2+b^2)\pmod {L^2R} .
\]

Here all products of two increments divisible by \(L\) vanish. Form the common additive group

\[
 G=\{y\in T/LT:1-iL y\in H\}.
\]

This is an intersection in the square-zero group, followed by its additive coordinate isomorphism. It is computable by integer normal forms using the local unit-group presentation. It has at most \(r\) generators, since subgroups of an \(r\)-generated finite abelian 2-group have that property. The odd scalar \(a^2+b^2\) and its inverse preserve \(G\). Thus \(W(bc-ad)\bmod L\in G\) for every covered translation, with exactly the same \(G\) for every \((a,b)\).

Set \(r'=\min(r,m)\), \(U=m\,2^{j+1} S D\), and \(R_0=2^m U\). Choose any dyadic \(L>(r'+1)! R_0^{r'+1}\). The Euclidean norm in real *coefficient coordinates* of \(W(bc-ad)\) is at most \(U\), since \(\sigma\) is a signed permutation there. Apply exact \(3/4\)-LLL to the full lattice of integral lifts of \(G\). Retain the prefix through the last Gram–Schmidt length at most \(U\), taking the zero prefix if there is none. The last nonzero coefficient of a short lattice vector shows it belongs to the prefix. The Lovász inequalities read backwards and size reduction bound every retained row length by \(2^{m/2}U\le R_0\). Every \((r'+1)\)-minor of those rows vanishes modulo \(L\) because their residues factor through a generator matrix with at most \(r'\) rows. Its absolute value is strictly below \(L\). The prefix therefore spans a computable rational space \(V\) of dimension at most \(r'\), including the case \(r'=m\) by the ambient dimension bound. This step uses \(\log L=O((r'+1)(m+j+\log(SB)+\log(m+1)))\) bits of precision.

Compute \(V'=W^{-1}V\subset E\) over \(\mathbb Q\). Its dimension \(k\) is at most \(r'+1\): on the real field \(\sigma\) generates the cyclic Galois group, so the rational kernel of every positive power of \(1-\sigma\) is the constants. Pick \(k\) coordinate sites giving an invertible projection on \(V'\). Enumerate the possible integer values of both \(c,d\) on these sites, at most \((2D+1)^{2k}\) choices. Interpolate each set of values in \(V'\), obtaining rational coefficient vectors \(c_*,d_*\). By linearity and uniqueness of interpolation, every true covered word in this branch satisfies

\[
          b(c-c_*)=a(d-d_*).
\]

If \(d=d_*\), then \(c=c_*\) since \(b\ne0\), so try the interpolated pair immediately. This branch needs no tag to supply the original word. Otherwise try every site \(s\) and its at most \((2D+1)^2\) possible pair of integer coordinates. When \(d_s\ne(d_*)_s\), this determines the rational ratio \(a/b=(c_s-(c_*)_s)/(d_s-(d_*)_s)\). Reduce it to a primitive pair, check the height and parity conditions, and identify opposite signs. At every other site solve \(b c_u-a d_u=b(c_*)_u-a(d_*)_u\) in the integer square \([-D,D]^2\), rejecting a nonintegral right side. An integer difference between solutions is a multiple of \((a,b)\), so at most one pair fits. Extended Euclid with interval bounds, or testing the small square directly, suffices. Reconstruct \(f=(c+i d)/2\) and verify it in the original input. For a determined tag the subgroup condition can also be tested directly. The primitive cases \(a=0\) or \(b=0\) have height one and were excluded by the stated lower cutoff. Zero coordinates or a zero-dimensional input group need no special inversion. The algorithm enumerates no tag interval, finite subgroup, or derivative preimage.

## Native replay

Take \(n=8,p=1{,}282{,}529,\omega=1{,}200{,}562\), and \(j=1\). The shortest input reduced-basis row has energy 54, giving the improvement cap 53. The replay forms the nonzero real readings \(Wc,Wd\) of the eight input rows, identifies equal readings up to sign, and tries all 91 unordered pairs among the 14 remaining readings. It constructs the native preimage lattice, applies the prefix cutoff and checks each hit against the original multiplicative phase equation by exact ring arithmetic. It also tries the 14 individual generators.

With \(t=2^{46},\ L=2^{184}\), one pair of readings generates a group of order \(2^{366}\) and gives a rank-one prefix. It uses \(Wd\) of the second row and \(-Wc\) of the sixth. The word \((6,0,2,0,-2,-1,-2,-2)\) has energy 53. All 90 other pairs give empty prefixes, and the complete pair search visits 94 enumeration nodes. All single generators miss. An independent enumeration in the full native lattice excludes every nonzero word through 52 in 141 nodes. Signed pair differences of the original basis rows also attain 53 on this input.

The fixture was found in an exploratory scan as the 2,075th prime congruent to one modulo 16 above \(2^{20}\). On the prior degree-16 fixture with \(p=99713\), all 3,654 triples of unrotated polarizations missed. The replay tests the fixed degree-eight instance without using a known minimum during selection. [Portable replay](../code/experiments/packed_phase_subgroups.py)

A separate degree-16 replay tests how to obtain a source from the input. For \(n=16,p=4166689,\omega=3129791\), both the original LLL rows and all unrotated signed pairs of distinct rows miss energy 14. Write \(f=a+Xb\) in real coordinates. Reduce the sheared lattice under \(f\mapsto f+Xa\), then take its reduced rows \(h\) in order. The second row gives a native relative source \(ph\). With real tag \(32+X\) and \(L=1024\), the single translated phase decodes the original word of energy 14. An independent search in the original lattice excludes all energies through 13 in 2,275 nodes. Directly undoing the shear gives the same word. Thus this fixture demonstrates an input-selected source and does not establish a general advantage over reducing a sheared basis. [Single-source replay](../code/experiments/packed_phase_shear.py)

For a family of sources formed directly from native basis rows, matching the local precision to the derivative depth makes it possible to search even the union over all depths. [All-depth search and its coverage condition](NATIVE_PHASE_DEPTHS.md)

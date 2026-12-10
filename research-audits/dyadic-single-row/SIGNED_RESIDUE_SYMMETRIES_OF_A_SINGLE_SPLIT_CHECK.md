# Signed residues and the ordinary symmetries of a split prime check

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and let \(a\bmod p\) have order \(2n\) at a rational prime \(p\). On the coefficient cube \(C=R^r=\mathbb Z^{rn}\) use squared Euclidean length. For a nonzero row \(c\in\mathbb F_p^r\), put
\[
 L=\ker\ell,\qquad \ell(x)=\sum_{i=1}^r c_i x_i(a),\qquad
 H=\langle a\rangle,\qquad Jx=\zeta_{2n}x .
\]
The raw check determines whether signed coordinates can be regrouped into fewer lanes at a larger dyadic conductor. At rank two it decides whether *any* ordinary isometry can identify the check with a unary ideal at twice the degree. The test, the resulting change of coordinates, and the small-shell solver below are deterministic and polynomial in the written input for fixed \(r\). Deciding whether an additional isometry exchanges two unimodular overlattices has a separate cost.

The same-rank compiler supplies these checks. Earlier symmetry results determine ordinary automorphisms of dyadically unitary unary ideals. Earlier neighbor and conductor constructions search for integral operators on related lattices. Here the two distinguished lines in a split discriminant plane and the signed evaluations of the actual cube coordinates determine the possible scalar orders directly. [Same-rank compiler](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Unary symmetry theorem](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) · [Unimodular neighbor method](../../UNIMODULAR_NEIGHBOR_FOLD.md) · [Conductor residue lifts](../../CONDUCTOR_SQUARE_ROOT_LIFTS.md)

## The coordinate evaluations

A zero lane gives minimum one. The full first shell consists of the signed coordinate units in the zero lanes. If all lanes are nonzero but \(c_iH=c_jH\) for some \(i\ne j\), the minimum is two. Every tie is a pair of signed coordinate units on distinct axes whose residues sum to zero. The \(2n\) signed evaluations in a single lane are distinct. These cases take at most quadratically many pair tests.

For these easy shells one can also decide *compatible signed-coordinate* packing. For a dyadic \(e\mid r\), an \(e\)-fold packing with new shift \(T\) satisfying \(T^e=J\) exists precisely when \(e\) divides the number of zero lanes and some \(\lambda\in\mathbb F_p^\times\) satisfies \(\lambda^e=a\) and preserves the multiset of nonzero signed residues. Indeed \(T\) acts on \(C/L\) by \(\lambda\). Its signed cycles have length \(2ne\), since \(T^{ne}=-I\), so the zero axes require groups of \(e\) lanes. Conversely \(\lambda\) has order \(2ne\). In each \(\langle\lambda\rangle\)-orbit the \(e\) native \(H\)-cosets occur with equal multiplicities. Match their lane copies, and choose signed units \(v_j\) with residues \(b\lambda^j\) for \(0\le j<e\). Put \(J^k v_j\) at position \(ek+j\) of the new lane. The same interleaving works on each group of \(e\) zero lanes. This constructs \(T\) and both signed coordinate maps. For any fixed nonzero residue \(w\), every candidate \(\lambda\) is a ratio of another observed signed residue to \(w\), so no scan of \(\mathbb F_p^\times\) is needed.

For the rest of the group calculation take distinct, nonzero lane cosets, and set
\[
 W=\bigcup_i c_iH,\qquad M=\{\lambda\in\mathbb F_p^\times:\lambda W=W\}.
\]
Each element of \(W\) is the evaluation of exactly one signed coordinate unit. An ordinary isometry of \(C\) is a signed permutation. It preserves \(L\) precisely when it induces multiplication by a scalar on \(C/L=\mathbb F_p\). For each \(\lambda\in M\) there is exactly one such permutation \(T_\lambda\). Send the unit with value \(w\) to the unit with value \(\lambda w\). The assignment respects opposite signs and composes by multiplication. In particular \(T_a=J\). The entire stabilizer of \(C\) in the ordinary isometry group of \(L\) is thus \(M\), a cyclic group. Testing the at most \(2nr\) candidates in \(c_1^{-1}W\) finds it. If \(e=|M|/(2n)\), its free action on \(W\) gives \(e\mid r\).

## The other unimodular overlattice

Write \(L^\#\) for the Euclidean dual and \(\mathcal D=L^\#/L\). Its order is \(p^2\). Let \(v\in\mathbb Z^{rn}\) lift the vector of coordinate evaluations, with entries \(c_i a^j\bmod p\). Then \(L^\#=C+\mathbb Z v/p\). Since \(a^2\) has order \(n\),
\[
 v\cdot v\equiv \sum_i c_i^2\sum_{j=0}^{n-1}a^{2j}=0\pmod p .
\]
Thus \(v\in L\), and \(p\mathcal D=0\). The pairing \(p\langle x,y\rangle\bmod p\) on \(\mathcal D\) is nondegenerate. The line \(C/L\) is isotropic. In odd characteristic a nondegenerate split symmetric plane has exactly two isotropic lines: in a hyperbolic basis they are the two coordinate axes. Denote the preimage of the second line by \(C'\). These are the only integral unimodular overlattices of \(L\). The mark acts by \(a\) on \(C/L\) and by \(a^{-1}\) on \(L^\#/C\), by the perfect dual pairing. Its action on \(C'/L\) is therefore \(a^{-1}\).

Every ordinary isometry of \(L\) permutes \(C,C'\), so the cube stabilizer \(M\) is normal of index at most two. An outside isometry \(U\) interchanges the lines and conjugates \(T_\lambda\) to \(T_{\lambda^{-1}}\). Indeed the two line eigenvalues of \(T_\lambda\) are \(\lambda,\lambda^{-1}\), and its eigenvalue on \(C/L\) determines a cube-preserving isometry. Choose generators \(v,w\) of the two lines. Write \(Uv=bw\) and \(Uw=cv\). The discriminant pairing is symmetric and \(v,w\) have nonzero pairing, so its preservation gives \(bc=1\) in \(\mathbb F_p\). Thus \(U^2\) acts trivially on \(\mathcal D\). Since \(U^2\) preserves the cube, faithfulness on \(C/L\) gives \(U^2=I\) on the entire lattice. The full group is cyclic \(M\) if there is no swap, and dihedral of order \(2|M|\) otherwise.

For repeated or zero lane weights the same calculation puts the square of every swap in the kernel of the action on \(\mathcal D\). This kernel consists of the signed cube permutations preserving each signed coordinate unit's evaluation. It can act nontrivially on the lattice. For example take \(R=\mathbb Z[i]\), \(p=5\), \(a=2\), and row \((1,0)\). Then \(L=(2-i)R\oplus R\). With \(g=2-i\), the ordinary isometry \((x,y)\mapsto ((g/\bar g)\bar x,iy)\) preserves \(L\) and moves the cube because \(g/\bar g\notin R\). Its square acts as \((x,y)\mapsto(x,-y)\). The group and swap tests below use the distinct nonzero weight hypothesis.

There is a class obstruction. Write \(P=(p,\zeta_{2n}-a)\). In the original free field coordinates, the determinant ideal of \(L\) is \(P\) since \(C/L\simeq R/P\). Similarly \(C'/L\simeq R/\bar P\), so the determinant ideal of \(C'\) is \(P/\bar P\). A swap conjugates \(J\) to \(J^{-1}\), and hence takes an \(R\)-basis of \(C\) to an \(R\)-basis of \(C'\) conjugate-linearly. A nontrivial class of \(P/\bar P\) excludes the swap.

There is also a test independent of a class oracle. Compute \(\mathcal D\) by integer normal form and take the preimage of \(\ker(J-a^{-1}I)\) for \(C'\); the eigenvalues are distinct. Every nonzero saturated ordinary sublattice of the integral unimodular \(C'\) has Gram determinant at least one, and \(C'\) itself has determinant one. Its first squared normalized determinant is therefore one. At fixed ring rank the complete homogeneous ball theorem through squared grade one supplies all its unit vectors in bounded-error expected quantum \(2^{O_r(\log^2(2n))}\operatorname{poly}(\log p,n)\) time. Distinct unit vectors up to sign in an integral Euclidean lattice are orthogonal, so there are at most \(2rn\). For each choice of \(r\) such vectors \(y_i\), send \(J^je_i\) to \(J^{-j}y_i\) for \(0\le j<n\); here \(e_i\) is the constant unit in lane \(i\). Check the rational isometry, \(U(C)=C'\), and \(U(L)=L\) exactly. This covers every swap and the remaining normal-form work has polynomial bit cost for fixed \(r\). A passing swap is verified; a negative outcome uses the completeness probability of the ball supplier. The conductor test below needs only the deterministic computation of \(M\). [Fixed-rank homogeneous ball theorem](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md)

## Small words and packing

If an odd prime \(\ell\) divides \(|M|\), then \(\ell\mid e\) and \(\ell\le r\). Find \(\lambda\in M\) of order \(\ell\) by testing the written finite group. For any signed coordinate unit \(u\),
\[
    x=\sum_{j=0}^{\ell-1}T_\lambda^j u\in L,\qquad \|x\|^2=\ell .
\]
The evaluations sum to zero by the geometric series; the underlying axes are distinct since \(-1\notin\langle\lambda\rangle\). Enumerate all integer words through grade \(\ell\), test the original check and keep every nonzero word at the least attained grade. Each trial uses at most \(\ell\) coordinates with coefficients in \([-\sqrt\ell,\sqrt\ell]\). The price is \((rn)^{O(\ell)}\operatorname{poly}(\log p)\) for fixed rank, including rejected words.

If \(M\) is a 2-group, put \(N=ne\). One can choose a generator \(\beta\) of \(M\) with \(\beta^e=a\). For any generator \(z\), write \(z^e=a^u\) with \(u\) odd. An odd inverse of \(u\) modulo \(2n\) gives the required power of \(z\). All exponents can be found by testing this group of size at most \(2nr\).

Choose one signed unit \(u_j\) per \(M\)-orbit of \(W\). The vectors \(T_\beta^k u_j\), \(0\le k<N\), use every ordinary axis exactly once up to sign, because \(\beta^N=-1\). They form an orthonormal integral basis. Write its \(j\)th lane as \(f_j(Y)\in\mathbb Z[Y]/(Y^N+1)\). The original condition becomes
\[
                  \sum_{j=1}^{r/e}\ell(u_j) f_j(\beta)=0\bmod p.
\]
The maps in both directions are signed permutations. The original mark is multiplication by \(Y^e\), so the orientation of its residue remains \(a\). This is an exact rank-\(r/e\) check at dyadic degree \(N\), with unchanged ordinary dimension, cost and all ties. The set of signed evaluations remains \(W\), so a single maximal packing already obtains its full multiplicative stabilizer. No ordinary isometry can give a larger dyadic scalar order, since every element outside \(M\) has order two and \(|M|\ge2n\ge4\). Additional work is required to solve the packed prime check unless an independent first-word algorithm applies.

## The complete rank-two criterion

Normalize the row to \((c,1)\) when both lanes are nonzero. It is ordinarily isometric to a unary dyadic cyclotomic ideal of degree \(2n\) with invariant metric **if and only if** \(\operatorname{ord}_p(c)=4n\).

* For \(c\notin H\), the stabilizer of \(H\cup cH\) has index two over \(H\) exactly when \(c^2\in H\). In the cyclic group \(\mathbb F_p^\times\), this and \(c\notin H\) mean that \(c\) has order \(4n\). The preceding construction gives the unary prime explicitly at a primitive root \(\beta\) satisfying \(\beta^2=a\). In the other case every ordinary isometry has order at most \(2n\), whereas multiplication by a primitive \(4n\)-th root on a unary ideal has order \(4n\).
* For \(c\in H\), rotate one lane to get the row \((1,1)\). The first shell has grade two and consists precisely of \(\pm(\zeta^j,-\zeta^j)\), \(0\le j<n\). Its rational span has dimension \(n\). A nonzero first word and its rotations on a degree-\(2n\) unary ideal span all \(2n\) dimensions, since the marking is rationally irreducible. A row with one zero lane has the same half-dimensional span at grade one.

For example, a certified degree-\(2n\) canonical split prime with primitive residue \(b\) gives two lanes at \(a=b^2\), \(c=b\): send \((u,v)\) to \(v+Yu\) with \(Y\) evaluated at \(b\). The exact unary solver for the known high-minimum family then returns the original two-lane first shell, including at polynomially growing normalized minimum. For a general prime, the isometry and its inverse still exist under the criterion, while the unary optimization is a separate task. [Certified high-minimum prime family](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md)

As a finite check, for \(n=2,p=17,a=4\) form the integral kernel basis from the row \((c,4c,1,4)\) by using the third coordinate as pivot. PARI's ordinary quadratic-form automorphism and minimum calculations give the following values. The large group at \(c=1\) belongs to the repeated-coset case, whose first shell spans just two dimensions.

| \(c\) | Order modulo 17 | Ordinary group order | Squared minimum | Ties | Degree-four unary presentation |
|---:|---:|---:|---:|---:|:---|
| 1 | 1 | 32 | 2 | 4 | No |
| 2 | 8 | 16 | 5 | 8 | Yes |
| 3 | 16 | 8 | 3 | 4 | No |

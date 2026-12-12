# Counting a shortest-shell reading from the stabilizer of its written normal

Let \(L\) have positive integral Gram matrix \(G\), ordinary rank \(D=rn\), and an integral isometry \(J\) with \(J^n=-1\), where \(n\) is a power of two. Write \(q(x)=\langle x,x\rangle\), \(K=\mathbb Q[X]/(X^n+1)\), and \(\mu=\min_{0\ne x\in L}q(x)\). The earlier semilinear and sign-group reductions count rotation orbits. Here the subgroup fixes the actual reading and handles its oriented and antipodal counts separately. [Semilinear orbit counts](SEMILINEAR_ORBIT_COUNT.md) · [Normalized sign-group counts](ODD_ORBIT_COUNTS_FROM_NORMALIZED_SIGN_GROUPS.md)

A written nonzero \(u\in L\) specifies \(\ell(x)=\langle u,x\rangle\). This note computes two parities directly on these physical inputs. They are the oriented count
\[
 h_j(s)=\#\{x\in L:q(x)=j,\ \ell(x)=s\}\pmod2
\]
and, for \(j>0\), the number of antipodal pairs in \(q(x)=j,\ell(x)=0\) modulo two. The algorithm has a measured dimension bound. It also produces an original shortest word whenever a unique oriented reading on the first shell guarantees capture. A family below attains a globally unique positive endpoint at a growing transverse squared distance.

## A subgroup computed from the Gram, mark and normal

Put \(S=[u,Ju,\ldots,J^{n-1}u]\). The columns are independent by irreducibility of \(X^n+1\). Put \(U=Ku\), \(S^\dagger=(S^tGS)^{-1}S^tG\), and \(P=SS^\dagger\). For each \(\sigma\in\operatorname{Gal}(K/\mathbb Q)\) let \(B_\sigma\) be its signed permutation matrix on the power basis. For \(a\bmod 2n\) test
\[
    A_{\sigma,a}=S B_\sigma S^\dagger+J^a(1-P),
    \qquad A_{\sigma,a} L=L,\qquad A_{\sigma,a}^tG A_{\sigma,a}=G.       \tag{1}
\]
In coordinates of an actual integral basis both tests are rational matrix arithmetic. One can check integrality and determinant \(\pm1\) directly. The orthogonal complement is \(J\)-stable. On \(U\) the map sends \(f(J)u\) to \(\sigma(f)(J)u\) and fixes \(u\). On \(U^\perp\) it is a mark power. Thus all the passing pairs form an abelian two-group \(H\) inside \(\operatorname{Gal}(K/\mathbb Q)\times\mathbb Z/(2n)\). Keep the entire table if some pairs induce identical matrices. The table has at most \(2n^2\) entries. Powers, linear solves, intersections, and integral kernels below use polynomial bit operations in \(D\) and the original binary length \(\beta\) with an absolute exponent. In particular, multiplying a written mark at most \(2n\) times increases bit lengths by at most \(O(n(\beta+\log D))\) before the rational determinant bounds.

For each homomorphism \(\chi:H\to\{1,-1\}\), form
\[
       L_\chi=L\cap\bigcap_{h\in H}\ker(A_h-\chi(h)1).
\]
There are at most eight such characters. The ambient group is a product of at most three cyclic two-groups, including \(n=1,2\), so its subgroup has at most three generators. Squaring and table reduction give \(H/2H\) explicitly. Saturated integer nullspaces give the actual \(L_\chi\). Denote the trivial character by \(+\).

Every oriented shell at a fixed reading is \(H\)-stable. Counting its orbits modulo two leaves exactly the words in \(L_+\). For antipodal pairs with zero reading, a fixed pair is one on which every \(h\) acts by one sign. That sign defines a unique character at every nonzero word. Hence the pair parity is the sum, over \(\chi\), of the numbers of zero-reading pairs in \(L_\chi\) modulo two. The grade-zero oriented case simply gives \(h_0(s)=1[s=0]\).

Let \(H_0\) be the projection to the Galois group and \(d=[K^{H_0}:\mathbb Q]=n/|H_0|\). In \(U\), any two nonzero vectors of one sign character have quotient fixed by \(H_0\) after identifying \(U\) with \(K\) via \(u\). Thus each such rational eigenspace has dimension at most \(d\). If \(r=1\), this bounds the whole calculation. For \(r>1\), any passing \(a\not\equiv0,n\bmod 2n\) excludes \(U^\perp\) from every sign eigenspace, since every complex eigenvalue of \(J\) is primitive of order \(2n\). For the oriented calculation alone, any passing \(a\not\equiv0\bmod 2n\) suffices. The actual computed ranks always give a cost bound.

Here is the enumeration cost with growing fixed-field degree. For a measured eigensublattice of positive rank \(e\), compute its squared minimum \(\lambda\) by exact ordinary SVP. Enumerate all classes modulo \(m\) times that sublattice for \(m=\lfloor2\sqrt{C/\lambda}\rfloor+1\). Exact ordinary CVP to zero in each class returns the only possible word through squared grade \(C\), since the distance between two distinct words in one class exceeds \(2\sqrt C\). Filter by the measured physical norms and readings. A rank-zero lattice contributes only zero. Single-exponential exact SVP and CVP therefore give the total cost, summed over at most eight lattices,
\[
       2^{O(e)}(1+2\sqrt{C/\lambda})^e
                   \operatorname{poly}(D,\beta,\log(2+C)).
\]
All cosets, including empty ones and tied CVP outputs above the cap, are charged. Integer comparisons suffice to choose \(m\). At \(C\le A\mu\) for any fixed \(A\), the ratio \(C/\lambda\le A\), so \(e=O(\log^2(2+D))\) costs \(\exp(O(\log^2(2+D)))\operatorname{poly}(\beta)\). In particular this applies through \(\mu+1\) without the evaluator being given \(\mu\). For enumeration at \(\mu+1\) the numerical argument \(C\) can be the tested grade itself. If the physical first shell has a uniquely occupied oriented reading, its word is fixed by \(H\). Then \(\min(L_+)=\mu\), and exact SVP in this acquired sublattice returns a true first. The value or sign of the exposing score is unnecessary for this last algorithm. An arbitrary input may have every first orbit of even size. [Exact ordinary SVP and CVP by Micciancio and Voulgaris](https://doi.org/10.1137/100811970)

## Coefficients covered by the calculation

For an integral unimodular source, the written prime-determinant guard produces \(T_b=(L\perp\mathbb Z\perp\mathbb Z^4)\cap(2u,-2b,r_b)^\perp\). Its four-coordinate condition forces all four pad coordinates to vanish throughout the specified cap. Consequently at \(g>0\) its raw coefficient modulo four is
\[
        r_{T_b}(g)=r_{\ker\ell}(g)
                    +2\sum_{1\le z\le\sqrt g}h_{g-z^2}(bz)\pmod4 .
\]
The first term is twice the zero-reading pair parity. The tables from (1) compute each individual coefficient on the original marked query presentation. All summands can be binned in one enumeration at cap \(g\). The cited search has \(g\le D+1\), so a direct loop is also polynomial. [Low-grade theta counts at one prime determinant](LOW_GRADE_THETA_MOD_FOUR_AT_ONE_PRIME_DETERMINANT.md)

Independently suppose \(q(u)=p\equiv3\bmod4\) is prime. Put \(Y=L+\mathbb Zu/p\), \(h=pj-s^2>0\), \(p\nmid s\). Orthogonal projection sends \(x\) to \(x-su/p\) on the specified reading. In \(Y=\mathbb Z(u/p)\perp\operatorname{pr}_{u^\perp}L\), pairs with both components nonzero cancel modulo two. The perpendicular numerator modulo \(p\) is minus the square of the original reading, while the axis contributes only squares. Each surviving perpendicular pair has a unique sign with reading residue \(s\), and adding \(su/p\) then gives the unique original lift. Thus (1) evaluates
\[
      \frac12 r_Y(h/p)\pmod2=h_j(s),\qquad
      r_{pY}(p^2j-ps^2)=r_Y(h/p).
\]
On a named nonzero projective line of \(L/pL\) one can acquire any norm-\(p\) generator by scanning the \(p-1\) residue classes using the radius-\(1/\sqrt p\) affine search after division by \(p\). This additional cost is polynomial in numerical \(p\) times the integral unit-ball algorithm. If several generators occur, one may try every returned one. On the family below the positive test uses the projection associated to the specified \(u\); the lattice \(pY\) itself depends only on the projective line. [Prime-norm line bijection and generator acquisition](FORWARD_COUNTS_ON_A_PRIME_NORM_LINE.md)

## Unary ideals and conjugation

In an ideal presentation \(I\) with weight \(\alpha\in K^+\) totally positive, \(q_\alpha(x)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)\). Here (1) acts by \(x\mapsto u\,\sigma(x/u)\). It preserves the lattice precisely when \(\sigma(I/u)=I/u\). It preserves the form precisely when \(\sigma(\alpha u\bar u)=\alpha u\bar u\). Indeed all automorphisms commute with complex conjugation, and polarizing the norm identity with the rational vector 1 in the \(x/u\) variable makes the real trace pairing nondegenerate. This also tests the automorphism of complex conjugation itself. Put \(F=K^{H_0}\). The fixed lattice is exactly \(u((I/u)\cap F)\). Its mean-trace weight is
\[
        w_F=[K:F]^{-1}\operatorname{Tr}_{K/F}(\alpha u\bar u).
\]
In particular \(q_\alpha(uz)=[F:\mathbb Q]^{-1}\operatorname{Tr}_{F/\mathbb Q}(w_Fz\bar z)\) and \(\ell(uz)=[F:\mathbb Q]^{-1}\operatorname{Tr}_{F/\mathbb Q}(w_Fz)\); \(\bar z=z\) in a real fixed field. For \(v\in K^\times\), passing to \((vI,\alpha/(v\bar v),vu)\) conjugates every tested operator by multiplication by \(v\). In the canonical metric \(\alpha=1\) a norm-one \(v\) keeps the metric unchanged.

## A growing unique endpoint in the transverse spectrum

Write \(K_b=\mathbb Q(\zeta_{2b})\), \(R_b=\mathbb Z[\zeta_{2b}]\). Take dyadic \(b\ge16\) tending to infinity with \(4b\mid n\) and \(b=O(\log^2 n)\). Choose a canonical unitary ideal \(A\bar A=R_b\) of nontrivial class in \((1-\mathrm{conj})\mathrm{Cl}(K_b)\) and squared minimum \(E\ge c_0b\). Such classes exist for an absolute \(c_0>0\) and have polynomial-size presentations. They have odd order and \(E\le b\). The coefficient trace product makes \(A\) integral and self-dual. Its lattice is odd since \(A\) has valuation zero at the unique dyadic prime, so its completion there contains a vector of odd norm. [Unitary class minimum and input size](../../IDEAL_CLASS_MINIMUM.md) · [Near-uniform class sampler and odd class order](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Choose \(c\in A\) of polynomial numerical norm with a unique maximum \(s=\langle c,z\rangle\) on the lower first shell. All choices for this construction can be paid on the lower input. For example, compute one lower first by exact rank-\(b\) SVP; its \(b\) independent rotations, each of length \(\sqrt E\), give an injective integral dual frame because \(A=A^\#\). One may use any independent frame of polynomial numerical length instead. The array in this frame has coordinates in \([-b,b]\). Take independent weights in \([1,12b(2b+1)]\) and sum the corresponding frame vectors to obtain \(c\). In each variable the maximum score has at most \(2b\) competing-slope breakpoints after fixing the other weights. Distinct maximizing arrays differ in some coordinate. A union bound gives a constant success probability, and a complete lower shell enumerated modulo \(3A\) verifies uniqueness on each trial. By antipodal symmetry \(s\) is a positive integer. This constructs \(c\) as an exposing covector without using a chosen winning word as a component of the upper normal. The algorithm on the upper input never receives the lower frame, \(z\) or \(s\). [Integral-score isolation](FIRST_SHELL_CHARACTERS_FROM_ONE_AFFINE_THETA_PREFIX.md)

Let \(G_0=\operatorname{poly}(b)\) be a computable threshold above which every integer is a represented grade of \(A\), with a polynomial-numerical, expected constructive algorithm. To apply the wide-shell theorem, the independent rotations supply a true short basis by successively saturating their prefixes. The length of the new orthogonal generator in each rank-one quotient is at most \(\sqrt E\); size reduction against preceding Gram–Schmidt directions gives squared basis lengths at most \(E(1+(b-1)/4)\). HNF and rational projections use polynomial written bits. [Exact sampling on wide unimodular shells](EXACT_UNIFORM_SAMPLING_ON_WIDE_UNIMODULAR_SHELLS.md)

Put \(A_0=q(c)\ge1\), \(k_0=\lceil16b(G_0+A_0+1)\rceil\). Find a prime \(p\equiv3\bmod4\) greater than \(G_0+(2k_0^2+2k_0+1)A_0\). The fixed-progression prime number theorem bounds the first such prime polynomially in \(b\), including rejected numerical trials. Choose the greatest \(k\) with \((2k^2+2k+1)A_0\le p-G_0\), and construct \(w\in A\) of grade
\[
       R=p-(2k^2+2k+1)A_0,\qquad G_0\le R<G_0+4(k+1)A_0 .
\]
Then \(k\ge k_0\) and \(ER<(k+1)^2\). Indeed \(EG_0\le(k+1)^2/16\) and \(4E(k+1)A_0\le(k+1)^2/4\). With \(\eta=\zeta_{8b}\) in \(K_{4b}\subset K_n\), take
\[
       I_0=A R_n,\qquad u_0=k c+\eta(k+1)c+\eta^2w,\qquad
       (I,u)=(v I_0,v u_0),\quad v\bar v=1 .                             \tag{2}
\]
The powers \(1,\zeta_{2n},\ldots,\zeta_{2n}^{n/b-1}\) form pairwise orthogonal copies of \(A\) in \(I_0\). This follows from normalized coefficient trace or from disjoint coefficient supports in the power basis. The three displayed terms occupy distinct packets, so \(q(u)=p\). Every shortest word is a first of exactly one packet. The maxima on the first two occupied packets are \(ks,(k+1)s\). On the third every absolute score is at most \(\sqrt{ER}<k+1\); on every other packet it is zero. Therefore \(s_*=(k+1)s\) is the unique global oriented maximum on the actual upper first shell, attained at \(v\eta z\).

For \(k\ge3\), \((k+1)^2/(2k^2+2k+1)\le2/3\). Since \(s^2\le A_0E\),
\[
       E-s_*^2/p\ge E/3,\qquad 0<s_*<p.
\]
The last inequality uses \(E<p\). Thus the nonsquare-numerator coefficient at \(p^2E-ps_*^2\) on \(pI+\mathbb Zu\) is exactly \(2\bmod4\), with transverse squared distance tending to infinity. In the low-grade guarded hyperplane, at \(b_{\rm score}=s_*\) and original grade \(E+1\), the raw coefficient differs from the zero-reading baseline by \(2\bmod4\). Every multiplier \(z\ge2\) there requests a source grade below \(E\) at a positive score. The zero-reading baseline itself is also priced.

Every \(\sigma\) fixing \(K_{4b}\) preserves \(I_0\), fixes \(u_0\), and preserves the coefficient metric. Equation (1) detects its transported action, including when a long written mask hides the lower presentation. Thus \(d\le4b\). Exact SVP in the acquired \(L_+\) recovers a physical first at cost \(2^{O(b)}\operatorname{poly}(n,\beta)\). Enumerate its own first shell to identify the largest score: uniqueness makes the original maximizing word fixed, so that maximum and its actual word are recovered. This requires no supplied lower chart or first upper word. The same bound, plus the cost of acquiring the normal if only its line is given, computes every individual guarded coefficient through \(E+1\). The canonical normalized minimum is still \(E=\Theta(b)\); in particular it may grow as \(\Theta(\log^2 n)\). Nonprincipality persists because the norm of the extended ideal class back to \(K_b\) is \([A]^{n/b}\), and \(n/b\) is a power of two. Multiplying by \(v\) is an isometry and changes no ideal class. Earlier packet solvers also apply when their decomposition is acquired. The stabilizer test provides a direct computation of a positive transverse coefficient in the written marked chart, with no all-class stabilizer or unique-endpoint assumption outside this family.

For a small numerical check take \(n=32,b=4,A=R_4,c=1,k=4,w=1+\zeta_8\) in (2), with \(v=1\). This check uses the displayed normal directly. Its coefficients at exponents \(0,2,4,12\) are \(4,5,1,1\) and its squared norm is \(43\). Of the 64 signed first words precisely \(X^2\) has score five. The perpendicular distance is \(18/43\), and the line-lattice grade is \(43\cdot18=774\). This verifies the residual and the sign of the nonsquare numerator on the concrete cubic example.

The subgroup test also has an exact limitation visible on the input. If the ordinary automorphism group consists only of scalar roots of unity, the stabilizer of every nonzero written normal is the identity. In that case the trivial-character section is the full original lattice. [Ordinary isometries of canonical ideals](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md)

There is a numerical nonprincipal check beyond the closed-unit radius. In degree \(b=256\), put \(\xi=\zeta_{512}\), \(P=(67073,\xi-36301)\), \(A=P/\bar P\). The established enumeration gives the 512 rotations of \(z=1+\xi^{71}+\xi^{175}\) as the complete lower first shell at \(E=3\). In \(n=2048\) use the three distinct packets \(4z,5z,w=z-\xi^{71}z\) as in (2). We have \(q(w)=4\) and \(p=(16+25)3+4=127\). Enumerating the 512 signed rotations in each of the three occupied packets gives maxima \(12,15,2\) with respective multiplicities \(1,1,2\). The five other packets give zero. Thus precisely one of the 4096 firsts has score \(15\), the transverse cost is \(156/127>1\), and the raw coefficient at grade \(127\cdot156=19812\) on \(127I+\mathbb Zu\) is \(2\bmod4\). This finite example uses an explicit known lower first to simplify the normal. The isolating construction above gives the growing family. [Underlying ideal, complete lower shell and executable check](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

## Which symmetries survive projection

The unary canonical scale above has a matching upper bound for this test. Each element of \(H_0\) fixes \([I]\), by (1). For an ordinary unitary class, the equivariant unitary reference ideal descends to the field fixed by its Galois stabilizer, with a norm-one isometry to the written ideal. Intersecting that stabilizer with \(\langle\sigma_5\rangle\) gives a standard cyclotomic subfield of degree \(b'\le2[K^{\operatorname{Stab}([I])}:\mathbb Q]\le2d\). Its orthogonal unitary packets have minimum at most \(b'\) by the cube bound. Thus \(\mu(I)\le2d\). In degree at least eight, outside a fraction \(n^{-n/8}\exp(O(n))\) of canonical classes the full ordinary automorphism group is precisely the signed rotations. Every nonzero \(u\) there has trivial ordinary point stabilizer. [Equivariant reference and standard packets](A_SHARED_CLASS_TABLE_FOR_GLOBAL_PHASE_FRAMES.md) · [Class proportion and full ordinary isometry group](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md)

In fact the unmarked transverse lattice gives the same obstruction at every prime normal on those classes. More generally, if \(X\) is integral unimodular and \(u\in X\) is primitive of norm \(m>2\), put \(T=X\cap u^\perp\). The overlattice \(X\) of \(T\perp\mathbb Zu\) is the graph of an anti-isometry between the cyclic order-\(m\) discriminants: the pairing with \(u\) is onto \(\mathbb Z\), and its reduction modulo \(m\) identifies the \(m\) gluing classes. The action of \(O(T)\) on its discriminant lies in the group of residues \(a^2=1\bmod m\). Its kernel extends across the graph by the identity on \(u\). If \(m\) is an odd prime power, every discriminant action is a sign, so every isometry extends uniquely across the graph by that sign on \(u\). Restriction identifies \(O(T)=O(T^\#)\) with the full ordinary stabilizer of the line \(\mathbb Qu\) in \(O(X)\). In the rigid classes above this gives only \(\{\pm1\}\). For a prime \(p\equiv3\bmod4\), the only pair of squared norm \(1/p\) in \(X+\mathbb Zu/p\) is its shortest axial pair, as a perpendicular numerator 1 would require a square congruent to \(-1\bmod p\). The orthogonal direct sum therefore has exactly four ordinary isometries. For general \(m>2\) on the rigid classes the action on the discriminant is injective; its order is at most \(2^{\omega(m)+1}\) by the elementary prime-power solutions of \(a^2=1\bmod m\). These statements apply uniformly when the primitive normal depends on the written input. They bound parity computations based on such isometries and leave open other uses of the original Gram.

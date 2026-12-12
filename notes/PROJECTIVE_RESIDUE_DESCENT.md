# Recovering a minimum line from projective residue lists

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\) a power of two. Let \(L\) be a rank-\(r\) projective \(R\)-lattice with positive integral quadratic form \(q\), invariant under multiplication by \(\zeta=\zeta_{2n}\). Write
\[
             \mu=\min_{0\ne x\in L}q(x),\qquad D=rn.
\]
The input may be an arbitrary integer basis, its Gram matrix, and the integral scalar-action matrix. No free module basis, Galois symmetry of \(L\), or bound on the coefficient height of a minimum is assumed.

Take a split odd prime \(p\equiv1\pmod{2n}\), a specified primitive root \(\omega\) of order \(2n\), and the root set \(\Omega=\{\omega^{2j+1}:0\le j<n\}\). Put \(\mathfrak p_\rho=(p,\zeta-\rho)\). The residue \(L/\mathfrak p_\rho L\) is an \(r\)-dimensional vector space over \(\mathbb F_p\). All residue maps below refer to these module quotients.

The main operation uses a twisted double and the released canonical-filtration algorithm to recover a field line containing a global minimum. The line is then intersected with the diagonal. A list-agreement condition supplies a paid finite search containing a successful operation.

## The twisted double and its local lines

Choose \(\sigma=\sigma_a\in\operatorname{Gal}(K/\mathbb Q)\), with \(\sigma(\zeta)=\zeta^a\), and give
\[
 \mathcal L=L\oplus L,\qquad q_{\mathcal L}(u,v)=q(u)+q(v)
\]
the action
\[
       b\cdot(u,v)=(bu,\sigma^{-1}(b)v).
 \tag{1}
\]
This is a rank-\(2r\) module lattice over the original \(R\). If \(J\) is the original scalar matrix, the new scalar matrix is
\(\operatorname{diag}(J,J^{a^{-1}\bmod 2n})\). Both components are isometries, and the nonzero minimum of \(\mathcal L\) is \(\mu\).

The quotient of this twisted module at \(\mathfrak p_\rho\) is
\[
 \mathcal L/\mathfrak p_\rho\mathcal L
 \simeq
 L/\mathfrak p_\rho L\ \oplus\
 L/\mathfrak p_{\rho^a}L.
 \tag{2}
\]
Indeed the second scalar is \(\zeta^{a^{-1}}\), whose evaluation at \(\rho^a\) is \(\rho\). Formula (2) fixes the root convention; using the contravariant action on prime ideals reverses the corresponding notation for \(\sigma\).

Select \(t\) distinct roots \(\rho\), and supply a nonzero one-dimensional \(\mathbb F_p\)-subspace \(\ell_\rho\) in each quotient (2). Let \(M\subseteq\mathcal L\) be their simultaneous preimage. Chinese remaindering gives the exact index
\[
                    [\mathcal L:M]=p^{(2r-1)t}.
 \tag{3}
\]
Integer kernels, HNF and finite-field linear algebra construct \(M\), its inherited metric and its scalar action in polynomial bit cost. The index is not enumerated.

Suppose that for one original global minimum \(f\), all supplied lines contain the reductions of
\[
                            s_f=(f,f).
 \tag{4}
\]
The scalar multiple used to specify each local line is irrelevant. Thus \(s_f\in M\), with energy \(2\mu\).

## Isolation by the first canonical term

For an integer lattice \(A\) of dimension \(d_A\), write
\(\nu(A)=\operatorname{covol}(A)^{1/d_A}\) for its normalized determinant in length units.

**Theorem.** If
\[
                          p^t>(4rn)^n,
 \tag{5}
\]
the first nonzero canonical-filtration term of \(M\) has \(K\)-rank one, and its \(K\)-span is the twisted line \(K s_f\).

Here is the saturation and index proof. Let \(N\subseteq M\) be any \(R\)-submodule of rank \(h\ge2\), and let
\[
                     \overline N=\mathcal L\cap KN.
 \]
The quotient \(\mathcal L/\overline N\) is torsion-free and hence projective over the Dedekind ring \(R\). Reduction of \(\overline N\) at each selected prime therefore injects into the ambient quotient, with dimension \(h\). The allowed local line has dimension one, so
\[
                      [\overline N:N]\ge p^{t(h-1)}.
 \tag{6}
\]
The bound includes all selected primes simultaneously, by their coprimality. Minkowski's theorem in the \(hn\)-dimensional lattice \(\overline N\), together with \(\overline N\subseteq\mathcal L\), gives
\[
 \nu(\overline N)^2\ge\frac{\mu}{hn},\qquad
 \nu(N)^2
 \ge\frac{\mu}{hn}\,
             p^{\,2t(h-1)/(hn)}.
 \tag{7}
\]
Since \(2\le h\le2r\), (5) makes the last expression strictly greater than \(2\mu\).

On the other hand, the \(n\) scalar rotations of \(s_f\) have squared length \(2\mu\). Hadamard's inequality gives
\[
                         \nu(Rs_f)\le\sqrt{2\mu}.
 \tag{8}
\]
The first canonical slope is at most this value. Uniqueness of the canonical filtration makes each term invariant under the twisted scalar isometry; its rational span is therefore a \(K\)-subspace. Equation (7) rules out rank at least two, so the first term \(A\) has \(K\)-rank one and \(\nu(A)\le\sqrt{2\mu}\).

If \(A\) and \(s_f\) were \(K\)-independent, their sum would have rank two. Its covolume is the product of the covolume of \(A\) and that of the projected signal orbit. Projection cannot increase the \(n\) signal lengths, so
\[
                  \operatorname{covol}(A+Rs_f)\le(2\mu)^n.
 \]
This contradicts (7) in rank two. Hence \(KA=Ks_f\). Saturation of a canonical term in \(M\) also gives \(s_f\in A\), although equality of the field spans already suffices for recovery.

No value of \(\mu\) is supplied to this operation. Condition (5) depends only on \(n,r,p,t\). The first written canonical term is computed by the [released canonical-filtration theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean), at quasipolynomial cost in \(n\) for fixed \(r\), polynomial in input bit length.

### A sharper exact test at rank one

If the original \(r=1\), the doubled module has rank two, and (3) reduces to
\[
                    \operatorname{covol}(M)
                       =p^t\operatorname{covol}(L)^2.
 \]
For a supplied upper bound \(B\ge\mu\), the exact sufficient test
\[
                 p^t\operatorname{covol}(L)^2>(2B)^n
 \tag{9}
\]
can replace (5). The full module then has normalized determinant greater than \(\sqrt{2B}\), whereas the signal has the bound (8). The first term is proper and therefore has rank one. If it were independent of the signal, adjoining the signal as above would give a full-rank sublattice of \(M\) with smaller covolume than \(M\), which is impossible. In an integral input basis, (9) is the integer comparison
\[
                           p^t\det G_L>(2B)^n.
\]

## Diagonal recovery and the leaf cost

Let \(F=\operatorname{Fix}(\sigma)\), of degree
\[
                         d_F=\frac n{\operatorname{ord}(\sigma)}.
 \]
The twisted line of the signal consists of
\[
               \{(bf,\sigma^{-1}(b)f):b\in K\}.
\]
Its intersection with the diagonal is exactly
\[
                         \{(x,x):x\in Ff\}.
 \tag{10}
\]
Compute the twisted \(K\)-span of the returned first term by its \(n\) scalar rotations, then intersect with the diagonal by rational linear algebra. Saturating the resulting first-coordinate subspace inside the original \(L\) gives \(L_F=L\cap Ff\). It contains an original minimum, so exact SVP in this \(d_F\)-dimensional lattice returns an original global minimum.

Wrong guesses are handled too. Skip a first term whose \(K\)-rank is not one. For a returned rank-one line generated by \((u,v)\), diagonal points satisfy
\[
                         bu=\sigma^{-1}(b)v.
 \]
Its solution space is either zero or one \(F\)-line: dividing any two nonzero solutions gives an element fixed by \(\sigma\). Thus a nonzero diagonal intersection on any branch has integer dimension \(d_F\), not an uncontrolled rank. Solve every such leaf exactly and retain the best verified original nonzero word.

An exact leaf costs \(2^{O(d_F)}\operatorname{poly}(S')\) by [Micciancio and Voulgaris](https://epubs.siam.org/doi/10.1137/100811970). Exact LLL and enumeration also give the weaker \(2^{O(d_F^2)}\operatorname{poly}(S')\), which suffices when \(d_F\) is polylogarithmic. Arbitrary rational Gram matrices are handled by exact Gram arithmetic. HNF, the sieve index and the written-filtration output give \(S'=\operatorname{QP}_r(n)\operatorname{poly}(S)\); the one-jump algorithm ends at this leaf and incurs no repeated height exponent.

The fixed field \(F\) need not itself be a power-of-two cyclotomic field. This causes no issue for the ordinary integer leaf solver. To recurse using the released cyclotomic-module tools, restrict \(\sigma\) to the cyclic subgroup fixing \(i\); then its fixed field is a canonical cyclotomic subfield. Recursive agreement conditions must be checked separately rather than assumed to persist.

## An unknown common scale and rootwise list agreement

Supply lists
\[
             \mathcal A_\rho\subseteq L/\mathfrak p_\rho L,
             \qquad |\mathcal A_\rho|\le\ell .
 \]
Suppose that for some global minimum \(f\) and one unknown \(c\in\mathbb F_p^\times\), the set
\[
 S_f=\{\rho\in\Omega:
              0\ne c(f\bmod\mathfrak p_\rho L)
                    \in\mathcal A_\rho\}
 \]
has size at least \(s\). Different roots may use entries supplied by different predictors. No single predictor or bounded-height feature combination must account for all the matches, but the nonzero multiplier \(c\) is common.

Choose the least integer \(t\) satisfying (5). Assume
\[
                         s\ge8,\qquad s^2\ge2nt.
 \tag{11}
\]
Enumerate Galois elements of order \(>s/8\), subsets of \(t\) distinct first roots, and two list entries for each pair \((\rho,\rho^a)\). A pair not both zero defines the local projective line used above.

There is a successful choice. For counting, fix any \(s\)-element subset \(S\subseteq S_f\). The Galois group acts regularly on \(\Omega\), so
\[
 \sum_\sigma |S\cap\sigma^{-1}S|=s^2.
 \]
In \(\operatorname{Gal}(K/\mathbb Q)\simeq C_2\times C_{n/2}\), at most \(s/4\) elements have order at most \(s/8\). Removing them discards at most \(s^2/4\) overlap mass. Some retained element therefore has at least \(s^2/(2n)\ge t\) paired good roots. The correct list entries define lines containing (4), because the same scalar \(c\) multiplies both components. Their fixed field has degree
\[
                                d_F<8n/s.
 \]
For \(n\le2\), use a direct fixed-dimensional leaf; the counting statement above is for \(n\ge4\).

The complete number of guessed sieves is at most
\[
                        n\binom nt\ell^{2t}.
 \tag{12}
\]
Each sieve uses one rank-\(2r\) filtration and at most one exact leaf. All original congruences and energies are retained throughout. The local index contributes \(O(rt\log p)\) bits, not a factor polynomial in the numerical value of that index. Thus the total bound is
\[
 n\binom nt\ell^{2t}\,
        2^{O(n/s)}\operatorname{QP}_r(n)
        \operatorname{poly}(S,\log(1/\delta)),
 \tag{13}
\]
for success probability at least \(1-\delta\). Repeating the pass suffices: one fixed successful guessed sieve has a correct filtration with probability at least one half, and other branches only contribute verified original words. No normalization or postselection probability is omitted.

For native \(2^{n/4}\le p<2^{n/4+1}\), \(t=O_r(\log n)\). Hence (13) is quasipolynomial when \(r\) is fixed, \(\ell=2^{\operatorname{polylog}n}\), and \(s\ge n/\operatorname{polylog}n\). At rank one, a known bound \(B\ge\mu\) may instead certify a smaller \(t\) by (9); the same counting argument applies with that \(t\). The \(\ell\)-dependence in (12) is explicit; treating a menu of unrestricted size polynomial in coefficient bit height as free would not preserve a polynomial-in-height bound.

There is also a canonical-field version of the overlap argument. Apply it to the same \(s\)-element set \(S\). In the subgroup \(\operatorname{Gal}(K/\mathbb Q(i))\), the two root orbits give overlap sum at least \(s^2/2\). Removing orders at most \(s/8\) discards at most \(s^2/8\); averaging over at most \(n/2\) elements still supplies at least \(s^2/(2n)\) hits. Thus (11) permits the same degree bound with a canonical cyclotomic fixed field.

## Absolute residues: a direct approximate-CVP alternative

If absolute values of \(f\) are known at selected roots, an unknown-scale construction is unnecessary. This alternative works at arbitrary module rank without a semistability assumption.

Let \(\mathfrak a\) be any integral ideal and \(x\in\mathfrak aL\setminus\{0\}\). The saturated rank-one module \(J=L\cap Kx\) has projective quotient in \(L\), so
\[
                 (\mathfrak aL)\cap Kx=\mathfrak aJ.
 \]
On a rank-one cyclotomic module, the norm/trace AM–GM bound gives
\[
                  q(x)\ge N(\mathfrak a)^{2/n}\nu(J)^2.
 \]
For example, writing \(J\) as a fractional ideal with metric
\(q(z)=\operatorname{Tr}(\alpha z\bar z)/n\), its normalized determinant squared is
\((N\alpha\cdot N(J)^2)^{1/n}\), and \(x\in\mathfrak aJ\) gives the inequality by ideal norm divisibility. Minkowski inside the \(n\)-dimensional \(J\) gives
\[
 \mu(L)\le\mu(J)\le n\nu(J)^2,\qquad
 \boxed{\quad
 \lambda_1(\mathfrak aL)^2
       \ge \frac{N(\mathfrak a)^{2/n}}n\,\mu(L).
 \quad}
 \tag{14}
\]

Take \(\mathfrak a=\prod_{j=1}^u\mathfrak p_{\rho_j}\), so \(N(\mathfrak a)=p^u\). The [released Theorem B(c)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean) has norm approximation factor
\[
 C_D=\sqrt{1+4\Phi_D^2},\qquad
             \Phi_D=(\sqrt D+7)^2/(2\pi),\qquad C_D<23D.
 \]
If
\[
                         p^{u/n}>(C_D+1)\sqrt n,
 \tag{15}
\]
every coset of \(\mathfrak aL\) containing a global minimum \(f\) is exactly decoded by one successful approximate-CVP call. Choose a representative \(a\) of that coset and call the algorithm on \(\mathfrak aL\) at target \(-a\). Every other residual \(g\ne f\) has
\[
 \|g\|\ge\lambda_1(\mathfrak aL)-\|f\|
                            >C_D\|f\|,
 \]
so approximation forces the output residual to be \(f\).

Relative residue maps and the affine representative are computed by CRT and HNF. At the native ideal \(I_\omega\), the ordinary value \(f(\omega)=0\) does not reveal a residue in \(I_\omega/\mathfrak p_\omega I_\omega\); use other roots, or explicitly normalize this module quotient. At rank \(r\), one selected root requires its full \(r\)-dimensional quotient value.

On native primes, (15) needs only \(u=O_r(\log n)\) roots. If some minimum agrees absolutely with supplied lists at that many roots, enumerate their subsets and values and apply this decoder, at cost
\[
                   \binom nu\ell^u
                         \operatorname{QP}_r(n)\operatorname{poly}(S).
 \tag{16}
\]
An unknown common field scalar cannot be dropped from this argument; it is precisely what the twisted projective construction avoids enumerating.

## Connection to artificial conductor cuts

For a generator of \(\operatorname{Gal}(K/\mathbb Q(i))\), the diagonal leaf has ordinary dimension two. Polynomial-size menus of pair lines can therefore be searched at quasipolynomial total cost on the native prime scale if they contain the correct line at \(t=O_r(\log n)\) distinct roots for this automorphism. The scalar may differ from pair to pair. A run of \(t+1\) correct nonzero value predictions with one common scale on a sufficiently long orbit is one way to supply \(t\) such transitions.

One input-only menu comes from retaining the original lattice words returned by integral conductor splits, reducing them in each intrinsic quotient, and trying pairs of entries from the endpoint lists. This charges the split computations and permits different words at the two endpoints. A failed split certificate alone supplies no guarantee on the number of correct transitions. A correct branch keeps the diagonal copy of a minimum; choosing a wrong branch may discard it. This is the remaining coverage issue in applying the construction after a failed tower edge. [Original artificial comparisons and degree-64 replay](ARTIFICIAL_SYMMETRY_CUTS.md)

For denser agreement, a deterministic classical algorithm treats all the positions simultaneously by constructing and factoring short interpolation polynomials. Its fixed-rank theorem gives polynomial bit cost with constant-size lists at a decreasing agreement fraction. [Dense projective pricing](DENSE_PROJECTIVE_PRICING.md)

In the degree-eight ideal \((257,\zeta-2)\), a planted local line at a larger auxiliary split prime gives the diagonal lattice \((2-\zeta)\mathbb Z[i]\), whose squared minimum is five. A second local line has no vector within the signal bound. The replay checks the twisted scalar action and both intersections exactly. It uses exhaustive short-vector enumeration in this small dimension in place of the canonical filtration. A companion replay tests two consecutive conductor halvings at ring ranks one and two with planted residue data. [Twisted module replay](../code/experiments/twisted_price_replay.gp) · [Conductor halving replay](../code/experiments/projective_residue_descent.py)

## Transition scales constant on an orbit

Let \(n\ge4\), let \(\sigma\) generate \(\operatorname{Gal}(K/\mathbb Q(i))\), and take \(\tau=\sigma^j\) of order \(h\), with \(E=\operatorname{Fix}(\tau)\). Write \(\tau\rho\) for the root at which evaluation of \(f\) gives \((\tau f)(\rho)\). First consider a nonzero scalar signal \(f\in R\). At each root supply at most \(\ell\) projective guesses \([a_\rho:b_\rho]\). A correct guess is proportional to
\[
                [d_\rho(\sigma f)(\rho):f(\rho)],
              \qquad d_\rho\in\mathbb F_p^\times .
\]
The multiplier acts on the first entry. It may differ between \(\tau\)-orbits. Assume \(t\) distinct roots have correct guesses both at \(\rho\) and at \(\tau\rho\), with \(d_{\tau\rho}=d_\rho\). A site where both signal entries vanish can use any supplied guess.

For each guessed pair of entries, impose the local line
\[
 [a_{\tau\rho} b_\rho:b_{\tau\rho} a_\rho]
 \quad\text{on the ordinary module }R^2 .
\]
At a correct crossing this contains the reduction of \((A,B)=((\tau\sigma f)f,(\tau f)(\sigma f))\), because the two distortion factors cancel. If either signal pair vanishes, then \(A=B=0\) at that root. If the displayed products of the guessed entries are both zero, impose any fixed line there. On a correct crossing with that outcome the signal again reduces to zero. This preserves one independent congruence per selected prime without dividing by a residue.

Let \(q_0\) denote coefficient squared length. The preimage in \(R^2\) has covolume \(p^t\). Its first canonical term spans \(K(A,B)\) whenever
\[
                         p^t>\bigl(q_0(A)+q_0(B)\bigr)^n .
\]
Indeed the \(n\) rotations of the signal give normalized determinant at most \(\sqrt{q_0(A)+q_0(B)}\). The first term is proper by the strict covolume test and has field rank one. If independent of the signal, adjoining its rotations would give a full-rank sublattice of covolume less than \(p^t\), as in (9). With \(q_0(f)\le U\), Parseval and \(\max_\nu|\nu f|^2\le nU\) give \(q_0(A)+q_0(B)\le2nU^2\). Thus \(p\ge2^{n/4}\) and \(U=\operatorname{poly}(n)\) need only \(t=O(\log n)\).

Read \(w=A/B\) from the field line, skipping candidates with a zero entry. For the correct line \(v=\tau f/f\) satisfies \(\sigma v=wv\). Solve this equation by rational linear algebra. If it has a nonzero solution \(v_0\), all solutions are \(a v_0\) with \(a\in\mathbb Q(i)\). The product \(N_\tau(v)=\prod_{k=0}^{h-1}\tau^k(v)=1\) forces \(a^h=1/N_\tau(v_0)\). Discard a right side outside \(\mathbb Q(i)\) and factor over \(\mathbb Q(i)\) otherwise. Any two nonzero roots differ by a Gaussian root of unity, so there are at most four. For each root solve \(\tau x=a v_0 x\). Its nonzero solutions form one \(E\)-line. Intersect each line with the original lattice and minimize the original metric there. One of these leaves contains \(f\) under the agreement hypothesis.

For fixed \(\tau\) this uses at most \(H_t=\binom nt\ell^{2t}\) rank-two filtrations and \(4H_t\) leaves of integer dimension at most \(n/h\). Trying all powers of \(\sigma\) adds at most \(n/2\) choices. Local constraints have \(O(t\log p)\) index bits. Each norm uses at most \(n\) conjugates, and rational linear systems and number-field factorization have polynomial bit cost in their written inputs. The total for fixed \(\tau\) is \(H_t\,2^{O(n/h)}\operatorname{QP}(n)\operatorname{poly}(S,\log(1/\delta))\), with amplification on a successful branch as in (13).

**Arbitrary invariant metrics and fixed module rank.** Apply the construction to integral scalar coordinates \(f_i=\chi_i(x)\) of a minimum \(x\). In the metric dual \(L^*\), every rational quotient has normalized determinant at most \(\sqrt{D/\mu}\) by Minkowski on its dual sublattice of \(L\). Theorem B(b) thus supplies a spanning list from which to select \(r\) field-independent \(\phi_i\) with \(\sqrt\mu\|\phi_i\|\le16D^{3/2}\). The integral equivariant maps \(\chi_i(x)=\sum_{k=0}^{n-1}\langle J^kx,\phi_i\rangle\zeta^{-k}\) form field coordinates. Every embedding of \(f_i\) has modulus at most \(H=16nD^2\). The sufficient test \(p^t>(2H^4)^n\) is independent of the Gram height. [Dual frame interface](TOTAL_COOLING_BOUND.md#2-a-coherent-warm-gaussian-with-polynomial-width-relative-to-b) · [Coordinate construction and local reductions](DENSE_PROJECTIVE_PRICING.md#short-integral-coordinates-in-the-supplied-metric)

For each nonzero \(f_i\), the required data are guesses for its **distorted transition** with \(t\) correct crossings for that coordinate. Positions and distortions may differ between coordinates. For example, full projective guesses for the pair of module residues with the first block distorted induce such coordinate guesses by the two local reductions of \(\chi_i\). A projected zero pair can be replaced by a fixed entry as above. Include the separate possibility \(f_i=0\). Intersect the coordinate restrictions with \(L\) by rational kernels and HNF. Injectivity bounds the leaf dimension by \(rn/h\), even on wrong branches. There are at most \((1+4H_t)^r\) combinations. Amplifying the dual-frame call and the \(r\) relevant filtrations to total failure probability \(\delta\) suffices. For fixed \(r\), \(p\ge2^{n/4}\), \(\log\ell=\operatorname{polylog}n\), and \(n/h=\operatorname{polylog}n\), this gives quasipolynomial time, polynomial in the metric encoding length. The bound charges the transition search once its lists are available. A predictor computed separately must supply the stated crossing agreement at its own cost.

**A neighborhood from one known anchor.** For rank one take a known nonzero integral anchor \(g\) and the single predictions \([(\sigma g)(\rho):g(\rho)]\). The exact mixed ratio for \(g\) is already known in \(K\). Write \(A_g,B_g\) for the two products above with \(g\) in place of \(f\). If \(t\) crossings agree as above, then \(A B_g-B A_g\) vanishes at those primes, also when a local product pair is zero. One may omit sites with a zero anchor denominator when forming the predictions. A nonzero integral element bounded by \(H_g\ge1\) at every embedding has at most \(n\log H_g/\log p\) distinct zero sites, so exclusions from a fixed number of its conjugates cost at most that many per conjugate. With embedding bounds \(H_f,H_g\), the strict test \(p^t>(2H_f^2H_g^2)^n\) forces the difference to vanish in \(K\). In particular \(H_f=\sqrt{nU}\), \(H_g=\sqrt{nq_0(g)}\) suffice in the coefficient model.

Consequently \(\tau(f/g)/(f/g)\in\mathbb Q(i)\) and its \(h\)-th power is one. Optimize the at most four spaces \(g\{y:\tau y=\epsilon y\}\), \(\epsilon\in\{1,-1,i,-i\}\) with \(\epsilon^h=1\), directly in the original lattice. In fact all are scalar-root rotations of \(gE\). If \(\tau(\zeta)=\zeta^a\), the map \(u\mapsto\tau u/u\) on the \(2n\)-th roots has image of order \(2n/\gcd(a-1,2n)=h\), since \(a\in\langle5\rangle\). Thus one exact leaf \(L\cap gE\) has the same minimum as their union. This is an input-only computation for a specified anchor, with no sieve or search for matching positions. Its optimum is global whenever the neighborhood contains a global minimum; the calculation also works without that coverage promise.

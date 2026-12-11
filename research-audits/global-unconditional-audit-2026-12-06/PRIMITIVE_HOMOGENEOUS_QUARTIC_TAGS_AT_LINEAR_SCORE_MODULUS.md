# Primitive homogeneous quartic tags at a linear score modulus

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. An acquired integral local frame and an independent bounded score frame give one homogeneous quartic tag whose residues at modulus at most \(64Q\) have a complete polynomial-time original inverse on the primitive domain. This domain contains every original first. The result prices arbitrary written affine tag planes and an old-query covariance terminal on that domain; it does not supply a low-dimensional first-bearing plane or a bounded refinement sequence.

## 1. The source, the score certificate, and the statement

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and let \(L\) be a homogeneous full-span marked \(R\)-lattice of native rank \(r\ge1\). Its written ordinary coordinates are \(x\in\mathbb Z^d\), where \(d=rn\), with positive rational invariant squared norm
\[
                         q(x)=x^{\mathsf T}Gx.
\tag{1}
\]
The mark is multiplication by \(\zeta_{2n}\), an integral isometry. All source membership and objective tests use these original coordinates and this exact \(G\).

Acquire a nonzero incumbent of energy \(U_0>0\), a nonsingular integral square score matrix \(S\), and an integer \(Q\ge1\), with certified row bounds
\[
                  U_0s_jG^{-1}s_j^{\mathsf T}\le Q^2
                   \qquad(1\le j\le d).
\tag{2}
\]
Check integrality and nonsingularity of \(S\), the actual incumbent, and every rational inequality (2). Cauchy--Schwarz then proves deterministically that
\[
                    \|Sx\|_\infty\le Q\qquad(q(x)\le U_0).
\tag{3}
\]
No odd-determinant condition is imposed on \(S\).

The established square-frame construction in [Tight orbit readings](../../TIGHT_ORBIT_READINGS.md) supplies this data with \(Q=O_r(d^4)\) using its simple deterministic rounding schedule and approximation factor \(\Phi_d=O_r(d)\). Its source independent-vector calls and confidence are charged. At fixed native rank their developed clock is \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\), with the inherited confidence amplification. A separately supplied certified square score frame can instead be used directly. Nothing below requires the scores themselves to be equivariant: the independent local frame will supply equivariance.

Put \(\mathrm i=\zeta_{2n}^{n/2}\), and define the primitive source domain
\[
                   L_{\rm prim}=L\setminus(1+\mathrm i)L.
\tag{4}
\]
This excludes zero. Every original first belongs to (4), as proved below. Fix any queried cap \(0\le U\le U_0\). A negative queried cap is immediately empty.

**Theorem.** There is an input-computable homogeneous quartic tag \(F:L\to R'\), where \(R'\) is a dyadic cyclotomic ring of degree \(M<2rn\), and a power of two
\[
 a=\min\{j\ge1:2^j>2Q\},\qquad
              q_{\rm tag}=2^{a+4}\le64Q,
\tag{5}
\]
with the following properties. The tag is constant on original signed root orbits. Every proposed tag residue modulo \(q_{\rm tag}R'\) has a complete deterministic original inverse on \(L_{\rm prim}\cap\{q\le U\}\), with at most \((2M)^3\) candidates before exact filtering and a fixed polynomial bit clock. Every written rational affine tag plane of ordinary dimension \(b\) has complete readout in
\[
             q_{\rm tag}^{\,b}\operatorname{poly}(d,M,\beta,\log Q)
                   =(2Q)^{O(b)}\operatorname{poly}(d,M,\beta).
\tag{6}
\]
Here \(\beta\) includes all written source, frame, cap, and plane heights. The polynomial exponent on \(\beta\) is independent of \(r,b\). Growing-rank source preparation retains its own stated rank dependence. The theorem does not enlarge the cap certified by (2).

## 2. An integral frame that is full at two

Compute the actual dual module
\[
                        L^\vee=\operatorname{Hom}_R(L,R).
\tag{7}
\]
One may first acquire a rational \(K^r\) chart by adjoining whole field orbits until the span is full. Its map and rational inverse have polynomial height. A \(K\)-linear row belongs to (7) precisely when all ordinary coefficients of its values on the written basis of \(L\) are integral. These are rational linear integrality conditions. Clearing denominators and ordinary HNF/Smith computations acquire an additive basis of (7), with polynomial height and bit cost.

Let \(\pi=1-\zeta_{2n}\). Projectivity of the torsion-free module \(L\) over the Dedekind ring \(R\) gives the perfect reduction pairing
\[
 L^\vee/\pi L^\vee\simeq
       \operatorname{Hom}_{\mathbb F_2}(L/\pi L,\mathbb F_2).
\tag{8}
\]
Both sides have dimension \(r\). Compute this quotient and lift a binary basis to rows \(W_0,\ldots,W_{r-1}\in L^\vee\). The map
\[
                      W:L\longrightarrow R^r,
                    \qquad Wx=(W_0x,\ldots,W_{r-1}x)
\tag{9}
\]
is an isomorphism after completion at two. Its ordinary integral \(d\)-by-\(d\) matrix \(A_W\), in the original source and target power bases, therefore has nonzero odd determinant. This is also an exact output certificate, checked directly. In particular \(W\) is injective and \(C=W(L)\subset R^r\) has finite odd index. These rows can have large numerical coefficients; only their binary height is bounded polynomially. No global free basis of \(L\), factorization of its odd support, or shortness of \(W\) is assumed.

This local-frame construction and modular use of \(W^{-1}\) already appear in [Four binary digits](../dyadic-single-row/FOUR_BINARY_DIGITS_FOR_QUARTIC_ROTATION_LABELS_AND_SEARCHING_SMALL_RESIDUE_SETS.md). Here it is kept separate from the short score frame \(S\).

## 3. Relative packing and the primitive valuation bound

Let \(e\) be the least dyadic integer at least \(r\), so \(r\le e<2r\). Put
\[
 M=en,\qquad K'=\mathbb Q(\eta),\quad\eta=\zeta_{2M},
 \quad R'=\mathbb Z[\eta],\quad\eta^e=\zeta_{2n},
\]
\[
                      w(x)=\sum_{j=0}^{r-1}\eta^jW_jx.
\tag{10}
\]
The exact relative basis is \(1,\eta,\ldots,\eta^{e-1}\): in ordinary powers, its lanes have indices \(j+e\ell\), \(0\le\ell<n\). They are disjoint. Thus packing is injective over \(\mathbb Q\); unused lanes are zero. Its actual image is additive and need not be an \(R'\)-ideal. The original scalar action satisfies \(w(\zeta x)=\eta^e w(x)\).

Write \(\pi'=1-\eta\). Since \(\mathrm i=\eta^{M/2}\), the principal ideal \((1+\mathrm i)R'\) is \((\pi')^{M/2}R'\). The relative basis proves, without a cancellation assumption among lanes,
\[
 w(x)\in(1+\mathrm i)R'
       \quad\Longleftrightarrow\quad
                  Wx\in(1+\mathrm i)R^r.
\tag{11}
\]
Moreover multiplication by \(1+\mathrm i\) is invertible on the finite odd group \(R^r/C\): its square is multiplication by \(2\mathrm i\), which is invertible there. If \(Wx=(1+\mathrm i)y\) with \(y\in R^r\), its image in this quotient is killed by \(1+\mathrm i\), so \(y\in C\). Injectivity of \(W\) now gives the global equivalence
\[
 w(x)\in(1+\mathrm i)R'
             \quad\Longleftrightarrow\quad x\in(1+\mathrm i)L.
\tag{12}
\]
Thus every \(x\in L_{\rm prim}\) has \(w(x)\ne0\) and
\[
                   0\le h=v_{\pi'}(w(x))<M/2.
\tag{13}
\]
This is stronger than simply observing that the least individual track valuation is small; (11) controls all possible cancellation in the relative packing.

Finally \(q((1+\mathrm i)y)=2q(y)\). Indeed multiplication by \(\mathrm i\) is an isometry with square \(-1\), hence skew-adjoint for the original Gram; the cross term is zero. A nonzero first in \((1+\mathrm i)L\) would therefore have a nonzero original divisor of half its energy. This proves that (4) retains every first, including every tie and its signed root orbit.

## 4. The homogeneous tag and the finite-unit contract

Let \(\sigma(\eta)=\eta^{-3}\), and define
\[
                       F(x)=\theta(w(x)),\qquad
                         \theta(w)=w^3\sigma(w).
\tag{14}
\]
It is an integral homogeneous quartic in the original ordinary coordinates. Its degree-four expansion and evaluations have polynomial bit size. Its coefficients and values can have large numerical height; no numerical bound on \(w\) or \(F\) is used. The identity \(\theta(\eta^j w)=\theta(w)\) proves original-root invariance. Nonzero original words have nonzero tags.

We use the complete finite-unit inverse proved in [One quartic reading](../dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md). For \(O'=R'\otimes\mathbb Z_2\) and every integer \(k\ge1\), every fiber of
\[
 (O'^\times)/(1+(\pi')^kO')\longrightarrow
 (O'^\times)/(1+(\pi')^kO'),\qquad u\longmapsto u^3\sigma(u),
\tag{15}
\]
has size at most \((2M)^3\). The complete list is obtained by successive two-way lifts in the uniformizer, testing the equation at each depth. It has deterministic polynomial bit cost in \(M,k\) and the target bits, including every empty or false fiber.

For clarity, the bound is uniform in depth. The automorphism has order \(f=M/2\), including \(f=1\) at \(M=2\). The local kernel consists of the \(2M\) roots of unity. On \(1+4O'\), logarithm identifies the map with \(D=3+\sigma\) on \(4O'\), whose two-adic determinant index is \((2M)^2\). Hence the full unit cokernel has size \((2M)^3\); each finite cokernel is a quotient and has the same size as its finite kernel. This gives (15). Logarithms occur only in the proof; the actual inverse uses finite arithmetic and HNF.

The sharper published signed-cycle calculation also gives \(4O'\subset DO'\), so \(4D^{-1}\) is integral at two. In particular the loss in logarithmic unit inversion is at most two binary digits, independently of \(M\). The algorithm below uses the stronger explicit every-depth list (15); it does not require a supplied unit-image promise or unique inverse.

## 5. A complete inverse for every proposed residue

Use \(a,q_{\rm tag}\) from (5), and write
\[
                     P=(a+4)M,\qquad
             q_{\rm tag}R'=(\pi')^P R'.
\tag{16}
\]
Take any proposed residue \(y\) modulo this ideal, including zero. A true primitive preimage has tag valuation \(4h<2M<P\). Therefore reject \(y=0\), and otherwise compute its well-defined valuation \(t<P\). Reject unless \(t=4h\) with integer \(0\le h<M/2\). All these rejections are complete for the primitive domain.

For the remaining residues retain the exact automorphism unit in
\[
       \alpha_h=(\pi')^{3h}\sigma(\pi')^h,\qquad
           y_h=y/\alpha_h\pmod{(\pi')^{P-4h}}.
\tag{17}
\]
The quotient is integral and a dyadic unit. The factor \(\alpha_h\) is supported only at the dyadic prime, and changing a lift of \(y\) changes this quotient by \((\pi')^{P-4h}R'\). Division by \((\pi')^{4h}\) alone would discard a necessary unit and is not this normalization.

Since \(h\le M/2-1\),
\[
             P-4h\ge(a+2)M+4>(a+2)M.
\tag{18}
\]
Thus \(y_h\) specifies a unit target modulo \(2^{a+2}R'\). Run the complete finite-unit inverse at depth \((a+2)M\). For each of its at most \((2M)^3\) survivors \(u\), form
\[
                         w_0=(\pi')^h u\pmod{2^aR'}.
\tag{19}
\]
Every true \(w(x)\bmod2^aR'\) is obtained. A survivor need not extend to an exact field solution: the following original tests remove false extensions. Keeping more normalized digits would be valid but unnecessary. The total number of digit stages is \(O(M\log(2Q))\).

Unpack \(w_0\) into its \(e\) relative lanes modulo \(2^aR\). Reject any nonzero unused lane. The first \(r\) lanes give \(Wx\bmod2^aR^r\). Because \(\det A_W\) is odd, integer modular inversion gives the unique original coordinate class
\[
                  x_0=A_W^{-1}(Wx)\pmod{2^a\mathbb Z^d}.
\tag{20}
\]
Compute \(Sx_0\bmod2^a\), and center each score coefficient. Since \(2^a>2Q\), there is at most one representative in \([-Q,Q]\); reject if it does not exist. Calling the resulting integer score vector \(s\), form \(x=S^{-1}s\in\mathbb Q^d\).

Test, exactly: \(x\in\mathbb Z^d\); \(x\ne0\); \(x\notin(1+\mathrm i)L\); \(q(x)\le U\); its recovered original coordinate class (20); and \(F(x)\equiv y\pmod{q_{\rm tag}R'}\). Additional written original-domain filters may also be tested. A genuine primitive cap word passes all of them, by (3). No odd determinant of \(S\), numerical height bound on \(W\), or recognition of the unknown first is used. Deduplicate accepted words. The original inverse is complete, not merely a method for recognizing one favorable proposed label.

All modular reductions, valuations truncated at \(P\), powers in (17), inverses, rational score reconstruction, and final exact quartic evaluations have polynomial written height. In particular the recovered score vector is bounded and \(S^{-1}\) has polynomial height, so every reconstructed original coordinate and exact tag has polynomial bit length even when the original chart is binary-tall. This proves the per-residue assertion of the theorem.

## 6. Every written affine tag plane, with its offset

Let \(\mathcal A\subset K'\) be a rational affine plane of ordinary dimension \(b\). Integer normal forms either prove \(\mathcal A\cap R'\) empty or acquire it as \(z_0+B\), where \(B\) has an ordinary integral basis \(v_1,\ldots,v_b\). Enumerate
\[
          z_0+\sum_{j=1}^b c_jv_j\pmod{q_{\rm tag}R'},
                         \qquad0\le c_j<q_{\rm tag}.
\tag{21}
\]
These at most \(q_{\rm tag}^b\) residues contain every integral tag in the plane; repetitions are harmless. Plane and offset heights enter only through their bit lengths. Run Section 5 on each residue, and test the resulting EXACT tag \(F(x)\in\mathcal A\). A residue representative itself need not lie in the exact plane.

The output is exactly all primitive original words through the cap whose tags belong to \(\mathcal A\), subject to any stated exact filters. All ties and all unsuccessful residues are paid. Its size is at most \((2M)^3q_{\rm tag}^b\), and its cost is (6). At fixed \(r\), polynomial numerical \(Q\) gives \(n^{O_r(b+1)}\operatorname{poly}(\beta)\), so \(b=O(\log n)\) gives strict quasipolynomial time. This dimension allowance is not \(O(\log^2 n)\), which would apply to a different \(2^{O(b)}\) cost.

The same inverse can consume an explicitly acquired finite residue model or subgroup coset, charging its enumerated size. The exact affine-plane construction above is sufficient for the covariance terminal below and does not assume a supplied attained tag. A bank of planes is charged by the sum of its actual costs. There is no assertion that an affordable first-bearing plane has been acquired on every input.

## 7. An old-query word-or-cut terminal on the primitive cap

Let \(z\in\mathbb Q^M\) denote the tag's ordinary coefficients. Suppose a rational query provides normalized first and second tag moments with positive semidefinite order-one moment matrix, mean \(m\), and covariance \(\Sigma\succeq0\) of measured rank \(b\). These are degree-four and degree-eight physical data. They are not inferred from ordinary first and second moments of \(x\), and no representing measure is assumed.

Acquire an integral saturated row basis \(T\) of \(\ker_{\mathbb Q}\Sigma\). If some component \(t m\) is nonintegral, set \(j=\lfloor tm\rfloor\). The exact query satisfies
\[
 h(z)=(tz-j)(tz-j-1)\ge0\quad(z\in\mathbb Z^M),\qquad
              \ell(h)=(tm-j)(tm-j-1)<0.
\tag{22}
\]
This integer-gap cut is valid on the entire original source.

Otherwise \(a_0=Tm\) is integral. Saturation makes \(T:\mathbb Z^M\to\mathbb Z^{M-b}\) surjective: equivalently its Smith invariant factors are all one. The plane
\[
                             \mathcal A=\{z:Tz=a_0\}
\tag{23}
\]
has an attained integral offset and dimension \(b\). Run the complete primitive-plane reader. If a word is found, return its original coordinates and objective. If none is found, every tag of a primitive original word through \(U\) lies outside (23). Consequently
\[
 h(z)=\|Tz-a_0\|^2-1\ge0
       \quad\bigl(z=F(x),\ x\in L_{\rm prim},\ q(x)\le U\bigr),
                 \qquad\ell(h)=-1.
\tag{24}
\]
For \(b=M\), a complete empty read proves the protected cap itself empty, and the constant negative separator in (24) is valid vacuously there. Formula (24) is negative at the unchanged supplied tag query. Its pullback has degree at most eight and polynomial expanded size at that fixed degree.

The domain qualification is essential: a NO answer and (24) concern the primitive queried cap. They do not certify that all nonprimitive cap words are absent, and do not produce an inequality valid on the entire lattice or at higher queried grades. They are valid for the retained-first processor because every original first is primitive. At \(U=\mu(L)\), a returned word is a first; above that grade it is an original competitor unless independently certified optimal. A preparation failure or a deliberately exhausted enumeration is inconclusive and cannot be used as a NO certificate.

At a true query supported on one primitive original signed orbit, in particular on any original first orbit, the tag is constant and \(b=0\). The exact mean can then be decoded in polynomial post-preparation time. A proposed low-rank replacement may also be read, but a cut negative at that replacement separates the old query only after exact evaluation verifies old-query negativity. Native tag rank is one over \(K'\), independently of original native rank \(r\); it does not imply small ordinary covariance rank, a uniform pin bound, or termination of an adaptive sequence.

Publication provenance: the independently reviewed analytical source is SHA256 62e08077da1e109fe5b1e12b807dc9308625f1cfa3b288f0de1af77bad37ae90. Only status and provenance were changed for this copy.

## 8. Costs, predecessors, and the improvement in modulus

All post-preparation constructions above are deterministic and use exact rational, integer, and cyclotomic arithmetic with a fixed polynomial bit exponent. Confidence and the source quasipolynomial clock belong to acquiring the incumbent and score frame. Every accepted score frame has the deterministic cap certificate (2). The integral local frame is acquired classically. No local analytic evaluation, ideal-class search, integer factorization, original-energy scan, or mathematical execution is part of this derivation.

The operative published antecedents are:

- [Four binary digits](../dyadic-single-row/FOUR_BINARY_DIGITS_FOR_QUARTIC_ROTATION_LABELS_AND_SEARCHING_SMALL_RESIDUE_SETS.md), SHA256 `ab24566291debde21eb429020fa938f88cd79ebbcd0142ff60eed873483a9740`: the local dual frame, independent bounded scores, modular original reconstruction, the uniform two-digit unit-loss calculation, and paid affine residue search.
- [One quartic reading](../dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md), SHA256 `5140203567e90211ae60c870448fad339d7f44d1b27fc4b1559b8f193e4e57d7`: the homogeneous quartic and complete every-depth finite-unit inverse, including false labels.
- [Tight orbit readings](../../TIGHT_ORBIT_READINGS.md), SHA256 `d6a2f91eefa64e3f326c75debed663360b49ee00fe717aa0ff652dd3c4688d31`: the source score preparation and exact accepted-output bounds.
- [One homogeneous tag](ONE_HOMOGENEOUS_QUARTIC_TAG_AND_SMALL_RESIDUE_ORIGINAL_FIBERS.md), SHA256 `30794693cda1fb661061b6c99ab2d32381fb7fec482a40007dc1fd0e57e36182`: relative packing and one-native-tag plane/covariance composition. Its main exact-label modulus is \(O(M^3Q^4)\), with a separate \(O(Q^4)\) alternative covering every valuation of its bounded score packing.

No novelty is claimed for any of these imported primitives. The present composition packs the binary-tall locally invertible frame \(W\), restricts the domain using the original first-word divisor argument, and uses the independent short scores only after modular recovery. Relative-basis divisibility bounds every primitive packed valuation by \(M/2\). This yields the linear-score modulus \(q_{\rm tag}\le64Q\) for all original native ranks, while retaining original-root invariance and complete original filtering. The price for this improvement is the explicit primitive-domain scope of NO certificates. It supplies neither a universally favorable plane nor a universal sequence of useful cuts.

# One homogeneous quartic tag and small-residue original fibers

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note composes a paid bounded integral score frame, relative field packing, and the existing finite-unit quartic inverse. The result is one field-valued homogeneous tag whose residue at polynomial numerical modulus has a polynomial complete original inverse. It prices every written low-dimensional affine tag plane and gives an old-query covariance word-or-cut terminal. It does not supply low covariance rank or a bounded refinement sequence on every query.

## 1. The original cap and the paid integral score frame

Let \(\zeta=\zeta_{2n}\), \(K=\mathbb Q(\zeta)\), \(R=\mathbb Z[\zeta]\), with \(n\ge2\) dyadic, and let a full rational marked lattice have ordinary dimension \(d=rn\), positive invariant original Gram \(G\), and written integer coordinates \(x\in\mathbb Z^d\). Its least nonzero original squared norm is \(\mu\). The score-frame theorem in TIGHT_ORBIT_READINGS supplies a feasible incumbent \(U_0\), an invertible integral matrix \(S\), and a dyadic rational \(s>0\), with
\[
 \mu\le U_0\le\Phi_d^2\mu,\qquad
 \frac9{16}s^2G\preceq S^{\mathsf T}S
       \preceq\frac{25}{16}s^2G,\qquad
 s\sqrt{U_0}<8d^2\Phi_d^2.
 \tag{1}
\]
The rows of \(S\) form exactly \(r\) signed root orbits. The independent-vector preparation and its confidence are inherited and charged. The deterministic rounding after that preparation has polynomial bit cost; at fixed native rank, the developed source calls are quasipolynomial with fixed exponent on original binary height. For growing \(r\), retain their stated rank dependence rather than replacing it by a fixed-rank clock.

Fix a queried cap \(0\le U\le U_0\), exclude the original zero, and choose an integer
\[
 Q=\max(1,\lceil10d^2\Phi_d^2\rceil).
 \tag{2}
\]
Every original word through \(U\) has every score coefficient bounded by \(Q\), since \(\|Sx\|_2\le(5/4)s\sqrt{U_0}\). This is a numerical polynomial bound at the stated source approximation factor. It is not asserted for an arbitrary much larger written cap. The inverse \(S^{-1}\) is rational, and actual integral source membership is always tested after inversion. No determinant-unit condition at two is imposed on \(S\).

The score output is certified before use. Verify that \(S\) is integral and nonsingular, that its rows have the asserted signed orbit identities, and that the supplied incumbent is an actual nonzero original word of squared grade \(U_0\). For each row \(s_i\) of \(S\), check the exact rational inequality
\[
                  U_0\,s_iG^{-1}s_i^{\mathsf T}\le Q^2.
\]
These checks follow from (1)--(2) for the constructed frame. Conversely, they alone certify the cap coverage used below: Cauchy--Schwarz gives \(|s_ix|^2\le q(x)s_iG^{-1}s_i^{\mathsf T}\le Q^2\) for every \(q(x)\le U_0\). Thus every accepted frame has deterministic coverage of its declared cap. Quantum confidence belongs to the charged source-acquisition clock and its successful return, not to this verified implication. No claim that \(U_0\le\Phi_d^2\mu\) itself is recognized is needed for the acceptance test.

Choose the orbit ordering so that the score tracks
\[
 z_i(x)=\sum_{j=0}^{n-1}s_{ij}(x)\zeta^j\in R,
 \qquad 0\le i<r,
 \tag{3}
\]
satisfy \(z_i(\zeta x)=\zeta z_i(x)\). For example the coefficient rows are \(f_iJ^{-j}\), where \(J\) is the original scalar action. The shift of the coefficients, including the negative wrap, proves this equality. Reversing a supplied orbit order if necessary has no norm or integrality cost.

## 2. Relative packing and the single tag

Let \(e\) be the least dyadic integer at least \(r\), so \(r\le e<2r\). Put
\[
 N=en,\qquad K'=\mathbb Q(\eta),\quad \eta=\zeta_{2N},
 \quad R'=\mathbb Z[\eta],\qquad \eta^e=\zeta,
\]
\[
 w(x)=\sum_{i=0}^{r-1}\eta^iz_i(x)
      =\sum_{i<r,\ j<n}s_{ij}(x)\eta^{i+ej}.
 \tag{4}
\]
The exponents \(i+ej\) are distinct and lie below \(N\). Thus packing is injective over \(\mathbb Q\), with literal coefficient extraction followed by \(S^{-1}\) as inverse. The unused coefficients are zero and must be tested. The actual packed source is only an additive sublattice of \(R'\); it need not be an \(R'\)-ideal. All its coefficients through the cap have absolute value at most \(Q\). Also \(w(\zeta x)=\eta^e w(x)\).

Let \(\sigma(\eta)=\eta^{-3}\) and define
\[
                 F(x)=\theta(w(x)),\qquad
                 \theta(w)=w^3\sigma(w)\in R'.
 \tag{5}
\]
This is one homogeneous quartic with integral coefficients in the actual original coordinates. It is constant on every original signed rotation orbit, because \(\theta(\eta^j w)=\theta(w)\) for every integer \(j\). A nonzero original word has \(w\ne0\), hence \(F\ne0\).

Every coefficient of \(F\) through the cap has absolute value at most \(N^3Q^4\): multiplication in the power basis is signed convolution and \(\sigma\) is a signed permutation. Expanded coefficient data have polynomial size and height since the degree is four. The original objective is retained exactly; neither the score norm nor the packed coefficient norm substitutes for it.

The relative packing is the established scalar-packing construction. The new use here is to avoid a large track radix: \(N=O(rn)\), and the coefficient bound remains \(Q\). There is also an ordinary variant, in dimension \(d\ge2\). Given any paid invertible integral score matrix with coefficients bounded by \(Q\) on the original cap, pack its \(d\) scores into the first \(d\) power coordinates of a dyadic field of degree \(N\in[d,2d)\), taking \(N\ge2\). All inversion and size bounds below still hold. This variant does not assert invariance under the original root action. An algorithm for acquiring short ordinary scores retains its own dimension cost; it is not supplied for free.

## 3. Exact bounded tags and their complete original inverse

Put
\[
       H=N^3Q^4,\qquad
       m=\min\{j\ge1:2^j>2H\},\qquad q_{\rm tag}=2^m.
 \tag{6}
\]
Then \(q_{\rm tag}\le4H\), and its binary length is \(O(\log N+\log Q)\). Because the tag coefficients lie in \([-H,H]\), a residue modulo \(q_{\rm tag}R'\) determines at most ONE possible exact tag value on the cap. Obtain it by centering each ordinary coefficient, and reject any coefficient outside that interval. There is no carry between field coefficients.

The existing quartic inverse lists all \(w\in R'\) with coefficients in \([-Q,Q]\) satisfying \(w^3\sigma(w)=z\), for every supplied exact tag \(z\), in deterministic polynomial bit time. We record its full operative algorithm. For \(z=0\), the only solution is \(w=0\), excluded here. For \(z\ne0\), let \(\pi=1-\eta\), compute \(v_\pi(z)\), and reject unless it is a nonnegative multiple \(4h\). Normalize by
\[
                   \alpha_h=\pi^{3h}\sigma(\pi)^h,
                  \qquad z_h=z/\alpha_h.
 \tag{7}
\]
This quotient is an integral dyadic unit. The known unit in \(\alpha_h\) must be retained: division by \(\pi^{4h}\) alone is not the same normalization. The valuation and all powers have polynomial bit cost, since \(v_\pi(z)\le\log_2|\operatorname{Norm}(z)|\).

Choose the least \(a\ge1\) with \(2^a>2Q\). The unit inverse lists every solution of \(u^3\sigma(u)=z_h\) modulo \(2^aR'=\pi^{aN}R'\). Its finite fibers have size at most \((2N)^3\) at every intermediate precision, as proved again in Section 7. Multiply each result by \(\pi^h\), reduce modulo \(2^aR'\), and center coefficients. Any bounded solution \(w\) is recovered uniquely. Check its exact field equation and coefficient bound. These tests include arbitrarily false proposed tags. The inverse does not require a supplied valuation or a unit promise.

Unpack each retained \(w\) by (4), rejecting nonzero unused lanes. Apply the rational \(S^{-1}\), and test actual original integer coordinates, nonzeroness, and the unchanged original cap. These tests, not ideal saturation or a free-track assumption, define the original inverse. Its clock has a fixed polynomial exponent on all original and query bits.

Nonzero exact solutions \(w_1,w_2\) have \(\theta(w_1/w_2)=1\). Iterating the Galois equation makes their quotient a root of unity, so there are at most \(2N\) global solutions in \(K'\). The original rotation subgroup has order \(2n\). Thus the original filtered fiber may contain up to \(e\) signed original orbits, rather than necessarily one. Every original rotation of a cap word is included, because packing is equivariant and the original norm is invariant. This distinction does not enlarge the polynomial inverse cost.

Combining the centering in (6) with this existing inverse proves a complete original inverse for ANY residue modulo \(q_{\rm tag}\). No ramified precision analysis is needed for this first proof: the residue already specifies the exact bounded tag. The optional Section 7 gives an alternative modulus whose upper bound has no factor \(N^3\); it is not uniformly smaller for every parameter choice.

## 4. Complete inverse on every written affine tag plane

Let \(\mathcal P\subset K'\) be a written rational affine subspace of ordinary dimension \(b\). Compute \(\mathcal P\cap R'\) by integer normal forms. If it is empty, there are no integral tags in it. Otherwise it is an actual affine lattice \(z_0+A\) of rank \(b\). On its ordinary integral basis \(v_1,\ldots,v_b\), enumerate
\[
 z_0+\sum_{i=1}^b c_iv_i\pmod{q_{\rm tag}R'},\qquad
                    0\le c_i<q_{\rm tag}.
 \tag{8}
\]
There are at most \(q_{\rm tag}^{b}\) trials: \(q_{\rm tag}A\) lies in the reduction kernel. This remains true for a binary-tall affine offset and basis. Repeated residues are harmless and may be removed by HNF.

Center each residue to its unique possible exact bounded tag. Test that exact value against \(\mathcal P\); a residue of a plane point need not have its centered representative in the plane. On acceptance, apply the complete original inverse of Section 3. Every original cap word whose exact tag belongs to \(\mathcal P\) is returned, including all ties. All false residues and tag values are paid.

The total post-preparation time is
\[
 q_{\rm tag}^{b}\operatorname{poly}(N,d,\log Q,\beta)
      =(NQ)^{O(b+1)}\operatorname{poly}(d,\beta),
 \tag{9}
\]
and the number of distinct original outputs is at most \(2Nq_{\rm tag}^{b}\). Here \(\beta\) includes the written affine plane, score frame and original source data; its polynomial exponent is fixed independently of \(b,r\). At fixed \(r\), the simple deterministic frame has \(\Phi_d=O_r(d)\), hence \(Q=O_r(d^4)\) and (9) is \(n^{O_r(b+1)}\operatorname{poly}(\beta)\). In particular \(b=O(\log n)\) gives strict quasipolynomial time. The initial score preparation retains its separate rank dependence and confidence.

This is a complete inverse for each acquired plane, not an assertion that a first-bearing plane of small dimension has already been selected. The affine offset is retained in both residue enumeration and exact filtering. No numerical original-energy scan or full original-cap enumeration occurs when \(b\) is small.

## 5. A covariance word-or-old-query-cut corollary

Use ordinary power coordinates \(z\in\mathbb Q^N\) for \(F\). Suppose a query supplies exact rational first and second tag moments, with normalized positive order-one moment matrix. These may be independent query coordinates in the projected tag-moment hull. They are not inferred from order-one physical moments of \(x\): the literal polynomial features have physical degrees four and eight.

Let \(\bar z\) be the mean and \(\Sigma_z\succeq0\) its exact covariance. Put \(b=\operatorname{rank}\Sigma_z\), and acquire a saturated integer row basis \(T\) of \(\ker_{\mathbb Q}\Sigma_z\). If a component \(\lambda=t\bar z\) is nonintegral, put \(j=\lfloor\lambda\rfloor\). Then
\[
 h(z)=(tz-j)(tz-j-1)\ge0\quad(z\in\mathbb Z^N),
 \qquad\ell(h)=(\lambda-j)(\lambda-j-1)<0.
 \tag{10}
\]
The zero variance proves the exact expectation. This cut is valid for all actual integral tags, hence on the whole original source.

Otherwise \(a_0=T\bar z\) is integral. Saturation makes \(T\mathbb Z^N\) the full integer target, so
\[
                      \mathcal P=\{z:Tz=a_0\}
 \tag{11}
\]
has an attained affine lattice of rank \(b\). Run Section 4. If any allowed original cap word is found, return it. If none is found, complete inversion proves that all actual original cap tags lie outside (11), so
\[
 h(z)=\|Tz-a_0\|^2-1\ge0
        \quad\text{on those cap tags},\qquad \ell(h)=-1.
 \tag{12}
\]
This is an OLD-query cap separator with no representing-measure assumption. Its pullback \(h(F(x))\) has degree at most eight and polynomial expanded size at that fixed degree. Cut (12) is valid through the queried original cap and smaller caps; it is not automatically valid at larger energies. All original zero and unattained score cases were included in the complete inverse.

The cost is (9) with the ACTUAL measured covariance rank. A low-rank positive query suffices; flatness, a named tag value, or a supplied first is unnecessary. At the first original grade a returned word is a first; above it, it is an original competitor unless independently certified optimal.

At a true query on one original signed orbit contained in the cap, (5) is constant. Its tag covariance is therefore zero, and its mean is the exact tag. The rank-zero operation recovers every word of that original orbit, and possibly further original orbits sharing its tag, in polynomial post-preparation time. No procedure for supplying this true query on arbitrary input is inferred.

## 6. Native rank one and covariance replacement

There is one native scalar tag over \(K'\), regardless of original rank \(r\). A separately justified native Hermitian covariance-completion theorem applied in TAG coordinates therefore has native input rank one and field degree \(N=O(rn)\). Its output covariance may be fed to Section 5 with its measured ordinary rank. The completion clock and prescribed ordinary readings are charged separately; the original score preparation has not disappeared.

Preserving one native Hermitian statistic need not preserve every old ordinary tag moment. Equations (10)--(12) are negative at the query to which they were applied. To separate a different old query, evaluate the returned quadratic there and VERIFY negativity. If it fails, no old-query cut has been proved. Selected covariance-column preservation and per-query pins retain their separate contracts and full refinement costs. A low-rank replacement alone does not supply a uniform pin bound, a true-query supplier, or preservation of original energy under the nonlinear tag.

The ordinary-score version has the same complete residue and affine-plane inverses but lacks original-root equivariance. A true original orbit can then have nonzero tag covariance. Only the square orbit-score version gives the unconditional orbit-constant identity (5).

## 7. An alternative modulus covering every valuation

The main plane theorem already follows from coefficient centering. For completeness, an alternative modulus removes the factor \(N^3\) from its upper bound in (6), although its numerical value need not be smaller for small \(N\). We give its proof independently, retaining the necessary automorphism unit.

First recall the every-depth finite-unit bound. Let \(O=R'\otimes\mathbb Z_2\), \(V=O^\times\), and \(V_j=1+\pi^jO\). For \(\theta(u)=u^3\sigma(u)\), every finite fiber on \(V/V_j\) has size at most
\[
                             (2N)^3.
 \tag{13}
\]
The automorphism \(\sigma\) has order \(f=N/2\), including \(f=1\) at \(N=2\). A kernel element satisfies \(u^{(-3)^f-1}=1\). The local field has exactly \(2N\) roots of unity: its residue field is binary and a primitive \(4N\)-th root has local degree \(2N\), by the translated Eisenstein polynomial. All \(2N\) roots lie in the kernel.

On \(V_{2N}=1+4O\), logarithm and exponential identify \(\theta\) with \(3+\sigma\) on \(4O\). Its determinant is \((3^f-(-1)^f)^2\), in absolute value, because the embeddings form two cycles of length \(f\). Its two-adic index is \((2N)^2\): use \(v_2(3^f-1)=2+\log_2 f\) for even dyadic \(f\), and \(3+1=4\) for \(f=1\). The kernel meets \(V_{2N}\) trivially. Consequently
\[
 [V:\theta V]
 ={[V:V_{2N}][V_{2N}:\theta V_{2N}]\over
          [V:V_{2N}\ker\theta]}=(2N)^3.
 \tag{14}
\]
The finite cokernel is a quotient of this cokernel, and a finite group endomorphism has equally large kernel and cokernel. This proves (13). To list the fiber, start from the sole unit modulo \(\pi\), lift every survivor to its two additive lifts at each next depth, and test the equation. Stability of the prime under \(\sigma\) makes every test well-defined. At most polynomially many candidates survive every stage. Ordinary field arithmetic and HNF implement this in polynomial bit time; no local analytic function is evaluated.

Choose the least \(a\ge1\) with \(2^a>2Q\), and put
\[
               q_*=2^{4a+2}\le1024Q^4,
               \qquad M=(4a+2)N.
 \tag{15}
\]
The ideals satisfy \(q_*R'=\pi^MR'\). Given any tag residue \(y\) modulo this ideal, a zero residue forces \(4v_\pi(w)\ge M\), hence \(w\equiv0\pmod{2^aR'}\). The bounded coefficient representative is then zero. For a nonzero residue let \(t=v_\pi(y)<M\). Reject if \(4\nmid t\); otherwise put \(h=t/4\). If \(h\ge aN\), again only the zero coefficient class can occur and there is no allowed original cap word.

For \(0\le h<aN\), the exact normalized target is
\[
 \alpha_h=\pi^{3h}\sigma(\pi)^h,
 \qquad y_h=y/\alpha_h\pmod{\pi^PO},
 \qquad P=M-4h.
 \tag{16}
\]
The division is integral and well-defined modulo \(\pi^P\), since changing the representative changes the quotient by that ideal. The unit \((\sigma(\pi)/\pi)^h\) is not discarded. Solve \(\theta(u)=y_h\) at depth \(P\). The desired precision to recover \(\pi^hu\) modulo \(2^a\) is \(aN-h\), and
\[
                P-(aN-h)=(3a+2)N-3h>2N.
 \tag{17}
\]
Thus all possible \(w\)-classes are obtained by multiplying the at most \((2N)^3\) unit solutions by \(\pi^h\) and reducing. Center coefficients, reject overflow and unused lanes, unpack scores, and perform the exact original and residue tests. Every genuine original solution survives. All false residues have the same polynomial clock, with at most \(O(N\log Q)\) digit stages.

The plane enumeration (8) can therefore use \(q_*\) instead of \(q_{\rm tag}\), at the cost of up to \((2N)^3\) bounded score candidates per residue rather than one exact tag and its at most \(2N\) global roots. Each candidate's EXACT tag must still be tested against the plane. One may compare the two computed moduli and choose either algorithm. Removing the \(N^3\) factor from the upper bound is unnecessary for the fixed-rank quasipolynomial conclusion, and is not a uniform inequality between their numerical values.

## 8. Predecessors, attribution, and scope

The operative published sources are pinned below. The quartic inverse was published in peer checkpoint `9ab90f47b45eb1e5025985d81ddb1e52dd661486`, now included in integration commit `925def007a5f24fbdf6451623919b5cafc9aee86`. This publication copy preserves the mathematics of the reviewed analytical source SHA256 `9c1c21e450036ee60a0d8a34876a3b73228f39e97d224b6837ac73c9f788ca24`:

- [Tight orbit readings](../../TIGHT_ORBIT_READINGS.md), SHA d6a2f91eefa64e3f326c75debed663360b49ee00fe717aa0ff652dd3c4688d31: full read; square integral orbit scores, the actual incumbent, numerical score bound, and paid source preparation.
- [One quartic integer reading for original shortest-orbit fibers](../dyadic-single-row/ONE_QUARTIC_INTEGER_READING_FOR_ORIGINAL_SHORTEST_ORBIT_FIBERS.md), SHA 5140203567e90211ae60c870448fad339d7f44d1b27fc4b1559b8f193e4e57d7: full read; homogeneous quartic and its complete deterministic original inverse.
- [Dyadic inversion and sparse Gaussian symmetry of a rotation-invariant ratio](../dyadic-single-row/DYADIC_INVERSION_AND_SPARSE_GAUSSIAN_SYMMETRY_OF_A_ROTATION_INVARIANT_RATIO.md), SHA e5cc07102f14655cdbfe8a655b3806ae8387f261486ffe3a2cbe4f24fd53d79c: full read; the earlier finite-unit and congruence-menu method.
- [Scalar packing, original-cap Grams and fixed-rank word readout](SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md), SHA bbb4efb8369444bfb7b54b6a0d6ed1070812a212514d9ae4860aff996d8f6e44: operative Section 1 read; relative-power packing and the additive-source distinction.

No novelty is claimed for quartic inversion, ramified finite-unit bounds, or relative field packing. The composition uses bounded integral scores to make the complete single-tag residue/affine-plane inverse polynomial in its numerical modulus, with native tag rank one and an exact old-query covariance terminal. The direct bounded-tag proof (6)--(9) suffices. Section 7 is an optional precision refinement.

The original root action is preserved only by the orbit-score construction. The bound applies through the source-derived incumbent. The larger-field kernel can include several original root orbits, all of which are filtered exactly. There is no uniform low-rank, low-pin, true-moment or adaptive-termination assertion. This proof was developed by analytical derivation and static source reading. No mathematical programs, tests or builds were used.

# Independent audit of deterministic half-field factor construction

Alexander Kolpakov

6 December 2026

[DETERMINISTIC_HALF_FIELD_FACTORS.md](DETERMINISTIC_HALF_FIELD_FACTORS.md) passes independent arithmetic and bit-cost checks. For every written fractional ideal in a power-of-two cyclotomic field, it constructs the three lower-field factors and exact scalar transport in deterministic classical polynomial time. At fixed module rank the construction applies coordinatewise, retaining every metric cross term. Nonprincipality and arbitrary metric height impose no additional promise.

This improves the preprocessing in [HALF_FIELD_PRODUCT_ORDER.md](../../HALF_FIELD_PRODUCT_ORDER.md). The remaining mixed-tensor searches retain the original integer dimension and have not been priced quasipolynomially.

## Arithmetic checks

The resultant computes the odd relative class number h-minus with O(n log n) bits. It annihilates the image of 1 minus conjugation, which is all the proof needs. It need not annihilate the full class group. Set e=(h-minus+1)/2.

For a unitary ideal V, D=V intersect O consists of the positive valuation parts, so D/bar(D)=V. Replacing D^e by any reduced ideal D' in its class gives D'/bar(D') in class [V]^e. The algorithm needs no principal scalar connecting these representatives.

A principal unitary ideal W=D/bar(D) in the upstairs field has a norm-one generator. Its class [D] is conjugation-fixed. Extension and norm, together with odd class numbers, show that this class extends from the real field: its square is a norm extension and squaring is bijective in the odd-order groups. Thus D=(z)D0 R and z/bar(z) generates W. This is an existence argument; prescribed-generator recovery obtains the answer without computing z or solving a general principal ideal problem.

For V=I/bar(I), C=P_e(V), J=I/C, the first quotient J/bar(J) has class [V]^(1-2e)=1 and is unitary. A returned norm-one generator nu gives t/bar(t)=nu with t=1+nu, or t=i when nu=-1. The invariant ideal J/t descends to the real half-field after correcting the parity of its unique dyadic valuation. Trying both remainders and checking contraction/extension by HNF covers negative valuations too.

For the second quotient, the two extended norm ideals multiply to C^2. Consequently the extended reduced powers have product class [C]^(2e); the residual quotient is principal unitary. Using the upstairs exponent on the lower ideals is legitimate because annihilation is invoked **after extension upstairs**, not in the entire lower class groups.

[Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3) allows fractional ideals and provides deterministic prescribed-generator recovery. The optional unimodular normalization requests norm 1/alpha instead of one; feasibility uses the full real dyadic unit signatures, equivalently that totally positive units are squares. See [Dummit–Dummit–Kisilevsky, Proposition 3](https://msp.org/pjm/2019/298-2/pjm-v298-n2-p03-p.pdf).

## Bit costs and a separate matrix-basis step

In degree d, an LLL vector a in J-inverse for normalized trace metric satisfies

    N(J) |N(a)| <= 2^(d(d-1)/2) covol(O).

The ideal aJ is integral, so its HNF bit length is polynomial independently of the previous representative. Binary powering uses polynomially many reductions and discards their scalar multipliers. The potentially huge accumulated principal scalar is never required. The orders are explicit; multiplication, intersection, contraction and comparison use written lattice operations. Norm-one generators have bounded denominators from their ideals and conjugates of modulus one. Exact inversion of 1+nu, when nonzero, has polynomial bit cost. Projective sections are integral linear systems, not principalization oracles.

The additive-product HNF construction needs no factoring. The old oriented two-by-two matrix chart, however, explicitly factors (a)J-inverse to find a second generator of J; that implementation is not automatically deterministic classical. A separate replacement is [Cheng, Theorem 1.1](https://arxiv.org/html/2606.26993v2#S1.SS3): the common real integer ring is monogenic, so the theorem supplies two ideal generators deterministically. Clear denominators, apply it, scale back, then solve ad-bc=1 with c,d in J-inverse by integer linear algebra. Applicability was checked here; Cheng's entire proof was not independently re-proved. The HNF version of the factor theorem does not require this additional result.

## Scope and prior

The established improvement is deterministic classical construction of the factors and transport. Norm relations and reductions of CM principal-ideal problems to real suborders have earlier algorithms: [Biasse–Fieker–Hofmann–Page](https://doi.org/10.1112/jlms.12563), [Kirchner](https://arxiv.org/abs/1602.09037). External novelty of the whole algebraic factorization is not established by this audit.

There remain at most 4^r/2 homogeneous searches, each in integer dimension rn. Restriction to the standard half-field doubles the module rank; the other CM half-field is not a smaller standard dyadic cyclotomic field. Neither independent optimization of the factors nor repeated degree halving gives the missing uniform quasipolynomial bound. Polynomial-bit ideal representatives do not bound the number of physically affordable mixed tensors.

## Testing the next operation: mixed determinant acquisition

For the canonical two-factor presentation, put \(s=\eta+\eta^{-1}\), \(u=\zeta-\zeta^{-1}\), \(\theta=\zeta+\zeta^{-1}\), and \(\delta=\det X\). The specified binary Gram determinants give, at each real embedding,
\[
 \operatorname{tr}(G_F XG_E X^{\mathsf T})
 \ge 2\sqrt{\det G_F\det G_E}\,|\delta|
 =(2-s)\sqrt{2+s}\,|\delta|.
\]
Consequently a cost cutoff B bounds the mean absolute value of the integral element \(u^2\theta\delta\) by B. Fourier inversion then bounds each of its power-basis coefficients by B. This gives polynomial **bit length**, not a quasipolynomial number of determinants. At the unrestricted canonical cutoff B of order n, the existing bounded-energy Fourier lists do not give a QP search bound.

The independent audit of [FULL_RANK_DETERMINANTS_AT_LAST_EMPTY_GRADE.md](FULL_RANK_DETERMINANTS_AT_LAST_EMPTY_GRADE.md) passes its stronger local-candidate count. For every canonical unitary input with minimum T at least cn, it constructs exponentially many primitive, full-conductor determinant ideals, inequivalent under rational scaling and Galois action, with compatible profiles of trace T-1 at every finite and real place. No such pair is globally represented. The following details matter:

* Norm-one local generators and determinant-one oriented bases give actual SL2 changes over the local integer rings. They preserve the determinant, the Hermitian profile and the unit first Smith factor.
* The entropy-bin construction supplies exponentially many nearconstant real elements. Its separate explicitly indexable subfamily has exp(Omega(sqrt(n) log(n))) members with polynomial time per output.
* The four-square adjustment uses only even coefficient sites, avoiding the constant site and the odd sites of the original word. It therefore reaches the exact grade T-1, rather than just a loose radius.
* A reserved coefficient -1 gives rational primitivity. The coefficient of C1 excludes the unique involution of the cyclic real Galois group. Ratios of constructed positive generators lie in [7/9,9/7] at every embedding; a nontrivial unit ratio would make its difference from one an algebraic integer of absolute norm below one. This proves the asserted ideal distinctions, including after conjugation and rational scaling.

The supplied profile h may vary with the determinant. This is not an exponential count for one fixed h. Also, a *certified* value of T would itself settle emptiness at T-1. The conclusion concerns explicitly listing survivors of the stated local tests at the last empty grade; it is not a lower bound for every global emptiness test or class-dependent optimizer. No fresh numerical success claim accompanies this asymptotic argument.

A prescribed determinant alone does not make completion affine. After also fixing a nonzero first row (a,b), an integral second row exists exactly when \(\delta\in J=(a,b)\). A particular solution of \(ad-bc=\delta\) is obtainable by integer linear algebra, and all solutions are
\[
 (c,d)=(c_0,d_0)+\lambda(a,b),\qquad \lambda\in J^{-1}.
\]
The remaining quadratic minimization is a shifted ideal-lattice CVP in real degree n/4. Generic exact CVP prices it exponentially in that degree; nothing in the current argument supplies a uniform QP completion. Selecting the first row also remains necessary. The repository's alternative determinant-plus-complementary-norm reconstruction similarly requires acquiring that second norm.

## Why unitary representative changes do not supply this missing bound

Changing factors by \(B_F\mapsto aB_F\), \(B_E\mapsto bB_E\), with \(a\bar a=b\bar b=1\), and transporting their bases leaves the two binary Gram matrices and matrix determinant literally unchanged. More intrinsically, any \(q\in K\) with \(q\bar q=1\) has \(\sigma(q)\rho(q)=1\). Thus multiplication by q preserves both
\[
 h=w\bar w,\qquad h-\sigma h=2u^2\theta\,\delta.
\]
This includes the root ambiguity of prescribed generators. The old full-tensor-rank obstruction survives these representative changes.

Small ideal representatives also do not control arbitrary transported metrics. On the free ideal R take \(B=2^n\), \(\beta=2\cos(\pi/n)\), \(A=\lceil B\beta\rceil+1\), and \(\alpha=A-B(\zeta+\zeta^{-1})\). The coefficient Gram is the positive integral matrix \(AI-B(J+J^{-1})\), with polynomial written bit length and embedding condition number greater than B beta. Every ideal class here already has a norm-one representative. Norm-one scalar changes leave alpha unchanged. Canonical inputs have perfect ambient coefficient conditioning instead, but still retain the global class and mixed-tensor issue. These observations do not rule out nonunitary, metric-aware transformations or better practical bases.

## Checks on a proposed class-aware theta batch

Let \(H_D=\operatorname{im}(1-j)\operatorname{Cl}(D)\). Extension gives
\[
 H_F\oplus H_E\simeq H_K.
\]
Each extension is injective on the odd groups since its norm composite is multiplication by two. An element in both images is fixed by sigma and rho, hence by conjugation, and is also anti-invariant; it is zero. On \(H_K\), rho acts as minus sigma, so the two norm-extension operators sum to multiplication by two. This proves surjectivity and the inverse using the same e and the relative norms. It is a class-coordinate identity, not a factorization of the physical theta series.

In particular the normalized squared-norm-one coefficient is the identity delta function: a norm-one word in a canonical unitary ideal generates it, by AM–GM and equality of ideal norms. Under the displayed class split this coefficient is the rank-one tensor \(\delta_{0,H_F}\otimes\delta_{0,H_E}\). Its translations span a space of dimension \(|H_K|\), but each translated function still has tensor rank one and is cheaply testable by prescribed-generator recovery. Thus a full translation-span lower bound alone cannot exclude compressed nonlinear or tensor computation. A proposed batch must price its actual higher-grade coupling and access to that coupling.

There is a precise stop to naive field recursion: \(\operatorname{Gal}(E/\mathbb Q)\) is cyclic of order n/2, with conjugation its unique involution. Every nontrivial subgroup contains that involution. Hence **every proper subfield of E is totally real**; the same two-CM-factor step cannot simply be repeated inside E.

Also, rank-one scalar-stable unitary ideal moves supported only at two are trivial. The sole dyadic prime is fixed by conjugation, and unitarity forces its exponent to be zero. This does not exclude higher-rank or suborder gluing, whose costs must be stated separately.

The original index-two product order does give an exact constant-size theta identity. Put L=RP and use the actual inherited metric. The residue description gives \(P\cap\zeta P=P\cap\pi L=\zeta P\cap\pi L=\pi^2L\) and \(L=P\cup\zeta P\cup\pi L\). Rotation is an isometry, so inclusion–exclusion gives
\[
 \Theta_L=2\Theta_P+\Theta_{\pi L}-2\Theta_{\pi^2L}
 =2\Theta_P+2\Theta_{\pi P}-\Theta_{\pi^2L}-2\Theta_{\pi^3L}.
\]
Constructing these lattices is polynomial; evaluating their theta series is not supplied by the identity. Multiplication by pi introduces a nonconstant embedding weight, not a rational temperature change. The mixed product lattice P still has the original integer dimension. These facts delimit the new batch proposal without claiming a circuit or unrestricted SVP lower bound.

## A priced collective operation already available for known envelopes

The [reference-ideal decoder](../../HIDDEN_SIGNED_IDEAL_SVP.md#one-reference-ideal-recovers-a-hidden-chart) gives a concrete check against interpreting an exponential coupling rank as computational hardness. Suppose a fixed public fractional ideal F lies in every promised canonical unitary ideal U, with
\[
 U=FB^{-1},\qquad B\text{ integral},\qquad
 (NB)^{2/n}\le c<2.
\]
The existing algorithm recovers a verified coefficient chart in quantum QP time from a marked hidden Gram matrix, with unknown rational scale allowed. If also \(NB<2^{n/4}\), every norm-one completion differs from the true chart generator only by a root: its quotient lies in \(B^{-1}\), so the denominator gap applies. All returned chart ideals are then literally the same U. Written bounded valuations of U recover any masks encoded there without enumerating all masks.

For the two-factor Boolean family, the four variable valuations in one quartet are
\[
 -2+s+t,\quad -2+s-t,\quad 2-s-t,\quad 2-s+t,
 \qquad s=B_0-1+S,\quad t=T,\quad S,T\in\{0,1\}.
\]
Their coordinatewise maxima are \(B_0-1,B_0-2,3-B_0,4-B_0\), whose sum is four. Thus the known intersection envelope of G specified quartets has norm \(p^{4G}\); the common fixed unitary factors contribute norm one. In the frozen growing-minimum construction, \(B_0=2\) and \(G=g\ell\), because each variable packet contains ell quartets. Its budget gives \(\log_2 NF\le n/64\), within both decoder and uniqueness bounds. The source uses a slightly larger pole envelope instead, also with fixed slack. Its first-grade and whole-ball identities have now passed the [separate frozen-version audit](HALF_CLASS_THETA_COUPLING_AUDIT.md). The earlier constant-energy proposal with only sqrt(n) variable sites is superseded by that version.

A written ordinary ideal-class representative also suffices for this canonical-class query when its class is promised in \(H_K\). The deterministic construction gives \(C=\mathcal P_e(I/\bar I)\), with \(C\bar C=R\) and \([C]=[I]\). Equip C with the canonical metric and marked action. Equality of unitary ideal classes implies norm-one isometry, so the same reference decoder applies without a general principal-ideal oracle. Opaque abstract class labels alone, or an unmarked Gram alone, are different access models and are not covered by this argument.

For a constant coefficient-energy cap, integral-ball enumeration after recovery would cost \(n^{O(1)}\). The frozen construction instead has growing minima and uses the exact run certificate followed by fixed-dimensional lower-field SVP. It does not enumerate the large parent ball. These are existing decoder consequences on a known envelope, not a new solution for arbitrary ideal classes. They show that testing actual arithmetic access can be more informative than the rank of a matrix of class-specific coefficients.

## A Gram-computable cost statistic and its unavoidable volume charge

There is already an input-computable statistic that charges the actual mixed
physical search rather than sorting cofactors:
[DUAL_TRIANGULAR_SHELL_COST.md](../../DUAL_TRIANGULAR_SHELL_COST.md).
For a written dual basis with Gram--Schmidt lengths \(r_i\), it bounds exact
Fincke--Pohst nodes through energy \(B\) by
\[
 (n+1)\inf_{S>0}e^{\pi SB}
       \prod_{i=1}^n\theta_{\mathbb Z}(r_i/\sqrt S).
\]
The infimum has a constant-factor polynomial-time certificate using the
temperature grid in that note. This is an upper bound for a specified search,
not its measured running time or a guarantee that a good basis is obtainable.

It does not make the erroneous 193-versus-257 cofactor comparison: every
candidate is priced in the original physical metric. On the explicit
[class-conditioned readout control](CLASS_CONDITIONED_READOUT.md), the known
degree-32 descent leaves fixed-size blocks. In that direct-sum basis the
\(r_i\) are bounded independently of the extension degree. At constant
physical cutoff, \(S=C\log n\) makes the product bounded and the node
certificate polynomial. This uses the control's known decomposition; it is
not an assertion that every scrambled written basis has a small certificate.

For the genuinely large-normalized-minimum target, however, the statistic
has a basis-independent obstruction already proved in the same source.
Let \(g=\operatorname{covol}(L)^{2/n}\) and \(a=\pi B/g\). One-dimensional
Poisson summation and the zero term imply
\[
 \prod_i\theta_{\mathbb Z}(r_i/\sqrt S)
 \ge \max\{1,(gS)^{-n/2}\}.
\]
Optimizing this lower bound gives
\[
 \inf_{S>0}e^{\pi SB}\prod_i\theta_{\mathbb Z}(r_i/\sqrt S)
 \ \ge\
 \begin{cases}
 e^a,&a\le n/2,\\
 (2ea/n)^{n/2},&a\ge n/2.
 \end{cases}
\]
Thus \(B/g=\Omega(n)\) forces an exponential analytic certificate in every
basis, even if the actual shell is small. Optimizing temperature, reducing
bases or changing exact coordinates cannot make this particular certificate
quasipolynomial. A better enumeration analysis or a different joint operation
is not excluded.

This answers the proposed statistic question without claiming a new
assumption-removing solver. The full Gram supplies a genuine physical-cost
bound that survives the cofactor counterexample, but the existing bound pays
an exponential volume charge on the unrestricted high-minimum regime.

## Convex pruning: an actual certificate-size bound

Unlike the preceding analytic upper bound, the following argument bounds the
size of a specified actual certificate. Let \(L\) have dimension \(D\),
covolume \(V\), and \(g=V^{2/D}\). If convex regions \(C_1,\ldots,C_m\) cover
every nonzero lattice point and avoid the open radius-\(r\) ball at zero,
where \(r>0\), then
\[
 m\ge\frac12\exp\!\left(\frac{\pi r^2}{2^{2/D}g}\right).
\]
This centered statement passed independent proof and scope audits.

Use the discrete Gaussian only as a counting measure, at width
\(s=2^{1/D}V^{1/D}\). Poisson summation gives \(\rho_s(L)\ge2\), so zero has
probability at most one half. Completing the square and the centered maximum
of shifted lattice Gaussian mass give, for a unit vector \(u\),
\[
 \mathbb E e^{t\langle u,X\rangle}
 =e^{s^2t^2/(4\pi)}
   \frac{\rho_s(L-s^2tu/(2\pi))}{\rho_s(L)}
 \le e^{s^2t^2/(4\pi)}.
\]
Chernoff optimization gives
\(\Pr[\langle u,X\rangle\ge r]\le e^{-\pi r^2/s^2}\).
The closure of each \(C_i\) still avoids the open ball. Its nearest point
provides a supporting halfspace at distance at least \(r\). Summing the mass
bounds proves the claim. No Gaussian sampler is supplied or run.

For integral Gram matrices, \(g\ge1\). At the last empty squared grade
\(r^2=\mu-1\), the condition \(\mu/g\ge cD\) implies
\(r^2/g\ge cD-1\), hence exponentially many regions.
The branch-and-bound consequence applies to cells defined by the integer
splits **before** intersecting the ball. A real-infeasibility leaf avoids that
ball. A zero leaf can be omitted when its entire lattice intersection is
contained in \(\{0\}\); knowing this only inside the tested ball is insufficient.
Standard bounding boxes from the ball's real coordinate extrema add at most
\(2D\) exterior halfspaces. Thus the lower bound applies to leaves plus
\(2D\). Adaptive splits and exact coordinate changes do not affect the proof.

Coverage of pre-excluded regions, symmetry representatives or arithmetic
pruning is a separate obligation. If such regions absorb nonzero test-measure
mass at most \(\varepsilon\), the bound becomes
\[
 m\ge(1/2-\varepsilon)_+
       \exp\!\left(\frac{\pi r^2}{2^{2/D}g}\right).
\]
A quasipolynomial collection of these convex leaves at linear normalized
radius therefore needs other operations to account for constant test mass.
This is an accounting condition, not an algorithm for those operations.

The qualitative exponential obstruction is already implied by classical
convex geometry. With the separating unit normals \(u_i\), the symmetric body
\(K=\{x:|\langle u_i,x\rangle|\le r\ \forall i\}\) has no nonzero interior
lattice point. Minkowski bounds its volume root by \(2V^{1/D}\).
The few-faces theorem gives a lower volume root
\(2r/\sqrt{e(1+\log(m/D))}\), hence
\(m\ge(D/e)\exp(r^2/(eg))\). Nonspanning normals would give an unbounded
cylinder, contradicting Minkowski after truncation. See
[Ball--Pajor, Theorem 1 and the optimization from Theorem 2](https://arxiv.org/pdf/math/9201203#page=2),
which credits Carl--Pajor and Gluskin. The Gaussian proof gives a direct
derivation and explicit constant; its external novelty is not established.

The arbitrary integer-split proof model is treated by
[Dadush--Tiwari, CCC 2020](https://doi.org/10.4230/LIPIcs.CCC.2020.34),
with exponential polyhedral examples. The stronger numerical bounds in
[Hanrot--Stehlé](https://arxiv.org/abs/0801.3331) and
[Laarhoven's 2026 preprint](https://arxiv.org/abs/2610.15265) concern narrower
fixed-basis enumeration models, not arbitrary adaptive convex certificates.

There is no uniform affine-CVP extension. In dimension \(D\ge2\), for
\(L=a\mathbb Z\oplus\mathbb Z^{D-1}\), target \((a/2,0,\ldots,0)\), and
\(r<a/2\), two halfspaces \(x_1\le0\) and \(x_1\ge a\) cover \(L\) and
avoid the target ball, although \(r^2/g\) can grow like
\(a^{2-2/D}/4\). The shifted Gaussian proof retains the potentially tiny
factor \(\rho_s(L-t)/\rho_s(L)\). Thus the centered result cannot simply be
applied to each shifted determinant-completion problem.

This excludes uniform QP certificates consisting solely of the stated
convex leaves on high-minimum inputs. It does not exclude lattice-valid
arithmetic pruning, nonlinear aggregation, auxiliary embeddings or quantum
operations whose cost is not the number of these leaves.

## Exact class norms and budgeted arithmetic floors

Equations (6)--(9) of [CONVEX_CERTIFICATE_COST.md](CONVEX_CERTIFICATE_COST.md)
passed independent audits at SHA-256

    03ab048a87d0b480c3ea742ee7f32611c50cf35cd694ce65d159184aeedbc17f

The distribution is uniform ordinary classes **within**
\(\mathcal H=(1-j)\operatorname{Cl}(K)\). Outside an exponentially small
exceptional fraction, the canonical lattice is integral selfdual,
\(c_1n\le\mu\le n\), and every shortest profile \(h=x\bar x\) satisfies
\(\operatorname{av}|h-\mu|\ge c_4n\).
This follows from [the existing subfield-distance theorem](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield),
taking \(\mathbb Q(i)\) and constant center \(\mu\).
Pinsker gives \(\operatorname{GM}(h)\le e^{-c_4^2/2}\mu\).
If \(m\) is the least integral ideal norm in the inverse class, the cofactor
\((x)I^{-1}\) shows \(m_0=m^{2/n}\le\operatorname{GM}(h)\).
Even the exact class-norm floor therefore leaves an additive \(\Omega(n)\)
gap. This is not a random-Gram or prime-distribution assertion.

For an integer-valued rank-\(j\) measurement \(B\), \(Q=B^{\mathsf T}AB\),
and the nonzero integer minimum \(t\) of \(A\), two Hermite bounds and
matrix AM--GM give
\[
 t\le\frac{\gamma_j^2}{j\mu^\#}\operatorname{tr}(G^{-1}Q)
 \le\frac{j}{\mu^\#}\operatorname{tr}(G^{-1}Q).
\]
The row lattice lies in the metric dual. This is an integer minimum,
not a real eigenvalue or an affine-residue minimum; the floor applies where
the measurement is nonzero. With a **shared PSD budget** bounded by \(G\),
the scalar class floors and all rank-at-most-\(k\) integer floors satisfy
\[
 F\le m_0(1-T/n)+(k/\mu^\#)T
 \le\max\{m_0,nk/\mu^\#\},
\]
where \(T\) is the trace allocated to the integer measurements.
Thus even \(k\le c_1^2n/2\) leaves a fixed fractional gap on these classes.
Forms and their number may be adaptive; the common budget cannot be omitted.

The conditional extension also checks. Let PSD \(S\) have floor \(f\) on
the lattice event assigned to a leaf, and let residual PSD \(H\) have real
floor \(a\) on its convex region. Separation of \(H^{1/2}C\) supplies \(v\)
with \(vv^{\mathsf T}\preceq H\) and \(\langle v,x\rangle^2\ge a\);
use \(v=0\) when \(a=0\). Singular \(H\) is allowed. In physical coordinates,
\(A_0=vv^{\mathsf T}+S\preceq I\) has trace at most \(1+\tau\), where
\(\tau=\operatorname{tr}(G^{-1}S)\). Gaussian linearization gives
\[
 \mathbb E e^{\pi X^{\mathsf T}A_0X/(2s^2)}
 \le\det(I-A_0/2)^{-1/2}\le2^{(1+\tau)/2}.
\]
If \(a+f+F\ge b\), each leaf therefore has mass at most
\(2^{(1+\tau)/2}e^{-\pi(b-F)/(2s^2)}\). At \(b=\mu-1\),
\(s=2^{1/n}\), and uniform \(\tau=o(n)\), full nonzero coverage still
requires exponentially many leaves.

The conditional floor must hold on every point of the **counted event**,
not only inside the tested ball, where it would be vacuous at an empty grade.
Explicit arithmetic restrictions may define that event, but those events
must cover the required lattice points. A closed-ball exclusion normally
needs strict \(a+f+F>b\); weakening this to non-strict only strengthens the
necessary size bound. Full-trace arithmetic, nonadditive information reuse
and auxiliary constructions remain outside this pinned result. The separate
arbitrary-index guard extension is audited below.

## Arbitrary-index affine guards: separate audit

[AFFINE_GUARD_FLOORS.md](AFFINE_GUARD_FLOORS.md) passed an independent
read-only proof audit at SHA-256

    a05f89898e2eab0bfce6adf4c488ea8ba1894d69bb06475c5e28fa8c7c99a222

For integral selfdual lattices with squared minimum at least
\(\alpha D\), its certificate model requires
\(\exp(\Omega_{\alpha,\delta}(D/(k+1)))\) explicit leaves. Each leaf
may use an arbitrary-index common affine lattice guard and any number of
rank-at-most-\(k\) image minima, under one shared PSD budget. This rules out
QP-size certificates of this type when \(k\) is polylogarithmic in \(D\).
For every \(k=o(D)\) the numerical bound applies; it need not be
superquasipolynomial for every such choice of \(k\).

The improvement over the preceding covering-radius estimate is equation
(3). After peeling short projected dual directions, the remaining row
lattice \(\Gamma\) in dimension \(p\le k\) has
\(\lambda_1(\Gamma^*)\ge\ell\). At
\(\sigma=4\sqrt p/\ell\), dual packing and Poisson summation give a
uniform relative normalizer error below \(1/4\). Completing the square
bounds directional second moments by \(4\sigma^2/\pi\).
Packing also gives
\(\det\Gamma\le(\sqrt p/\ell)^p\), so every shifted normalizer is at
least \((3/4)4^p\ge3\). Excluding a zero output deletes at most one
point and increases the expectation by less than two. The resulting error
is at most \(128p\operatorname{tr}(A^{\mathsf T}A)/(\pi\ell^2)\),
where \(A\) is the measurement restricted to its row space. This is below
\(64k\operatorname{tr}(Q_i)/\ell^2\), with no hidden guard-index charge.

All residual maps annihilate the same unpeeled subspace. Their sum therefore
has rank below the stopping depth, rather than the sum of individual ranks.
Shared trace accounting controls the combined error. Taking
\(\ell=C\sqrt{k+1}\) and stopping depth of order \(D/(k+1)\) gives
the claimed exponent: either the guard itself has small counting mass,
or the residual real floor and this low-rank sum do.
The Gaussian remains only a proof measure, not a proposed sampler.

Exact linear equalities are covered by a finite-index enlargement. In each
discrete measurement image there are finitely many forbidden values below
its claimed floor. One integer \(M\) excludes their nonzero classes from
the multiples of the finitely generated image quotient. Enlarging \(K\)
to \(K+ML\) preserves every claimed floor and has finite index. This is
an existential certificate argument, not an efficient computation of \(M\).

The main boundary is essential: the arithmetic floor is the minimum on
the **whole common coset image**, with the stated optional zero deletion.
It cannot be replaced by a larger minimum over the intersection with the
convex region. Witnesses used to upper-bound different image floors may
differ and may leave that region. Joint full-dimensional search,
nonadditive aggregation, and compressed computation sharing many leaves
are not ruled out. This is a certified obstruction to the specified
certificate operations, not to exact SVP itself.

## Reproduction

The [existing degree-32 replay](../../experiments/half_field_factor_separation.md) uses one nonprincipal class, three integral/fractional principal transports, and two phases per input. All six branches verify literal reconstruction, both dyadic remainders, lower contractions, metric transport and additive index two. The nonstandard half-field has class number 17.

The independent rerun finished in **12.889 seconds**, exited successfully and reproduced archived stdout byte for byte, with unchanged source/archive hashes. See [the reproduction ledger](../../../code/research-audits/dyadic-single-row/half-field-factor-independent-replay.json). It uses PARI principal-generator routines; it does not implement Lenstra–Silverberg or solve SVP. These are reproduced cases, not a fresh holdout or an unrestricted success-rate measurement.

# Quantitative tensor patches produce exact arithmetic sections

Constructive composition, 10 December 2026. Root proposed the anisotropic integral-lattice exactifier; the proof auditor and Socratic peer independently checked its LLL prefix and exterior-volume proof. Root and the external collaborator independently proposed the stronger canonical-filtration/covolume exactifier, whose short proof is given here. Root supplied the Taylor-jet formulation and the peer the sharper angular binary tail. This note makes the user's root-proximity/triangulation proposal into a finite algorithm with an explicit accuracy threshold, exact equations and paid original-word recovery. It does not assume that a complete original-minimum cover at that threshold has already been acquired. No mathematical execution is claimed.

## 1. Quantum exactification from a computed covolume

Let Lambda be an ACTUAL module of rank P over R'=Z[zeta_(2n')], with n'>=2 dyadic and a written positive rational metric T invariant under scalar zeta. The metric need not be integral. Write T as normalized trace of its local Hermitian forms T_sigma, with m'=n'/2 complex places. Suppose each nonzero protected lattice vector v satisfies PRODUCT_sigma T_sigma(v_sigma)<=1 and the ordinary covolume of the whole Lambda in T is STRICTLY greater than1, equivalently its ordinary Gram determinant is greater than1. The usual trace-norm condition ||v||_T<=1 is sufficient by AM--GM, but is not required. Both the lattice and the determinant are explicitly acquired data; the product bound retains its original-word coverage proof.

Compute the exact canonical filtration by primary Corollary9.9. Let W be its largest prefix all of whose successive normalized determinant LENGTH scales are at most1; include equality, and allow W=0. This is a PROPER saturated R'-submodule: otherwise the product of the graded covolumes would make the whole covolume at most1. Every protected vector lies in W. Indeed the free orbit R'v has ordinary covolume product_sigma T_sigma(v_sigma), because its scalar Hermitian form is multiplied at each place by T_sigma(v_sigma) and the normalized coefficient-power trace lattice R' has covolume1. Its squared normalized determinant is the geometric mean of these m' local energies. If v had a nonzero image in Lambda/W, the quotient's K'-linear orthogonal projection would decrease each local energy. That image's free R'-orbit would have nd<=1, contradicting nd_min(Lambda/W)>1. No freeness of the whole Lambda or of its quotient is used. This is exact retention in an acquired proper section, with no supplied short coefficient or capped-span oracle.

The ordinary canonical filtration is R'-stable by uniqueness and scalar-zeta isometry. Corollary9.9, with the primary's quantum (Sampler) contract, supplies the actual saturated lattice sections and a classical certificate, with zero-error failure. Its cost is

    exp(O(P^4 log^2(2n')+P^8)) beta^C,                   (Q1)

where C is absolute and beta is the written module/metric height. This follows from log m_*=O(P^2 log(2n')+P^4) in Theorem A and the squared-log bound of9.9. Repetition and all failed calls are charged across a patch portfolio. Thus P=polylog(n') gives general quasipolynomial cost, not automatically the stricter log-squared exponent. The classical exactifier below remains available at larger numerical P when its stronger tube threshold holds.

The full-covolume inequality is sufficient, not necessary: one may compute the same prefix and accept whenever it is actually proper. Product-energy retention holds regardless of that sufficient test. Primary Lemma11.5(c) expresses this directly as retention of every x with nd(R'x)<=1; the free-orbit identity above supplies its concrete product criterion.

## 2. A thin rational tube gives an ordinary exact section

Let Lambda be an actual ordinary lattice of rank D with a positive INTEGRAL Gram H. Supply a rational subspace S of dimension r<D and positive rational squared bounds R^2 and epsilon^2, with epsilon<=R. A protected set consists of any lattice vectors v satisfying

    ||v||_H<=R,       dist_H(v,S)<=epsilon.

No enumeration or sampling of that set is required. Set L_0^2=2^(D+1) and assume the exact rational inequality

    R^(2r) epsilon^2 2^((D+1)(r+1)) < 1.                  (1)

There is a deterministic polynomial-bit algorithm returning a saturated rational section W of dimension at most r that contains EVERY protected vector. Here and below a section is recorded by its rational space and the actual intersection with Lambda.

Let P be the H-orthogonal projection to S; its entries are rational, obtained from any rational basis matrix V by P=V(V^tHV)^(-1)V^tH. Form the rational positive Gram

    K(x)=||Px||_H^2/R^2+||(1-P)x||_H^2/epsilon^2.         (2)

Run size-reduced LLL with reduction parameter3/4 on the actual lattice in this rational inner product. Let b_1,...,b_D be its integer basis, b_i^* its Gram--Schmidt vectors, and t the LAST index with ||b_t^*||_K^2<=2, or zero if there is none. Return the rational span of the first t basis vectors. A prefix of a full integer basis is already saturated; HNF may be used to record it against the original lattice.

Every protected vector has K-norm at most sqrt2. Its last nonzero integer basis coordinate, say j, gives ||v||_K>=||b_j^*||_K, so j<=t. Thus the prefix contains every protected vector. For i<=t, LLL gives ||b_i^*||_K^2<=2^(t-i)||b_t^*||_K^2. Together with the size-reduction coefficients of absolute value at most1/2, this bounds every prefix basis norm by the safe L_0=2^((D+1)/2).

If the prefix had r+1 independent vectors, their original H-volume would be at least1: its squared volume is a positive integer Gram determinant. Relative to H, the singular scaling factors of (2) are1/R on S and1/epsilon on its perpendicular. Since epsilon<=R, the product of the smallest r+1 factors is R^(-r) epsilon^(-1). Their K-volume is therefore at least1/(R^r epsilon), whereas Hadamard bounds it above by L_0^(r+1). This contradicts (1), proving t<=r. The argument applies even when the protected set is empty; the zero-dimensional output causes no exceptional branch.

Exact rational-Gram LLL uses polynomial bit work in D and the written Gram, subspace and squared radii. No algebraic Cholesky basis or denominator-size enumeration is needed. If R<1, integrality of H excludes every nonzero protected vector, so return the zero section immediately. For the remaining R>=1 case a sufficient dyadic precision has log(1/epsilon)=O(D(r+1)+r log(max(1,R))+1), with an extra explicit strict margin. Rational projection and reconstruction heights are polynomial in those data with a fixed exponent on original input height. This prices the precision of a GIVEN tube; the work needed to acquire a cover by such tubes is counted separately.

## 3. Marked closure and the exact binary determinant

Suppose also that Lambda has an integral finite-order isometry J, that S is J-invariant, and that J generates the coefficient ring action. Then (2) is J-invariant. Close the LLL prefix under a finite spanning set of powers of J. Every resulting generator still has K-norm at most L_0. If their span had dimension at least r+1, the same exterior/Hadamard argument using independent generators would contradict (1). Hence this closure also has dimension at most r and contains every protected vector. Exact integer normal forms acquire the actual intersection of its rational span with Lambda. Taking this final saturation does not change the proved rank or retention.

In particular let R'=Z[zeta_(2n')], K'=Q R', with n' dyadic, and use the orbit-SUM basis E_j of Sym^h_(K')(K'^2): E_j is the sum of all distinct tensor words with j second factors. The raw lattice is Lambda_h=direct_sum_(j=0)^h R'E_j, of ordinary dimension D=n'(h+1), with the INTEGRAL trace Gram

    ||sum_j v_j E_j||_H^2
       = av sum_j binom(h,j)|v_j|^2.                     (3)

Here av is normalized cyclotomic trace. Integrality follows from the integral coefficient-power trace pairing on R'; the binomial weights are integers. Pure word tensors have coordinates v_j=X^(h-j)Y^j and belong to this actual lattice. Scalar output multiplication by zeta is an isometry. Any K'-linear S has an invariant orthogonal projection. Closing the prefix by the n' scalar powers therefore gives a K'-linear exact section of ordinary rank at most r. One must not replace the orbit-SUM Gram by an averaged symmetric quotient Gram without charging its denominators.

For the QUANTUM processor, put P=h+1 and C_h=product_(j=0)^h binom(h,j). Let S have K'-rank r_0<P. Choose totally positive u,v in the maximal real subfield F' and define a K'-Hermitian anisotropic metric K by squared scales u along S and v perpendicular to S, followed by normalized trace. No ordering between u and v is needed here. Assume the protected tensors satisfy product_sigma K_sigma(tensor_sigma)<=2^m'; K-norm at most sqrt2 is one sufficient condition. The trace metric T=K/2 is rational, positive and zeta-invariant, and its ordinary covolume is EXACTLY

    covol_T(Lambda_h)
      = C_h^(n'/2) /
        [2^((n'/2)P) N_(F'/Q)(u^r_0 v^(P-r_0))].         (Q2)

The ordinary Gram determinant is the SQUARE of (Q2). To verify it, the original binomial trace Gram has determinant C_h^n'. At each of the n'/2 complex places the Hermitian determinant ratio is u_sigma^(-r_0)v_sigma^(-(P-r_0)); its contribution to the ordinary real Gram determinant is squared. Division by2 acts on n'P ordinary dimensions. Hence (Q2)>1 is an exact sufficient condition for the quantum processor to return a proper K'-linear section retaining all protected tensors. Its rank need not be bounded by r_0: properness alone supplies a binary equation. This uses the aligned product of the local errors, with one actual field metric, rather than a worst-place norm bound.

One may retain the full arithmetic of the same-word tensors. Acquire Gamma=span_(R'){Phi_h(y,Ay):y in the ACTUAL packed source} inside Lambda_h by the existing additive-translation value-module algorithm, using the O(h^2) downward closure of the two additive readings; the pinned binary-pullback note records this option. For independent readings Gamma has full K'-rank P, and its ordinary index I=[Lambda_h:Gamma] is computed by integer normal forms. Its Gram remains integral and scalar-zeta invariant, and it contains every protected tensor. Replacing Lambda_h by this ACTUAL module multiplies (Q2) by I. Thus the exact criterion is I times (Q2)>1, with the same field-rank quantum price and the acquired basis height charged. This uses the complete joint value module and its index, without replacing it by a saturation or separate column scales. If the readings instead have known identities, first work in their actual span and compute the determinant there; the raw binary formula is not asserted in deficient rank.

More generally one may supply ANY rational positive zeta-invariant metric with a certified protected-product bound at most1 and compute its actual determinant directly. Approximating separately chosen local metrics by a field metric is permitted when its height, positivity, protected-product slack and determinant are certified; (Q2) is not silently applied to an arbitrary approximation. The product-retention strengthening was independently supplied by the external collaborator and root; its free-orbit proof appears in Section1.

There is a stronger FIELD-rank test. Let S have K'-rank r_0 and let u,v be totally positive elements of the real subfield with 0<v<=u at every place. Use the rational trace metric whose local squared scales along S and its perpendicular are u_sigma=R_sigma^2 and v_sigma=epsilon_sigma^2. Assume every protected tensor has total norm at most sqrt2 in this metric; the corresponding local tube bounds are sufficient. The same LLL and marked closure have K'-rank at most r_0 if

    |N_(K'/Q)(u)|^r_0 |N_(K'/Q)(v)|
                    * L_0^(2n'(r_0+1)) < 1.             (3a)

Indeed choose k=r_0+1 independent marked generators if that rank is exceeded. Their original local Gram determinant is a nonzero totally positive algebraic integer. The product over the m'=n'/2 complex places of their original wedge volumes is therefore |N detGram|^(1/4)>=1. Local scaling gives a lower bound 1/product_sigma(R_sigma^r_0 epsilon_sigma) for the product of transformed volumes. Hadamard and AM--GM, using each generator's trace norm at most L_0, give the upper bound L_0^(m' k). Taking fourth powers gives exactly (3a). This uses one globally coupled section and field metric. In the uniform rational-scale case it reduces to

    R^(2r_0) epsilon^2 2^((D+1)(r_0+1)) < 1,             (3b)

which uses field rank r_0 instead of ordinary rank n'r_0. All norms, order tests and trace-Gram entries in (3a) are exact number-field data; independent local bounds are not assumed to be cheaply representable by u,v without acquisition.

## 4. Taylor and angular jets quantify the required root proximity

For a real inner-product space V, Phi_h(x)=x^(tensor h) has norm ||x||^h. Fix c and 0<=l<h. The osculating section S_l(c)=sym(c^(tensor(h-l)) tensor Sym^l V) contains every Taylor term of degree at most l in Phi_h(c+v). For ||v||<=delta and ||c||<=C,

    dist(Phi_h(c+v),S_l(c))
       <= binom(h,l+1) delta^(l+1)(C+delta)^(h-l-1).      (4)

Indeed expand the tensor power. Its tail is bounded by sum_(j>l) binom(h,j) C^(h-j)delta^j, and binom(h,j)<=binom(h,l+1)binom(h-l-1,j-l-1) gives (4). Written jet generators or their projections into a declared feature dictionary are obtained by exact derivatives and linear algebra, with every stored coordinate charged.

For the binary lattice (3), take a NONZERO c in K'^2. Then S_l(c) has K'-dimension l+1. At an embedding, write w=u+e with u parallel to c and e perpendicular. The symmetric terms with different e-degrees are orthogonal. If p=||e||^2/||w||^2, the exact squared tail is ||w||^(2h) times Pr[Bin(h,p)>l]. Since E binom(Bin(h,p),l+1)=binom(h,l+1)p^(l+1), a per-embedding angular bound p<=delta^2 yields

    dist_H(w^(tensor h),S_l(c))^2
       <= R^2 binom(h,l+1) delta^(2l+2),                 (5)

whenever ||w^(tensor h)||_H<=R. Zero embedding values are harmless. Different amplitudes and phases at different embeddings are permitted; the center c and section remain one actual K'-object. An aggregate physical error alone is not silently substituted for these per-embedding bounds.

Put D=n'(h+1), r_0=l+1, and choose a positive rational epsilon^2 at least the right side of (5), at most R^2. The stronger field-rank test (3b) gives the explicit sufficient strict condition

    (R^2)^(r_0+1) binom(h,l+1) delta^(2l+2)
                  * 2^((D+1)(r_0+1)) < 1.              (6)

With an explicit rational margin if necessary, the marked exactifier returns a proper K'-linear section containing ALL actual word tensors in this patch. Its K'-rank is at most l+1<=h, so exact nullspace computation gives a nonzero binary degree-h equation. This is an acquired section, not a preselected short coefficient. The Gram in (3) and a jet basis can be stored in polynomial numerical h,n' space: for example coefficients through order l of Phi_h(c+t v), for any v independent of c, give a jet basis by truncated univariate products. No ordered 2^h tensor space is constructed.

For P=h+1=polylog(n'), the quantum test (Q2) is weaker and suffices. With uniform scales u=R^2 and v=epsilon^2 it reads 2^P(R^2)^r_0(epsilon^2)^(P-r_0)<C_h. Substitution of (5) gives the explicit jet criterion

    2^P (R^2)^P
       [binom(h,l+1) delta^(2l+2)]^(P-r_0) < C_h,         (Q3)

with epsilon^2<=R^2 and a rational margin understood. It returns a section of K'-rank at most P-1, which is enough for the same exact equation and reader. The scalar roots at different embeddings may have different proximity bounds; the field-norm expression (Q2) prices them by their product when the corresponding u,v are acquired.

For this QUANTUM angular criterion, R^2 may even bound only the geometric mean of the local pure-tensor energies, rather than their trace mean. If A_sigma=||w_sigma||^(2h), the relative tail bound and epsilon^2>=R^2 binom(h,l+1)delta^(2l+2) give K_sigma(w_sigma^(tensor h))<=2 A_sigma/R^2. Thus product_sigma A_sigma<=(R^2)^m' implies the required product-retention bound. No separate amplitude-address enumeration is needed for that implication. The stronger ordinary trace-norm bound remains required in the classical LLL version.

## 5. Actual arithmetic, triangulation and equations

There is also a direct small-value route. Supply the ACTUAL lattice Gamma of functionals integer-valued on the actual feature source. Acquire Gamma intersect Ann(S_l(c)) by an integer kernel after clearing the rational constraint denominators; retain its known global feature identities separately. For any acquired nonidentity a in this intersection, Cauchy--Schwarz and (4) give an exact equation on every original patch word whenever ||a||_* times the displayed residual is strictly less than1. The dual norm is computed in the declared feature metric; rescaling a changes both its arithmetic and this norm and is charged. For a field-valued functional A with actual values in a known ideal J, use its operator norm into the normalized trace metric and the gap q_0(z)>=(N J)^(2/n') for nonzero z in J. Squared operator-norm times residual-squared below that gap forces the ENTIRE field value to vanish, not merely its trace. Coefficients at different embeddings are constrained by the same actual field-valued lattice.

The high-order accuracy budget is explicit. If R_1 bounds C+delta, the scalar condition is

    (l+1)log(1/delta) > log||a||_* + log binom(h,l+1)
                         +(h-l-1)log R_1.                (7)

An ideal gap subtracts its logarithm on the right. Increasing jet order changes both this power of delta and the acquired kernel dimension/metric; neither factor is dropped. The exactifiers above are alternatives that acquire a whole rational section before choosing its annihilator.

For a rational triangulation, suppose a polynomial feature map Psi has derivative norm at most M_1 and Hessian norm at most M_2 on the relevant domain. Suppose the feature values at each simplex vertex are within eta of a written rational S and the simplex diameter is Delta. Barycentric Taylor expansion gives dist(Psi(x),S)<=eta+M_2 Delta^2/2 on the simplex. A point within physical distance rho contributes at most M_1 rho more. These are computable coefficient/derivative bounds, and give an explicit epsilon for (1) or the arithmetic gap test. Higher jets can replace this second-order estimate. All vertices, cells, feature coordinates, derivative bounds and exact rational heights count toward the price.

A proper tensor section gives equations by ordinary finite linear algebra. After quotienting known polynomial identities, compute its annihilator and pull each row back through the written feature map. Tensor/Veronese coordinates span their declared feature space, so a nonzero annihilator outside the identity kernel gives a nonzero polynomial. For the binary space in (3), this is simply F(X,Y)=sum_j a_j X^(h-j)Y^j. Clearing its field denominators preserves the exact equation; no small-norm test is then required. If several views retain the SAME target, their exact sections or contracted images can be intersected. A cover by alternative patches instead branches over the patches, retaining at least one target branch. Local alternatives are not silently intersected.

## 6. A paid original-word reader and the primary section contract

For a concrete broad source, acquire an actual Gaussian basis of a marked lattice of ordinary dimension N=2p. Pack it into R' of the least dyadic degree n'>=max(N,8), using y=sum_(j<p) z_j zeta^j and padding the remaining Gaussian coordinates by zero. Keep the original inverse chart and ORIGINAL positive rational Hermitian metric q=z*H_0 z. Take w=(y,sigma y), sigma(zeta)=zeta^5. The Gaussian PID basis and padding are exact original-coordinate operations; no unknown word is supplied. For q<=B, the rational bound

    Q=2p tr(H_0^(-1)),      R^2=max(1,(B Q)^h)             (8)

is valid in (3): each of y and sigma y at every embedding has squared absolute value at most p||z||^2, and ||z||^2<=B tr(H_0^(-1)). Its bit length is polynomial in numerical h and the original written height. If p=1 use the fixed-dimensional original solve directly.

For p>=2 the two readings are independent, since the packed source contains the E-lines of1 and zeta. A nonzero binary equation is therefore not a global identity. For y nonzero, F(y,sigma y)=0 implies that sigma y/y is a K'-root of F(1,T). Process all at most h roots. For every root lambda, the kernel of sigma-M_lambda has E=Q(i) dimension at most1, because the ratio of two nonzero solutions is fixed by sigma. Intersect it with the ACTUAL padded source and pull back to the original integer lattice. Exact rank-at-most-two original SVP on each section supplies its least nonzero word. A minimum captured by a patch is captured by this finite list; additional valid original words cannot invalidate its minimality. Zero kernels, missing roots and all alternative patches are paid. The dense operator family A congruent to sigma modulo2+i in the pinned binary-pullback note admits the same reader with its separately acquired norm bound.

The primary algorithm also makes exact tensor sections internally: Construction22.10(e) updates J by intersecting ker(xi-z_ell chi). Proposition22.8(b) proves retention of a target flag line Y whenever deg_T Y+deg ell>log(Upsilon'')/2. Lemma22.15 establishes this inequality throughout that algorithm for its positive-H' target, and Proposition22.11 bounds the expected trials by16 rk Sigma. Proposition21.13 provides exact flag-cone recognition and subsequent original-submodule recovery. These are quantitative section/retention operations. The present quantum processor uses the certified final filtration of9.9 and its explicit norm/covolume retention proof, rather than assuming an original minimum satisfies an unverified internal positive-H' premise.

## 7. Cost and source scope

With numerical h and n' quasipolynomial in the original dimension, the binary lattice dimension D=n'(h+1), its binomial Gram, rational projections, LLL, marked closure, nullspaces, factorization and rank-two readouts have quasipolynomial dimension cost and a fixed polynomial exponent on original height. The stronger quantum covolume route has the separate rank price (Q1), quasipolynomial for h=polylog(n'). Tiny radii have their FULL binary precision charged in the written anisotropic metric. A supplied finite portfolio is processed at the sum of these costs, including every failed primary call. Acquiring or refining a triangulation also charges its actual number of cells and its field-coupled center data. Precision-bit affordability alone is not a cell-count assertion. The local processor succeeds on every supplied patch meeting its stated tube/jet inequality and retains every original word there; global exact SVP follows for a paid portfolio proved to contain an original minimum.

The exact section/equation and original-reader antecedents are [MIXED_TENSOR_LINE_PREPARATION](../../MIXED_TENSOR_LINE_PREPARATION.md), freshly FULL read without using its replay, SHA256 `0bd0696ad5f8af4ead73c1c2465345793475e92915691f3a61c153a40b97aa07`; and the separate [ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT](ACQUIRED_TENSOR_SECTIONS_BINARY_PULLBACK_AND_MOD_FIVE_READOUT.md), reviewed private precursor SHA256 `613ed854d27e9ca661d14548bab595aae41ba229615fd4d14db9b9617e2ed18e`, freshly FULL read. The latter supplies the actual Gaussian chart, complete contraction/identity scope and dense mod-five family. The [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), reviewed extracted text SHA256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`, was freshly read at Definition9.3, Theorem A and full9.9, the operative prefix clauses of Section11, the full operative21.13 and22.6–22.15 passages for the precise claims above; its quantum sampler contract is inherited and a fresh full-paper proof audit is not asserted. The elementary LLL inequalities used in Section2 are displayed in its proof. No full-sphere bank exclusion is a hypothesis of this construction.

Reviewed private precursor: SHA256 `7bbde3181034bc119c3353147472b807f724800ed0e8eeb74ad72b65b2639f59`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed precursors; linked published versions retain their recorded proof scope.

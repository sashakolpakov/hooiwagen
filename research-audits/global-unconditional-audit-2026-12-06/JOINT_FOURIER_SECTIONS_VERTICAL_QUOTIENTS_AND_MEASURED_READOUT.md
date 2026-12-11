# Joint Fourier sections: vertical quotients and measured original readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This is an exact reduction after an actual joint canonical section has been acquired. It applies in the joint-only regime; no individual scalar reader is assumed to pass. It computes the original projected ideal and a least-lift metric while retaining every integral correction. A complete original reader is available under an additional measured determinant gate. No lower bound for that gate's probability is established.

## 1. The actual source and acquired section

Let K be a dyadic cyclotomic field of degree n, R its ring of integers, and q0 the normalized-trace coefficient metric. Let V=A^(-1) contain R, write Q=(N A)^(1/n), and retain the actual original rational metric and scalar transport on V. For written a=(a_1,...,a_m) in K^m, form

    Gamma_a={(u,v): u in V, v-a u in R^m},
    q(u,v)=q0(u)+rho q0(v),        rho>0 rational.

Suppose the complete canonical prefix through squared slope E>0 has K-span W. This is a saturated actual section W intersect Gamma_a. A fixed original first x is captured if its actual centered joint tag (x,y) belongs to this section and has q(x,y)<=E. The joint Fourier theorem supplies that event with omission at most beta plus its charged implementation errors. No capture flag is assumed.

If W has zero first projection, record a structural miss. Otherwise the first projection is K, since the source is unary. All subsequent constructions are exact and are performed regardless of whether capture actually occurred.

## 2. Remove the actual vertical kernel

Define the K-subspace

    E0={v:(0,v) in W},

and let P be the Hermitian orthogonal projector onto E0^perp in the output coefficient metric. Put k=dim_K E0 and d=m-k. Choose any (1,v0) in W and set t=P v0. This is independent of the choice. Then

    W={(u,v): P v=t u}.

The actual vertical lattice and projected output lattice are

    Z=E0 intersect R^m,             D=P R^m.

Both are computed by rational field linear algebra and ordinary integer normal forms. D is discrete because P is rational over K. It is the actual orthogonal quotient R^m/Z, not an abstract cubic module selected for convenience. Therefore

    covol(D)=1/covol(Z).

These covolumes use q0 on the corresponding real subspaces. Since Z is a sublattice of the ordinary integral coefficient cube, its Gram determinant is an integer and covol(Z)>=1 when Z is nonzero. The zero-dimensional covolume is one.

Quotienting Gamma_a by (0,Z) gives exactly

    Gamma'={(u,z):u in V, z-Pa u in D},
    q'(u,z)=q0(u)+rho q0(z).

Its squared normalized determinant is

    g(Gamma')=
      (rho^d Q^(-2)/covol(Z)^(2/n))^(1/(d+1)).

Thus orthogonal projection contracts the noise, but its accompanying actual output lattice must also be retained. Replacing D by R^d would discard the covolume and congruence costs.

## 3. Exact original ideal and least-lift metric

The projection of W intersect Gamma_a is exactly

    C={u in V:(t-Pa)u in D}.

Indeed any actual member projects to such a u. Conversely, if the displayed condition holds, choose z0 in R^m with Pz0=(t-Pa)u. Then v=a u+z0 satisfies P v=t u and gives a member of W intersect Gamma_a. This proof includes all integer wraps and proves sufficiency, not just a family of necessary scalar congruences.

C is an actual nonzero fractional ideal. It can equivalently be computed by projecting an ordinary basis of W intersect Gamma_a. Its index in V and equality C=V are exactly decidable. If captured, x belongs to C. Hence a measured C properly contained in V is a genuine single-step original ideal cut. Repeated first-retaining descent still requires its own probability and branch budget.

Among real lifts in W of u, the unique least-norm output is t u. The induced positive unary metric is

    q_H(u)=q0(u)+rho q0(tu)
          =av(tau u bar(u)),
    tau=1+rho sum_i t_i bar(t_i).

For a captured tag, q_H(x)<=q(x,y)<=E. The least real lift need not itself satisfy the integer congruences: integrality is encoded separately and exactly by C. No claim of a free integral minimizer in a vertical fiber is made.

There is also a canonical interpretation. All canonical scales of the acquired prefix are at most sqrt(E); by duality the same upper bound holds for every quotient of that prefix. Its quotient by (0,Z) has native rank one and is therefore ordinary semistable, with the induced lattice and metric precisely (C,H). The remaining quotient is Gamma_a/(W intersect Gamma_a), whose least canonical scale is greater than sqrt(E). Consequently the canonical prefix of Gamma' through E is exactly the rank-one graph {(u,tu):u in C}. This gives the quotient description without another canonical call, but it does not by itself improve the original ideal C.

## 4. A complete measured original-word gate

Use the established arbitrary-weight unary origin-ball theorem from [Affine and projective balls from skipped Frobenius steps](../dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md): it lists every word through squared radius (14/5)g_H(C), with its stated bounded-error strict quasipolynomial clock. This is an operative import here; its interpolation construction is not reproved.

The sufficient measured condition is

    E <= (14/5) g_H(C),
    g_H(C)=(N C)^(2/n) GM(tau).

For rational data it is checked exactly as

    E^n <= (14/5)^n (N C)^2 N(tau).

When it passes, run that complete reader on the actual C,H. Transport the resulting words to the original source, discard zero, verify membership, and compare their unchanged original objective. On a captured branch the complete list contains an original first. On a noncapturing branch it may contain only nonminimum words or be empty; no successful-capture test is inferred.

This gate remains meaningful when C=V. It then uses a newly acquired scalar metric on the same ideal, obtained by eliminating the vertical directions of the joint section. It is not obtained by asserting that separately available marginal readers were neutral. The usual cofactor AM-GM lower bound remains applicable to this metric and is not removed by taking a quotient.

If an experiment's fixed-first omission is at most beta_total and a source-computable event G is measured, then

    Pr(G and fixed-first capture) >= Pr(G)-beta_total.

G may be the proper-ideal test or the complete-list determinant test. This permits the previously proved calibrated-filter machinery when its measured rate passes the corresponding threshold; it does not establish such a rate on every source.

## 5. What an annihilator scalar actually supplies

If E0^perp is nonzero, let ell:E0^perp -> K be a computed nonzero field-linear functional and set b=ell P. If E0^perp is zero, this scalar extraction is omitted. The captured scalar is

    z=b y=(b t)x,
    z-(b a)x in J_b,            J_b=b R^m.

J_b is an actual computed fractional ideal, not automatically R. If M_b is a certified rational upper bound for max_sigma ||b_sigma||^2, the total-noise bound gives q0(z)<=M_b B. The scalar is not recentered in this derivation, so no additional wrap is silently discarded. Rescaling b changes its image ideal and its noise bound together.

Several scalar conditions of this kind may be weaker than the full vector condition (t-Pa)u in D because separate image ideals do not encode compatibility between the rows. The formula for C in Section 3 preserves that compatibility exactly. A claim of a new smaller-noise scalar reader must therefore pay J_b and its metric, or retain the full projected lattice D.

## 6. Cost and scope

At fixed native rank and fixed m, canonical section bases have the already proved polynomial original-height encoding. The exact field projectors, ideal preimages, HNF calculations, covolumes, tau and integer-power comparisons above have polynomial cost in those written data. Supplied phases and all finite accuracies are included in that data. The optional complete-ball call adds its native-rank-one strict QP clock and an explicitly allocated completeness error. Every false section, improper ideal, failed determinant gate and empty list is paid.

The all-input joint retention theorem supplies a fixed-first capture event at its determinant gate. The new operations here extract its exact original ideal and the corresponding least-lift unary metric, including the vertical quotient determinant. They do not provide a universal positive rate of proper ideals or complete-list gates. They also do not replace the actual centered joint law by independent physical offsets.

Dependencies are the [stacked-scalar proof](STACKED_SCALAR_FOURIER_OUTPUTS_AND_SHARED_WORD_NEUTRALITY.md), the [canonical-adapted frame proof](DETERMINISTIC_QUADRATIC_ROUNDING_AND_CANONICAL_ADAPTED_FRAMES.md), [Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and [Chapter 35](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) for the exact canonical and quotient contracts, and the explicitly linked unary origin-ball reader. [Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md) develops the compact joint-retention formation theorem.

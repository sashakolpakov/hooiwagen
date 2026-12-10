# A prescribed dyadic shell with an exact acquired value-module gain

Research audit, 10 December 2026. The new prescribed-shell theorem guarantees occupancy on every canonical unitary ideal. Here an elementary calculation on the FREE source proves that restricting to its actual finite shell can enlarge coefficient arithmetic even after quotienting by the real grade equation. The complete linear value module is acquired by two explicit shell words and their root rotations. This is a control for the source distinction, not a new growing-minimum family or a general shell-acquisition theorem.

## 1. Source and exact answer

Let n>=16 be a power of two, K=Q(zeta_(2n)), R=Z[zeta], pi=1-zeta, and q0(x)=Tr(x bar(x))/n. Put

    t=n/4,       B=n/8=t/2,       M=pi^(t-1)R,
    S={x in M:q0(x)=B}.                                    (1)

The power basis 1,zeta,...,zeta^(n-1) is orthonormal for q0. Thus q0(sum z_j zeta^j)=sum z_j^2 for integer coefficients z_j. We prove

    span_Z S=span_R S=pi^t R.                              (2)

Consequently, for the K-valued linear feature x, the complete R-valued coefficient duals are

    Gamma_M=M^-1=pi^(-(t-1))R,
    Gamma_S=pi^(-t)R,       [Gamma_S:Gamma_M]=2.             (3)

These are complete actual value and coefficient modules, not a saturation or a natural submodule. The degree-one function space has no nonzero identity on the full real sphere q0=B; hence the grade-equation quotient does not account for the gain in (3).

## 2. An exact parity bound on the free source

Normalize the dyadic valuation by v_pi(pi)=1, so v_pi(2)=n. Suppose x in M has exact valuation t-1. In R/(2), let X denote the residue of zeta. As n is dyadic,

    R/(2)=F_2[X]/((1+X)^n),
    x modulo (1+X)^t=(1+X)^(t-1)=sum_(j=0)^(t-1)X^j.

The first equality in the second line uses the exact valuation and the residue field F_2. The second is the binomial identity for the power-of-two integer t. Also (1+X)^t=1+X^t, so reduction modulo this polynomial groups the n=4t power-basis coefficients into t classes modulo t. It follows that, for every 0<=r<t,

    z_r+z_(r+t)+z_(r+2t)+z_(r+3t)=1 modulo2.

At least one INTEGER coefficient in each disjoint group is odd. Therefore q0(x)=sum z_j^2>=t. Since B=t/2<t, no point of S has valuation t-1. Every point of S lies in pi^t R. This proves the containment from left to right in (2).

The use of integer global coefficients is essential. Local membership in R_2 gives 2-adically integral coefficients, not ordinary integer coefficients with real square at least one when odd. A nonprincipal canonical fractional ideal can have odd-denominator fractional power-basis coefficients. The preceding energy lower bound cannot be transported to such an ideal merely from I_2=R_2.

## 3. Two actual words give equality

Define the following explicitly written elements:

    a=1-zeta^t,
    f=sum_(j=1)^(t/4-1) zeta^j(1-zeta^(2t)),
    x_+=a+f,       x_-=a-f.                                (4)

When n=16 the sum is empty and both words equal a. Otherwise the supports {0,t} and {j,j+2t}, for 1<=j<=t/4-1, are mutually disjoint. Every nonzero coefficient is +1 or -1. Hence

    q0(x_+)=q0(x_-)=2+2(t/4-1)=t/2=B.

The element a generates pi^t R: its field norm is 2^t and its dyadic valuation is t, with no odd-prime divisor. Each term of f has valuation 2t. Thus both x_+ and x_- have exact valuation t and belong to S. Their R-generated ideal has dyadic valuation t. At any odd prime, their sum 2a is a unit, so they cannot both lie in that prime. Therefore

    Rx_+ + Rx_-=pi^t R.

This proves equality for the R-span in (2). The shell S is stable under multiplication by zeta, which preserves both M and q0. Its Z-span is therefore an R-module. More concretely the at most 2n words zeta^j x_+,zeta^j x_-, 0<=j<n, all lie in S and already generate the ideal in (2) as an ordinary lattice. This proves the Z-span equality with actual generators and no enumeration of the rest of the shell.

For comparison, M contains a of grade2, and contains no grade-one word: the grade-one words of R are exactly the signed power-basis elements, which are dyadic units. Thus mu(M)=2 for every n>=16. Although the prescribed B=n/8 grows, this control is not a growing-minimum family.

## 4. Degree and acquisition prices

The ideal M, the elements (4) and their at most 2n root rotations are written by polynomial field arithmetic and ordinary HNF in numerical n. Their displayed power-basis coefficients have constant bit size. The change to an ideal basis and the powers pi^(t-1),pi^t have polynomial bit height. Equations (2)-(3) therefore give a complete polynomial-cost acquisition of this particular finite shell's linear module, including actual value generators. No shell point, minimum or local witness is supplied externally.

There is also an exact one-column power consequence. For every positive numerical h,

    span_R{x^h:x in S}=pi^(th)R,
    {c in K:c x^h in R for every x in S}=pi^(-th)R.         (5)

Indeed every shell point is in pi^t R, while the ideal generated by x_+^h,x_-^h has local valuation h times the minimum of the valuations of x_+,x_-. It is therefore pi^(th)R. This is the usual local-valuation power-ideal argument. The corresponding unbounded-source coefficient lattice is pi^(-(t-1)h)R, so the exact index gain is 2^h. Numerical h and the O(nh) coefficient heights of the field powers are charged; this is not a log-degree acquisition claim. Equation (5) is an R-value statement and is not asserted to identify the entire ordinary Z-value module of the power feature.

The gain alone does not create a vanishing relation: every nonzero scalar multiple c x^h is nonzero at every point of the nonempty shell. A larger bank requires its own actual arithmetic and useful relation. No passing coefficient, joint/Taylor gate or new original reader follows just from the index in (3) or (5).

## 5. Why the existing grade quotient does not automatically acquire this module

The published energy-shell/Fermat and conditional-grade-sphere contracts acquire coefficient integrality on an UNBOUNDED residue source, and then take its ACTUAL image modulo the real sphere identity q-B. They explicitly do not identify that image with the complete coefficient dual of the finite set of global shell words.

The present linear example makes the distinction exact. Any nonempty source in M specified by finitely many congruences modulo odd integers contains a coset x_0+dM for an odd d. It is dense in M_2. The R-value ideal generated by its linear values consequently has dyadic localization M_2, and its linear coefficient dual has localization pi^(-(t-1))R_2. The complete finite-shell dual in (3) has the strictly larger localization pi^(-t)R_2. Since quotienting the LINEAR function space by q0-B has zero kernel, taking that quotient cannot supply the missing dyadic division. This comparison concerns that declared linear bank; a larger bank with radial lifts must be evaluated separately and is not excluded by it.

For a general canonical unitary I, the prescribed-shell theorem supplies a positive count at B=n/8 in pi^(n/4-1)I, not a list of its values or a basis of their value span. The complete finite-shell module for a written bank would require its ACTUAL evaluation kernel and actual integer image. Additive-source translation acquisition applies to the entire affine lattice, and the residue-source/Fermat routine applies to its unbounded congruence pieces; neither stated contract accepts the exact finite shell as an already acquired affine source. The real-sphere Gram detects real-sphere identities, which need not exhaust polynomial identities on its finite integral points. The parity theorem alone does not fill in these missing value generators. This is a limitation of the present composition, not a proof that another arithmetic acquisition algorithm cannot do so.

There is an additional original-target guard. For canonical I, the prescribed sublattice has squared determinant scale 2^[2(n/4-1)/n], so its occupied normalized cap is still of order n. Its guaranteed word is an original I-word, but an original shortest word need not lie in that sublattice. The shell theorem improves a known occupied target and upper cap; restricting to it alone is not an unconditional minimum-retaining reduction. Transporting this sublattice back to I changes the invariant metric and the selected physical feature bank, which must be written explicitly before applying any joint or Taylor comparison.

The external source is [A prescribed dyadic shell on every canonical unitary ideal](https://github.com/sashakolpakov/hooiwagen/blob/3dd280dc999f77b904b71aed442b9a870bdf880e/research-audits/dyadic-single-row/A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md), SHA256 `2d76c7d1097ffd00372ab8a8b7229c65465b097efea9cbc6765095533bce3876`, pinned to an immutable published commit. Its modular/Fricke proof has a separate analytical review; no numerical fixtures were used here, and the elementary free-source calculation above does not depend on that imported modular proof. The directly operative distinction is already explicit in [Energy-shell quadric divisions and Fermat transfer](ENERGY_SHELL_QUADRIC_DIVISIONS_AND_FERMAT_TRANSFER.md), SHA256 `b8a3cce352df22909576724379519be5f3fb28474b9a0f519612c44425bbd260`, and in the retained [exact conditional-dual](EXACT_CONDITIONAL_DUALS_FROM_FERMAT_MASKS.md) and [conditional-grade-sphere](CONDITIONAL_GRADE_SPHERE_GRAM.md) contracts. These are source-scope antecedents, not new acquisition algorithms.

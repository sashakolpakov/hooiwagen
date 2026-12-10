# The repaired binary offset bank under every correlated penalty

Analytical formation test, 10 December 2026. Root proposed computing the exact offset-difference ideal and extending the auxiliary-Hermite determinant bound to the first canonical slope. The Socratic peer and proof auditor independently checked these steps. The result below rules out the specified full-sphere determinant and first-slope gates for this particular acquired rank-two bank, even when the penalty readings are correlated with the original word. It does not rule out other equations, coefficient metrics, references, or cap-specific arithmetic.

## 1. The exact bank and the statement

Let K=Q(zeta_(2n)), n>=8 dyadic, R=O_K, pi=1-zeta, m=n/2 and h=m+1. Write sigma(zeta)=zeta^5. Let I be a written nonzero fractional ideal satisfying v_pi(I)=0. This includes every canonical unitary ideal I bar(I)=R. Give I any positive rational invariant metric

    q_alpha(x)=Tr_(K/Q)(alpha x bar(x))/n,  alpha in K^+ totally positive.

Write av(a)=Tr_(K/Q)(a)/n and q0(z)=av(z bar(z)); thus av and the squared norm q0 are distinct operations.

The original ordinary Gram is retained. Its squared determinant scale is

    g=detGram(I,q_alpha)^(1/n)=N(I)^(2/n) N_(K/Q)(alpha)^(1/n).

Here N(I)>0 is the rational ideal norm, equal to its covolume in the q0-orthonormal power-basis chart. Fix k>=1, written roots of unity b_1,...,b_k in R, an arbitrary written rational k-by-n matrix E in an actual I-basis, and written rational M,B>0. Require B to contain an original minimum. On the ACTUAL source I direct-sum Z^k use

    X=x,   Y=sigma(x)+sum_i b_i t_i,
    Q_E(x,t)=q_alpha(x)+M||t-E x||^2,
    C=B+Mk/4,   N=n+k,
    F_c(X,Y)=c_0 X^h+c_1 X Y^m.                             (1)

The bank has projective R-rank two and downward closure 3h-1. Let Gamma be its COMPLETE R-valued coefficient lattice on this unbounded joint source. It is independent of E,M,B. Let H_E be the normalized mean of q0(F_c) on Q_E=C, and let

    kappa=binom(N+h-1,h),
    s=C^h / product_(j=0)^(h-1)(N+2j),
    A_w=s h! n^h/g^h,      B_w=s n m! (k/M)^m/g.             (2)

If nu_1 is the first canonical normalized covolume of (Gamma,H_E), then

    nu_1^2 >= min(A_w,B_w),
    kappa A_w >= (nB/(2g))^h,
    kappa B_w >= (nB/(2g)) (h/m)^m (k^2/8)^m.               (3)

Since B/g>=1, both right sides in (3) exceed one when k>=3. Thus the strict first-slope gate kappa nu_1^2<1 fails for EVERY E and M>0 in (1) when k>=3. The whole-determinant gate fails even for k>=1, by the additional bound (8) below. In particular k=ceil(log n), with either the natural or base-two logarithm, satisfies k>=3. The matrix E may be chosen from any of the polynomial parameter families in the metric-search companion; no property of that family can evade these bounds. This statement uses gamma=1 and the displayed root-unit offsets.

## 2. The actual offset-difference ideal

Fix any one offset b=b_i and put

    J_2=span_R{ x[(sigma(x)+b)^m-sigma(x)^m]:x in I },
    H_+=sigma(I)+R.

There is an exact ideal equality

    J_2=I H_+^(m-1).                                       (4)

Here is a placewise proof, not a factoring algorithm. At an odd prime ideal P put a=v_P(I), d=v_P(sigma(I)). The dyadic integer m is a unit at P.

If d<0, choose x having the minimum ideal valuation at P and sigma(x) having valuation d. In `(y+b)^m-y^m` the term m b y^(m-1) has uniquely least valuation (m-1)d; every term with smaller y-degree has larger valuation. If d>0 the constant term b^m is a unit. If d=0, choose sigma(x) congruent to -b modulo P; the difference is then congruent to -(-b)^m, a unit. Choose x at its minimum valuation at P as well. Thus the minimum value valuation is a+(m-1)min(d,0) in all three cases; no residue-field-size estimate is needed.

These simultaneous choices are legitimate. If sigma^-1(P)!=P, choose the source components at these two places independently and use local CRT. If sigma fixes P, its local automorphism maps the ideal to itself and permutes its unit residues; in the d=0 case it permits exactly the required residue -b. Global I is dense in its finite local completions, so each specified finite-precision minimum is attained by an actual global source word. The reverse valuation inequality follows immediately by expanding the same polynomial.

At the unique dyadic place, I tensor Z_2=R tensor Z_2 by hypothesis. Choose a local source point x=1, or an actual x in I sufficiently close to it; it need not be the global element 1. All roots of unity reduce to one modulo pi. Hence `(1+b)^m-1` is a pi-unit, and the local value ideal is R_2. Both sides of (4) are also R_2. This proves (4) at every place.

The exact ideal in (4) is acquired without factoring: apply sigma to a written ideal basis, take the ideal sum with R, and use ideal multiplication/HNF to the numerical power m-1. All these operations have polynomial cost in n,m and original written height.

For every c in Gamma, subtract its values at (x,e_i) and (x,0). Their first columns cancel, giving c_1 J_2 subset R. The kernel of the second-coordinate projection of Gamma is exactly I^(-h) in the first coordinate: span_R{x^h:x in I}=I^h, since at each prime an actual ideal element attains its minimum valuation. Consequently

    projection_1(Gamma) subset J_2^-1,
    Gamma intersect (K direct-sum 0)=I^-h direct-sum 0,
    covol_q0(Gamma) >= N(I)^[-(h+1)] N(H_+)^[-(m-1)].        (5)

The projection notation in (5) refers to the coefficient c_1. The covolume is in the orthogonal q0 product on K^2. It is the product of the kernel and actual projection covolumes; an arbitrary overmodule is not substituted. Full equality for the projection or for Gamma is NOT needed. Since H_+ contains R, N(H_+)<=1. This is the arithmetic input to the metric bound.

## 3. A surviving auxiliary Hermite component

In the Gaussian model of the joint sphere, write u=t-E x. Then x has covariance given by q_alpha, u consists of independent real Gaussians of variance 1/M, and x,u are independent. At an output embedding eta,

    X=x_eta,   Z=(sigma(x)+sum_i b_i(E x)_i)_eta,
    W=sum_i (b_i)_eta u_i,
    E|X|^2=n/alpha_eta,   E|W|^2=k/M.

No independence of X and Z, circularity of W, or bound on E is required. The component of X(Z+W)^m of auxiliary Hermite degree exactly m is X:W^m:. All other terms have lower auxiliary Hermite degree, and X^h has auxiliary degree zero.

For completeness define :W^j: by the formal generating series `exp(t W-t^2 E[W^2]/2)=sum_j :W^j: t^j/j!`. Gaussian moment generation gives `E[:W^m: conjugate(:W^m:)]=m!(E|W|^2)^m`; the same calculation makes it orthogonal to every polynomial in u of degree below m. This holds for a complex linear form in real Gaussians even when E[W^2] is nonzero. Independence from x therefore proves

    H_E(c) >= b av(alpha^-1 c_1 bar(c_1)),
    H_E(c_0,0)=a av(alpha^-h c_0 bar(c_0)),
    a=s h! n^h,        b=s n m! (k/M)^m.                   (6)

The equality for the first column uses properness of each individual X embedding. The scalar s in (2) is the common real Gaussian-to-sphere factor in dimension N, since both columns have total joint degree h.

There is also a Schur-complement statement. At each output embedding, the first diagonal entry of the 2-by-2 Hermitian coefficient block is a alpha_eta^-h. After orthogonal projection off X^h, the second column still contains X:W^m:, so its residual norm is at least b alpha_eta^-1. Thus in the standard R^2 coefficient chart

    detGram(H_E) >= (a b)^n N_(K/Q)(alpha)^[-(h+1)].         (7)

This argument does not assume that the complete coefficient Gram is diagonal. Correlation through E can change its off-diagonal term but cannot remove the top auxiliary component.

## 4. Lines, full rank and the first canonical slope

For any fractional ideal A and totally positive beta, the normalized squared covolume of `(A,av(beta z bar(z)))` is `N(A)^(2/n) N(beta)^(1/n)`. Apply this exact determinant identity to actual coefficient submodules.

A rank-one R-submodule on which c_1 is nonzero injects under that projection into an ideal contained in J_2^-1. Equation (6) and ordinary determinant domination give its normalized squared covolume at least

    b N(alpha)^(-1/n) N(J_2)^(-2/n)
      = B_w N(H_+)^[-2(m-1)/n] >= B_w.

A rank-one submodule with c_1=0 lies in I^-h and has scale at least A_w. For rank two, (5), (7), and the integer index of a submodule in Gamma give scale at least

    sqrt(A_w B_w) N(H_+)^[-(m-1)/n] >= sqrt(A_w B_w).

All statements use actual integer-module covolumes. No Gram-content monotonicity or equality between the actual coefficient lattice and a natural direct sum is assumed. The canonical first term is R-stable because the metric is invariant under OUTPUT multiplication by zeta. Its R-rank is one or two, so these bounds prove the first inequality in (3).

It remains to price the universal evaluation constant. Put `P_N=product_(j=0)^(h-1)(N+j)/(N+2j)`, so P_N>=2^-h and kappa*s=C^h P_N/h!. Then kappa A_w=(nC/g)^h P_N, giving (3). Also

    kappa B_w=(n/(h g)) C^h (k/M)^m P_N.

For all positive M the function `(B+Mk/4)^h M^-m` is minimized at M=4mB/k, where C=hB. Substitution and h=m+1 give the last bound in (3). This is an elementary real minimization used only to prove a uniform inequality, not an unpriced parameter search.

Finally B/g>=1: for every nonzero x in I, the positive integer `[I:xR]=|N_(K/Q)(x)|/N(I)` is at least one, and AM--GM over embeddings gives `q_alpha(x)>=g [I:xR]^(2/n)>=g`. A cap containing a minimum therefore has B>=g. When k>=3 the right side of the last inequality in (3) exceeds one, as does (nB/(2g))^h.

For the whole-determinant test one can retain every k>=1. The rank-two bound above and P_N>=2^-h give

    kappa nd(Gamma,H_E)^2
      >= (nB/g)^((m+2)/2) k^m / [2^(m+1) sqrt(m+1)] >1.    (8)

Indeed put z=Mk/(4B)>0. The inequality `(1+z)^m>=2^m z^(m/2)` shows `C^h(k/M)^(m/2)>=B^((m+2)/2) k^m`; combine this with `sqrt(m!/h!)=1/sqrt(h)`. At B/g>=1 and k>=1, the displayed lower bound is at least `m/sqrt(m+1) (m/2)^(m/2)`, which exceeds one for m>=4. This proves the whole-determinant exclusion without asserting the first-slope conclusion for k=1 or k=2.

## 5. Acquisition, root count and exact limits

The bank remains affordable: h=n/2+1, two R-columns and downward closure 3h-1 give polynomial numerical-degree whole-source acquisition; ordinary dimension is 2n. Its nonzero ratio equation is c_0+c_1 lambda^m=0. When both coefficients are nonzero, a K-root set is empty or has exactly gcd(m,2n)=m roots; zero/single-column cases are handled separately. The complete original reader has rank at most k+2 per root in the unary composition. This lower bound is not a reader obstruction or an excessive-column argument: it concerns the actual arithmetic and metric of its proposed equation supplier.

The reference in (1) still retains every original cap word by nearest-integer rounding, and the X factor still removes the auxiliary-only endpoint obstruction. Those positive facts do not make the displayed gates feasible. The theorem applies to all rational E, hence to any paid finite or real-parameter portfolio of the stated row-scaled reading frames, and to all M>0. It covers canonical unitary growing-minimum inputs and, more generally, every dyadic-unit ideal with any invariant weight. It does not cover a changed source arithmetic restricted by a cap or extra affine conditions, different offsets, gamma!=1, a different bank, a smaller reference, or a sharper separately proved evaluation constant in place of kappa.

An optional dyadic-normalizing field-chart change can make a general written ideal dyadic-unit, but also changes what the displayed feature bank means in the original field coordinates. It must be declared and charged; this note does not silently infer the same inequality for the original unnormalized bank.

The direct interfaces are the fully reviewed unary joint79 (`fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`), fixed-rank companion84 (`30eb01489eda857ac267ae5e09f2cdf4cbbe0081297307be7a1aab4b1b9d8955`) and fixed-arithmetic metric-search83 (`2131d9c2ecd312f3acc171c13094fbe32eea02f1ed38bd5adb8a213a0ce521dd`). Exact power ideals use the elementary valuation argument already recorded in the sparse-power38 note (`f336ee141aecd04a6dd0d7ce7988cd9deb05bd908ac65a424f4b0bd4c2b57c34`). The canonical first-term acquisition and R-valued zero-prefix rule retain their published contract.

Related bundled sources: [sparse binary power ideals and torsion root refinements](SPARSE_BINARY_POWER_IDEALS_AND_TORSION_ROOT_REFINEMENTS.md), [joint integer offsets and perturbed binary equation readout](JOINT_INTEGER_OFFSETS_AND_PERTURBED_BINARY_EQUATION_READOUT.md), [fixed rank diagonal joint offsets and original word readout](FIXED_RANK_DIAGONAL_JOINT_OFFSETS_AND_ORIGINAL_WORD_READOUT.md), [fixed arithmetic real parameter search for joint offset equations](FIXED_ARITHMETIC_REAL_PARAMETER_SEARCH_FOR_JOINT_OFFSET_EQUATIONS.md).

Provenance: the reviewed private precursor has SHA256 `d4ce2fa94f22b9f2e3be2500a1a014af939ed49c879209f8899946266206d21e`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.

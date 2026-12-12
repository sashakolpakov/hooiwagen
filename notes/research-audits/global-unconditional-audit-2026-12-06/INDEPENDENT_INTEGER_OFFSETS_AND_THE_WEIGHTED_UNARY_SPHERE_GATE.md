# Independent integer offsets and the weighted unary sphere gate

Analytical comparison, 10 December 2026. This concerns the joint-offset construction with ell=0. It compares the actual coefficient lattice and the exact four-form mean against the same unperturbed binary bank. It does not cover correlated offsets, noninvariant input metrics, other reference sets, or other polynomial banks.

## 1. Actual arithmetic and retained original words

Let K=Q(zeta_(2n)), n>=8 dyadic, R=O_K, sigma(zeta)=zeta^5, and let I be any written nonzero fractional ideal. Give it an arbitrary positive rational metric invariant under multiplication by zeta. In the field chart this is

    q_alpha(x)=Tr_(K/Q)(alpha x bar(x))/n,

for a totally positive alpha in K^+. No selfduality, unitary-ideal or free-ideal hypothesis is imposed. Fix gamma!=0 in K and written b_1,...,b_k in K. Set X=x, Y0=gamma sigma(x), and Y=Y0+sum_i b_i t_i for actual integer parameters t in Z^k.

Select a nonempty set S contained in {0,...,h}, h>=1, and use the same formal homogeneous polynomials

    F_c(X,Y)=sum_(j in S) c_j X^(h-j)Y^j.

Let Gamma0 be the complete R-valued coefficient lattice on I for (X,Y0), and Gamma1 the complete R-valued coefficient lattice on I direct-sum Z^k for (X,Y). Both are acquired by the already reviewed ordinary translation/value-image theorem, and the semilinear kernel argument proves full coefficient rank. Since t=0 is an actual source slice,

    Gamma1 is contained in Gamma0.                          (1)

This is an inclusion of the actual coefficient lattices, not a statement about a chosen short list. Adjoining free integer offsets cannot create additional coefficient divisibility in this comparison.

Choose a written positive rational cap B containing an original minimum, a written positive rational M, and a written rational C>=B. Use the base reference q_alpha=B and the joint reference q_alpha(x)+M||t||^2=C, with normalized spherical measures. The corresponding mean output metrics are H0 and H1. The joint cap retains every original word with q_alpha<=B by the actual lift t=0. In particular C=B is valid here; the general construction's larger C=B+Mk/4 is also covered. All integer offsets remain in the source arithmetic.

## 2. The Gaussian comparison is positive for every selected polynomial

Let x be the centered real Gaussian of covariance G_alpha^(-1) in the written ideal coordinates, and let epsilon_i be independent centered real Gaussians of variance 1/M, independent of x. A change from the ideal basis to the field changes no continuous distribution. At each complex embedding pair, the field Gaussian is circular, and different embedding pairs are independent. In the normalization above E|x_eta|^2=n/alpha_eta.

For a fixed output embedding eta, X_eta and Y0_eta=gamma_eta x_(eta sigma) are independent proper complex Gaussians. Indeed sigma is neither the identity nor complex conjugation, so these are different embedding pairs. Put v_X=E|X_eta|^2, v_Y=E|Y0_eta|^2 and W=sum_i (b_i)_eta epsilon_i. W need not be circular or have independent real and imaginary parts; it is independent of X_eta,Y0_eta.

The X phase kills every cross term between distinct selected exponents j. For each remaining diagonal term, properness of Y0 gives the exact identity

    E|Y0_eta+W|^(2j)
      =sum_(l=0)^j binom(j,l)^2 l! v_Y^l E|W|^(2(j-l))
      >=j! v_Y^j.                                         (2)

The term l=j gives the inequality. Thus, at this embedding,

    E|F_c(X,Y0+W)|^2
      =sum_(j in S)|c_(j,eta)|^2 (h-j)! v_X^(h-j)
                                    E|Y0_eta+W|^(2j)
      >=E|F_c(X,Y0)|^2.

Average over the n output embeddings to obtain the same inequality for q0(F)=Tr(F bar(F))/n. It holds for the whole real coefficient space, hence is a positive-semidefinite comparison of ordinary rational Grams. No general monotonicity of real Gaussian polynomial norms under covariance enlargement is assumed; the separate X phase and proper independent Y0 are essential.

## 3. Radial normalization and the evaluation constants

Put N=n+k and R_d(h)=product_(j=0)^(h-1)(d+2j). Exact Gaussian-to-sphere conversion for degree h and (2) give

    H1 >= (C/B)^h R_n(h)/R_N(h) H0.                       (3)

Use the full homogeneous-space evaluation constants kappa_d=binom(d+h-1,h), as in the joint theorem. Multiplying (3) gives

    kappa_N H1 >= A kappa_n H0,
    A=(C/B)^h product_(j=0)^(h-1)
                   [(N+j)(n+2j)]/[(n+j)(N+2j)] >=1.       (4)

The final inequality follows term by term from

    (N+j)(n+2j)-(n+j)(N+2j)=j(N-n)>=0.

Consequently the apparent reduction of the spherical mean from adding k dimensions is offset by the correct evaluation constant. This remains true at the sharper valid cap C=B. It applies to arbitrary numerical h and every selected subset S, including banks with a common X factor that vanish on all auxiliary-only source points.

## 4. Exact consequence for the first-slope equation test

For an R-lattice Lambda and positive invariant metric H, write delta1(Lambda,H) for the square of its first normalized covolume. Equivalently it is the minimum normalized squared determinant over nonzero saturated R-sublattices. Scaling the metric by kappa scales delta1 by kappa.

Metric domination increases the determinant on every fixed subspace. Moreover saturating a submodule in a larger lattice can only lower its normalized covolume. Apply these facts to (1) and (4):

    kappa_n delta1(Gamma0,H0)
       <=kappa_N delta1(Gamma1,H1).                        (5)

Thus a strict first-slope pass kappa_N delta1(Gamma1,H1)<1 implies a pass for the unperturbed bank. The new independent integer parameters do not improve this sufficient equation-formation test on the stated weighted unary full-sphere references. Likewise any individual coefficient satisfying a strict evaluation-norm bound in the joint metric also satisfies it in the base metric and is a valid base coefficient. This is not an assertion that every other algorithmic selector has identical outputs or cost.

The comparison does not invalidate the joint reader or its unconditional minimum-retaining cap. Those are separately proved. It identifies a case in which the arithmetic only becomes more restrictive and the correctly normalized metric cannot improve. For nonzero ell, the Gaussian reading becomes gamma sigma(x)+sum b_i ell_i(x)+W; its dependence on X generally destroys the phase orthogonality used above. This argument gives no inequality in that case, nor on an angular or affine reference.

## 5. A separate degree requirement from retaining the whole minimum orbit

This lemma allows nonzero ell and does not use the Gaussian comparison. Keep the original invariant unary metric and the same readings X=x, Y=gamma sigma(x)+sum b_i t_i. Suppose an actual joint reference contains an integer lift of EVERY original word through a cap B containing a minimum. The joint reference in the cited construction has this property. Assume a nonzero homogeneous binary field polynomial F vanishes at every eligible joint source point in that reference.

Choose an original minimum x_*. All n words zeta^i x_*, 0<=i<n, have the same grade and are Q-linearly independent, since multiplication by the nonzero field element x_* is invertible. For each choose one of its retained integer lifts. Every such lift gives a K-root lambda of F(1,Z). Its original projection lies in the rational image of

    (gamma sigma-M_lambda)x+sum_i b_i t_i=0,

which has dimension at most k+2. If s is the number of distinct K-roots that can occur, the span of their projected spaces has dimension at most s(k+2). It contains all n independent rotations. Therefore

    n<=s(k+2)<=h(k+2).                                    (6)

For the endpoint bank F=aX^h+bY^h with BOTH coefficients nonzero, the root count is zero or gcd(h,2n), giving the sharper necessary inequality n<=gcd(h,2n)(k+2). For the repaired bank F=X(aX^(h-1)+bY^(h-1)), h>=2, a nonzero original x permits division by X. Hence (6) holds with h replaced by h-1; with both coefficients nonzero, replace its root count by gcd(h-1,2n). If a coefficient is zero, handle the possible zero root or absence of roots directly rather than applying that nonzero-ratio count.

These are lower bounds on the numerical ratio degree or its actual field-root count, not on the selected coefficient-module rank. They can hold while the bank has rank two. They neither exclude quasipolynomial processing nor apply to a certificate required to capture just one unknown minimum, or to a proper sector reference that does not retain the full original minimum orbit. The minimum orbit is used only for this proof, not supplied to an algorithm.

Source scope: the joint theorem is [joint integer offsets and perturbed binary equation readout](JOINT_INTEGER_OFFSETS_AND_PERTURBED_BINARY_EQUATION_READOUT.md), SHA256 `fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`, independently FULL reviewed. The actual arithmetic and no-Phi slope interfaces retain their full prior reviews. Root suggested the weighted-metric extension and requested the separate orbit lemma; the proof auditor independently checked (1)-(5) analytically before this save. This is a scoped comparison, not a uniform impossibility theorem.

Provenance: the reviewed private precursor has SHA256 `3f30716214522d56c415aaaaf335486292b0c1cedfc15055471c6d96b0ab60ff`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.

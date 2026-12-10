# Conditional auxiliary means and exact one-quadratic images

Analytical companion, 10 December 2026. Root requested an exact comparison between the joint integer-offset bank and energy-corrected polynomials on the original source. This note proves the conditional-mean formula, a common integrality denominator, and the actual-image operation. It does not transfer a zero at an integer lift to the averaged polynomial, or assert a passing equation.

## 1. Joint source, measure and conditional law

Use the written data of [joint integer offsets and perturbed binary equation readout](JOINT_INTEGER_OFFSETS_AND_PERTURBED_BINARY_EQUATION_READOUT.md) (SHA256 `fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`). Thus I is an ordinary rank-n fractional ideal in K, q is the original positive rational form, ell:I tensor Q -> Q^k is written, M,C>0 are rational, and the actual source is I direct-sum Z^k. Write

    u=t-ell(x),       A x=gamma sigma(x)+sum_i b_i ell_i(x),
    Y=A x+sum_i b_i u_i,
    Qhat(x,t)=q(x)+M ||u||^2,        V=sum_i b_i^2 in K.       (1)

Assume k>=1. The reference measure is the normalized sphere measure on Qhat=C obtained by linear isometry from the ordinary Euclidean sphere. On the interior q(x)<C, the conditional law of u given x is uniform on the real (k-1)-sphere of squared radius

    R(x)^2=(C-q(x))/M.

The marginal nu of x is the normalized measure on q(x)<C with density proportional to `(C-q(x))^(k/2-1)` with respect to ordinary Lebesgue measure in an actual I-basis. In particular k=1 has an integrable boundary singularity and conditional law on the two points of a zero-dimensional sphere; k=2 gives uniform measure on the ellipsoid ball. This follows by sending x to G^(1/2)x and u to sqrt(M)u and splitting the usual Euclidean sphere. The shear t=u+ell(x) has determinant one. Boundary sets are immaterial for the integral identities. For k=0 there is no auxiliary integral: use the original q=C sphere and the original binary polynomial directly, not the ball-density formula.

For l>=0 put K_l=product_(j=0)^(l-1)(k+2j), with K_0=1. The standard sphere moment identity gives, for every multi-index beta,

    E[u^beta | x]=0 if some beta_i is odd;
    E[u^beta | x]=R(x)^(2l) product_i (beta_i-1)!! / K_l
                  if every beta_i is even and |beta|=2l.     (2)

The value (-1)!!=1 covers zero exponents. One elementary derivation writes a standard real Gaussian as independent radius and uniform direction: its even coordinate moments are the double factorials, and its radius has moment K_l. This argument also covers k=1.

## 2. Exact energy corrections and their metric meaning

Let F(X,Y) be any K-valued polynomial of total degree at most h, including a selected homogeneous binary bank. Its conditional mean is the following exact polynomial on the original rational source:

    P_F(x)=sum_(l=0)^floor(h/2)
       [ V^l (C-q(x))^l / (M^l 2^l l! K_l) ]
                         (partial_Y^(2l) F)(x,A x).          (3)

Indeed the odd powers of sum b_i u_i average to zero, while its 2l-th moment is `(2l)! V^l R^(2l)/(2^l l! K_l)`. This is an identity in K because all moment constants are rational; the square V is a field square-sum, not sum b_i bar(b_i).

Formula (3) uses two K-valued additive readings x,A x and the one rational quadratic reading q(x). For homogeneous degree h its terms lie in the downward-closed feature dictionary `X^a Z^b q^s`, a+b+2s<=h. Expanding powers of C-q and retaining this dictionary costs O((h+1)^3) columns, not all n-variable monomials. The factor-free one-quadratic acquisition theorem therefore applies with its numerical-degree and written-height costs; its quadratic block/feature-join construction is used, not an assertion that source translation introduces no further linear terms. No exact grade condition or capped-value lattice is assumed.

Let H_joint(F)=E_(Qhat=C) q0(F), and H_nu(P)=E_nu q0(P), where q0 is the normalized trace output norm. Conditional expectation gives the exact orthogonal decomposition

    H_joint(F)=H_nu(P_F)+E_(x,u) q0(F(x,A x+sum b_i u_i)-P_F(x)),
    H_nu(P_F)<=H_joint(F).                                  (4)

Thus auxiliary integration really introduces energy corrections; it is not a claim that these corrections can only worsen the original uncorrected binary metric. For example a quadratic F=a X^2+c X Y+d Y^2 has conditional mean `a x^2+c x(Ax)+d(Ax)^2+d V(C-q(x))/(Mk)`. Cancellation with this additional term is possible. Equation (4) compares the joint mean with its conditional projection, not with the metric obtained by simply setting u=0.

## 3. A common, fully charged integrality denominator

Let Gamma_joint be the COMPLETE R-valued coefficient lattice on I direct-sum Z^k for the selected polynomial bank. Choose positive integers d_e,d_r such that

    d_e ell(I) subset Z^k,
    d_r (C-q(x))/M is an integer for every x in I.

Both are acquired from the written rational data. In actual ordinary coordinates, clear the denominators of ell for d_e. For d_r clear the rational coefficients of `(C-q(z))/M`; this deliberately conservative choice suffices on all integral z. It charges the numerator as well as the denominator of M when appropriate. Put L=floor(h/2) and

    D=h! d_e^h d_r^L K_L.                                   (5)

Then D P_F(x) belongs to R for every x in I and every F in Gamma_joint. This D does not depend on the chosen coefficient row.

To prove it, fix an actual x. Multivariate integer Newton expansion in the auxiliary source variables gives

    F(x,t)=sum_(|alpha|<=h) (Delta_t^alpha F)(x,0)
                                      product_i binom(t_i,alpha_i).

Every finite-difference coefficient belongs to R because all its evaluation nodes are actual integer offsets. Each binomial product has rational coefficients with denominator dividing product_i alpha_i!, which divides h!. Substitute t=ell(x)+u and use (2). A term with total even u-degree 2l has denominator dividing `h! d_e^h d_r^L K_L`: here l<=L, K_l divides K_L, and the remaining ell-powers have degree at most h. This proves (5) without asserting that continuous averaging preserves R-integrality by itself.

The logarithm of D is O(h[log(h+k+2)+log d_e+log d_r]); all quantities have a fixed polynomial dependence on the original written height and numerical h. Gamma_joint and map (3) are acquired first. Apply the explicit rational map to an actual ordinary basis of Gamma_joint, retain its ACTUAL image by ordinary normal forms, and remove any identities using the acquired original function map. Do not saturate that image. The image D P(Gamma_joint) is a proved R-valued submodule of the complete one-quadratic coefficient lattice on I; equality is not asserted. Its acquisition and coefficient heights are polynomial in the displayed dictionary dimensions, numerical h and the charged input heights. For quasipolynomial numerical h the resulting dimension cost is general quasipolynomial, with a fixed original-bit exponent; this is not a logarithmic-degree oracle.

The paid metric consequence is only `H_nu(D P_F)<=D^2 H_joint(F)`. The factor D^2, a possible kernel of the conditional map, and the actual image must all be retained in any proposed subsequent gate. A better denominator may be proved for a particular bank, but is not assumed here.

## 4. Zero preservation, original readout and the auxiliary-only guard

A relation F(x,t_0)=0 at one integer lift does NOT imply P_F(x)=0: the conditional integral averages over all real offsets on its sphere. Even if a coefficient gate proves F=0 at every ACTUAL joint source point through the cap, that set is finite and need not determine the real conditional average. Therefore (3)–(5) supply arithmetic and metric comparisons only. They neither preserve the original minimum's zero nor automatically provide a reader for P_F. The original binary F keeps its separately proved complete semilinear reader. A new gate on D P_F would need its own nonidentity, retention and original-reader proof.

There is also an exact guard against selecting an impossible binary target. If the joint cap contains (0,e_i) and b_i!=0, then an endpoint relation F=c_0 X^h+c_h Y^h vanishing on the cap has c_h b_i^h=0, hence c_h=0. Vanishing at a retained nonzero original lift then forces c_0=0. For the default C=B+Mk/4 and M=4B/k, all (0,e_i) lie through the cap when k>=2. Thus that endpoint bank has no nonzero vanishing equation in this situation, independently of how its metric is computed.

The two-column repair `{X^h, X Y^(h-1)}`, h>=2, vanishes automatically at all auxiliary-only points and has downward closure 3h-1. For original x!=0 its ratio polynomial has degree at most h-1, so the same actual integer-kernel/original-projection reader applies. This is the X-factor repair recorded separately in [fixed rank diagonal joint offsets and original word readout](FIXED_RANK_DIAGONAL_JOINT_OFFSETS_AND_ORIGINAL_WORD_READOUT.md) (SHA256 `30eb01489eda857ac267ae5e09f2cdf4cbbe0081297307be7a1aab4b1b9d8955`); it removes this particular auxiliary-only obstruction, not the unproved passing-gate obligation.

The direct arithmetic antecedents are the published [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md) (SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`) and [FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION](FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md) (SHA256 `03ce0a26658cafa36b9b9c129a32ec9cdac0838978b86567f60c18ff4b17f303`), together with the frozen joint79 composition above. The conditional integration is elementary; no discrete cap-moment oracle, continuous integrality optimizer, passing-family claim, or unrestricted exact-SVP algorithm is imported.

Provenance: the reviewed private precursor has SHA256 `0e134c427d49a31fb25de316a3473132b7274a77d887783be584f3a6c61c966a`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.

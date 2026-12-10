# Same-variable radial tensor kernels: exact content and a sector repair

Analytical lemma, 9 December 2026. Root requested this test of the complete recoverable-tag centered-content processor. The proof auditor derived the full-ball comparison and exact all-degree canonical example; root independently checked them. The scope is one explicitly acquired positive kernel, including COMPLETE same-variable integer-valued arithmetic. It is not a tensor impossibility theorem, a restriction on all centered metrics, or a global SVP lower bound. No mathematical execution was used. Reviewed private precursor SHA256 9301d8b27ceb75e389dc5263ed973c0e493242705d0c320f5b264d22ec724d5f. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

## 1. The actual integer-valued bank and its kernel

Use original integer coordinates L=Z^N with positive rational energy q(x)=x^t Gx. Fix a positive rational s and an integer D>=1. Let U_D be ALL rational polynomials in these coordinates of total degree at most D, and let

    Gamma_D={f in U_D: f(Z^N) subset Z},
    K_D(x,y)=(1+s x^t Gy)^D.                                      (1)

The ordinary lattice Gamma_D is acquired exactly: its integral basis is the multivariate Newton basis b_alpha(x)=prod_i binom(x_i,alpha_i), |alpha|<=D. This follows by integral finite differences and the integer-valuedness of these binomials at every positive or negative integer. Equivalently acquire its complete value lattice on the lower integer simplex and dualize. No capped value-module oracle or independently tensorized value lattice is substituted. The rank is M=binom(N+D,D).

The polynomial K_D is the reproducing kernel of a rational positive coefficient metric H_D on U_D. Indeed its binomial expansion is a positive direct sum of the symmetric powers of the positive form sG; their feature spaces give all homogeneous degrees 0,...,D. Thus its coefficient matrix in any polynomial basis is positive definite, and its inverse defines H_D. This is an exact same-variable construction, with all polynomial identities among redundant tensor coordinates already removed by using U_D.

Let ev_x denote evaluation at x. By the reproducing identity H_D(ev_x^#,ev_y^#)=K_D(x,y). Since K_D(x,0)=1, the representing vector of ev_0 is exactly the constant polynomial 1. Consequently H_D(1)=1 and H_D(1,f)=f(0). The ACTUAL constant fibre is Gamma_D intersect Q*1=Z*1. The integral section of Gamma_D/Z is the sublattice of polynomials vanishing at zero. Its exact metric centre is zero, with positive Schur form S_D. In this section the integral label lambda_x=(b_alpha(x))_(alpha!=0), for x in Z^N, satisfies

    lambda_x^t S_D^(-1) lambda_y=K_D(x,y)-1.                       (2)

Write c_D for the positive rational gcd of ALL bilinear entries of S_D^(-1) in this actual integral section basis. Every integral dual pairing is an integer multiple of c_D. For nonzero x, lambda_x is nonzero because degree-one coordinates are present.

## 2. A full-ball obstruction for this kernel, including exact reacquisition

On the complete real ball q(x)<=B, the smallest possible full-space evaluation factor is kappa_D=(1+sB)^D: the squared norm of evaluation is K_D(x,x), and its maximum is attained at the boundary. Constant subtraction gives the EXACT centered radius

    R_D=(1+sB)^D-1.                                               (3)

For every nonzero original word v, (2) and integrality give

    0<c_D <= lambda_v^t S_D^(-1)lambda_v=(1+s q(v))^D-1.            (4)

If B>q(v), (3) is strictly larger than (4), so R_D<=c_D fails for EVERY D. In particular this happens at a doubled incumbent cap B=2q(v), with a known original nonzero v; no unknown minimum is required to diagnose failure. The same proof works for a reference equal to the entire REAL sphere q=B, if one retains THIS full polynomial bank and THIS metric rather than taking a new sphere-identity quotient and reacquiring its metric. The evaluation bound remains a bound on the entire stated real reference. A smaller discrete/cap-specific reference need not have (3).

This argument already includes all integer-valued divisibility in Gamma_D. Reacquiring the exact arithmetic at a higher D therefore does not fix this particular radial-kernel choice on that full ball. It does not exclude source-dependent centres, other positive kernels, actual reference-identity quotients, conditional arithmetic or a passing low-slope equation processor. The centered-label gate is the only test being excluded.

## 3. Exact first-shell content on the canonical marked lattice

Now take N=n>=4 dyadic, G=I_N, s=1, and the standard negacyclic mark on Z^N. This is the canonical coefficient lattice R=Z[zeta_(2n)], of first squared minimum mu=1. For every D>=1 the inverse Gram of H_D in the COMPLETE Newton basis has integer entries: they are the mixed finite differences in x and y of the integer-coefficient polynomial (1+x^t y)^D. The constant block is 1 and its other entries vanish, so S_D^(-1) itself is integral and c_D is a positive integer.

Take the two actual integral labels at e_1 and -e_1. Equation (2) gives their pairing (1-1)^D-1=-1. Therefore c_D divides 1 and

    c_D=1 for EVERY D>=1;
    at B=mu=1, kappa_D=2^D and R_D=2^D-1.                         (5)

The degree-one gate passes at equality. Every D>=2 fails, even though (i) the numerical cap is already the exact first grade, (ii) constants have been subtracted exactly, and (iii) the complete SAME-variable integer-valued lattice has been reacquired. For D>=4 this bank contains every integer-valued raw quartic/cross-product coordinate of the complete-tag construction, with its acquired coordinate expressions. Their presence does not alter (5). At D=2 one can also see the content locally: on one coordinate the Newton basis x,binom(x,2) has dual block [[3,2],[2,4]], already of content 1.

There is a precise repair on this input. Intersect Gamma_D with the subspace spanned by constants and the ORIGINAL degree-one coordinates, keeping the RESTRICTED coefficient metric. The homogeneous degrees are orthogonal in H_D, and its kernel on this subspace is 1+D x^t y. Its centered dual Gram is D I_N, with content D, while kappa=1+D and R=D at q<=1. Thus the refined gate passes again at equality. The normalized dual is I_N with its supplied integer embedding, and its radius-one list is exactly 0 and the 2N signed coordinate vectors. Exact nonzero/energy filtering returns the entire original first shell. Original linear coordinates already recover the word, so no quartic inverse or unresolved original fibre is needed for this repair. This is an actual intersection and restricted metric, not an unpriced saturation or an arbitrary projected lift.

## 4. Cost, contrasting positive control, and the remaining scope

The original simplex, complete Newton basis, kernel matrix, inverse/Schur operations and content are all finite exact rational constructions polynomial in their written dimensions and numerical degree, with a fixed exponent on original bit height. Coefficient and matrix heights grow polynomially in M,N,D and D times the original metric height. The full rank M must be charged: a succinct formula for (1) does not make a full M-dimensional dual decoder free. For example fixed D gives polynomial M and the inherited strict quasipolynomial dimension cost; growing D retains its actual M and decoder bound. The linear-sector repair has dimension N regardless of D. No claimed numerical runtime relies on constructing an unknown minimum or enumerating the original capped lattice.

The reviewed ordinary centered-label processor and the separately reviewed complete-raw-tag composition supply the decoder interfaces. Here the obstruction is an exact comparison of their computed input quantities, not a failure of those algorithms. It also does not contradict the Socratic peer's separate positive same-variable control on the acquired scalar section Z*1: on the nonzero cap |t|<=3, the complete even degree-four bank fails, whereas tensor-square enrichment and reacquisition add u(u-1)(u-4)/360, u=t^2, and make the actual three-address image Z^3; the recomputed centered gate then passes. That positive example uses a different exact reference metric/image and shows why (5) must not be promoted to a universal tensor claim. Its detailed proof is in [SAME_VARIABLE_INTEGER_SECTION_TENSORS_AND_CENTERED_CONTENT_AMPLIFICATION.md](SAME_VARIABLE_INTEGER_SECTION_TENSORS_AND_CENTERED_CONTENT_AMPLIFICATION.md), Sections 1--5, unchanged from the preserved reviewed private precursor SHA256 `c991410995ea22af1950bf8c4b318b3ca6b08650e7d9a4f6e7af2b3763eeae78`, independently FULL-read by this auditor through (5), Sections 1–5. It is not duplicated in this radial-kernel lemma.

Operative interfaces: [ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md) at commit323a9b428fc88f5f58752be35e2c62f45bcda8a3; [CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md](CENTERED_LABEL_DECODING_WITH_COMPLETE_ORIGINAL_QUARTIC_TAGS.md) (reviewed private precursor SHA256 9559b693329e24990fe121ef570015336e8ccbafdefc63e43d5f5d4986f91f6a); and the block-inverse identity in [COHERENT_EQUATION_AND_ORIGINAL_MINIMUM_RECOVERY_COMPOSITION.md](COHERENT_EQUATION_AND_ORIGINAL_MINIMUM_RECOVERY_COMPOSITION.md) (reviewed private precursor SHA256 d09c6bf617343bc01df2db215cdd24d8448c426db6cf4dc8908e4033f1deedee). The elementary kernel/content proof above is self-contained. No fresh proof of imported quantum internals is claimed. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

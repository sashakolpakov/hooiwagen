# Global-sphere acquisition of affine powered mixtures

A single global complex sphere gives exact rational moment kernels for
affine relative-norm products. It permits unequal degrees, physical
shared-variable cancellations, branch-specific integrality and convex
integer coefficient acquisition without a homogenizing-variable lift.
The procedure is complete for its declared sparse bank and power budget;
uniform successful support or readout is not asserted.

Let [E:Q(i)]=m, E-rank be R, and N=mR. The positive metric is q=av(h),
so q=(1/m)sum_sigma h_sigma. For B>0 let mu_B be uniform probability on
the complex ellipsoid sphere q=B, obtained by metric whitening.

## Sphere norm for affine holomorphic polynomials

For degree at most L let C_B(P)=max_(q<=B)|P|^2. The holomorphic maximum
principle identifies it with the boundary maximum. On a whitened unit
sphere, independent phases and the simplex law for squared magnitudes give

    E[z^alpha conjugate(z)^beta]=0       if alpha!=beta,
    E|z^alpha|^2=alpha! (N-1)!/(N+|alpha|-1)!.

The reproducing-kernel diagonal for degrees <=L is constant on the sphere:

    D_(N,L)=sum_(j=0)^L binomial(N+j-1,j)=binomial(N+L,L).

Evaluation Cauchy therefore proves

    C_B(P)<=D_(N,L) E_muB|P|^2,
    C_B(P)^d <= F_d(P):=D_(N,dL) E_muB|P|^(2d)
                         <=D_(N,dL) C_B(P)^d.        (1)

P need not be homogeneous. A holomorphic polynomial with zero sphere norm
is identically zero; hence this mean Gram has the EXACT physical identity
kernel. The conclusion would fail for general real sphere polynomials.

## Compact pairwise integration of relative norms

Supply P_a=Norm_(E/Q(i))(f_a)/g_a, where f_a is an E-polynomial in R
variables of degree <=K and g_a is nonzero Gaussian-rational. Affine
linear-factor products with multiplicities are the main application.
Write f_a=sum_j f_(a,j) by homogeneous x-degree and set

    A_ab(T)=sum_(j=0)^K j! <f_(a,j),f_(b,j)>_(Fock,h) T^j,
    Norm_(E/Q(i))(A_ab(T))=sum_(ell=0)^(mK) a_(ab,ell) T^ell.

The local pairing uses covariance H^(-T). Then EXACT integration gives

    E_muB[P_a conjugate(P_b)]
      = 1/(g_a conjugate(g_b))
        sum_ell a_(ab,ell) (mB)^ell (N-1)!/(N+ell-1)!. (2)

Global whitening produces covariance mB H_sigma^(-T), explaining the mB.
Local differentiation supplies j!, and sphere integration supplies the
rising-factorial denominator. Unequal local degrees within one block are
orthogonal. The ell=0 factorial ratio is one.

The norm polynomial has degree <=mK. Exact determinant arithmetic or
evaluation/interpolation at mK+1 small integers acquires all coefficients
with polynomial numerical-degree and written-bit cost. Local arrays cost
(K+1)^O(R). Field norms, factorials, interpolation and output heights are
charged. No global degree-mK tensor in N variables is materialized.

## Convex acquisition, physical identities and degree cost

For u columns put P_c=sum c_j P_j, c_j in Z[i], and L=mK. Different
column degrees <=L may be mixed. Remove the exact physical identity lattice
using (2) and integer normal forms, retaining integer lifts. Let G_B be
the positive sphere-MEAN Gram of the quotient, of real dimension q<=2u.

Expand P_c^d by multiplicities. It has at most binomial(d+u-1,u-1) norm
terms; each local product has degree <=dK. Formula (2), now obtained from
at most mdK+1 integer evaluations per norm polynomial, gives

    F_d(c)=D_(N,dL) E_muB|P_c|^(2d).

This is a rational convex polynomial of degree 2d in the real coefficient
variables: every integrand is the 2d power of a real-linear map's complex
absolute value. Its exact coefficient construction costs
(d+1)^O(u) (dK+1)^O(R) times polynomial field/bit factors. The same bound
charges dense pairwise kernels, numerical degree and rational output.

If P_c is Gaussian-integer-valued on the candidate branch, the strict
test F_d(c)<1 proves P_c=0 throughout that branch's q<=B ball. Jensen gives

    F_d(c)>=D_(N,dL) [c^T G_B c]^d,

so every passing vector lies in the FIXED rational ellipsoid
c^T G_B c<1. Its coordinate-radius bit bound follows from the positive
Gram's determinant and trace. The [convex powered-coefficient algorithm](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md)
therefore applies: clear denominators, exclude zero with positive-coordinate
branches by sign symmetry, and use exact small-dimensional quasiconvex
integer optimization. It finds every passing-support possibility at a
declared d without guessing coefficients or a coefficient-height box.

At most q primitive tail-branch rounds capture the originally passing
span, keeping all variables and recomputing in original bounded coordinates.
No Schur projection of the powered functional is assumed convex.

For the best sharp norm on this integer coefficient lattice, (1) gives

    lambda_inf <= min_(c!=0) F_d(c)^(1/d)
                 <= D_(N,dL)^(1/d) lambda_inf,
    lambda_inf=min_(c!=0) C_B(P_c).

Coercivity follows from E|P_c|^2<=C_B(P_c), so these minima exist.
The logarithm of the approximation factor before taking the d-th root
is bounded by

    log D_(N,dL) <= N log(e(1+dL/N)).

Thus a known pointwise margin C_B(P)<=1-delta is captured at
d=O((1+N/delta) log(2+L+N/delta)). Numerical d and inverse margin are
charged. Polylogarithmic u,R,log K,log d give quasipolynomial acquisition,
with polynomial dependence on original written heights. An unspecified
tiny gap does not give a quasipolynomial stopping theorem.

## Arithmetic conditioning and parity branches

For an acquired affine module coset A=x0+M and affine factors ell_i(x)+b_i,
their individual value ideals on A are

    I_i=ell_i(M)+(ell_i(x0)+b_i).

The [weighted distinct-factor catalogs](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md#optional-affine-factor-extension)
acquire the full Gaussian norm-value generator for each supplied product
on A. Use this generator as g_a in (2). The resulting column is
integer-valued on A; it need not be integer-valued on the entire lattice.
Every convex-search linear combination and power remains integer-valued
on that SAME branch. Branch assumptions must remain attached to its
certified equations.

For every integral marked input, q mod 2 is an O_E-linear map to F_2:
cross terms vanish modulo two and q(zeta*x)=q(x). Its kernel M has index
at most two and is acquired from the diagonal Gram row modulo two. Thus
one obtains the even module and, if present, one odd coset in polynomial
written time. Round B on each branch's energy parity before computing
sphere moments. Zero/negative caps are handled directly by positivity
and origin membership.

Even without intrinsically shifted hypotheses, this gives a useful
operation: keep the original homogeneous norm polynomials in x and divide
by their BRANCH-specific value generators. Their holomorphic multidegrees
are unchanged, so the earlier product-sphere powered optimizer also
applies. Formula (2) additionally permits genuinely affine hypotheses
and mixtures of unequal degree, with their shared-variable cancellations
retained exactly.

All branches must be resolved or covered. If a homogeneous product is
forced zero, its ordinary E-linear kernel union safely overcovers that
branch; exact original-lattice intersections give the existing child
inputs. A genuinely affine product gives AFFINE hyperplanes instead.
Integer intersection is priced, but their norm minimization is not
automatically ordinary SVP; a finite-point readout or an additional
proved affine-child routine is required. Generic acquired polynomial
equations likewise retain the existing rigidity/readout obligations.

No global successful support, margin or affine-CVP primitive is assumed.
No frozen artifact or numerical optimizer was changed in deriving this
operation.

## Exact affine arithmetic illustrations

These are symbolic normalization controls, not new optimizer experiments
or unrestricted SVP coverage claims.

First take E=Q(i), pi=1+i and the odd coset A=1+pi Z[i]. For
f(z)=z^4-1, the full Gaussian ideal generated by f(A) is (pi^7).
To see divisibility, an odd Gaussian z is congruent to 1 or i modulo pi^2.
Of z-1,z+1,z-i,z+i, two have pi-valuation exactly one. The other two have
valuation at least two and differ by 2 or 2i. After division by pi^2 they
have different residues modulo pi, so one has valuation two and the other
at least three. Their product is divisible by pi^7; a zero factor causes
no exception. Exactness as a Gaussian ideal, including exclusion of extra
odd prime factors, follows from

    f(2+i)/pi^7=-2+i,
    f(1+2i)/pi^7=1-2i,
    (-2+i)+(1+i)(1-2i)=1.

Thus P=f/pi^7 is integer-valued on A. On |z|^2<=1 its squared absolute
value is at most 4/128=1/32. The degree-zero and degree-four terms are
orthogonal on the unit circle, so E|P|^2=2/128=1/64. Formula (1) gives

    F_1=binomial(1+4,4)/64=5/64<1.

The acquired equation is z^4=1, whose four solutions +/-1,+/-i all lie in
the declared odd coset. The origin is excluded by that coset. This example
uses a nonzero constant term and an affine-coset divisor; it requires no
power increase.

For a pair-kernel normalization check, take E=Q(zeta_8), m=2, R=1,
h=|x|^2, f=x+1 and g=x+zeta_8. Formula (2) has

    A_fg(T)=T+zeta_8^(-1),
    Norm_(E/Q(i))(A_fg(T))=T^2+i,
    E_muB[Norm(f) conjugate(Norm(g))]=i+2B^2/3.

Independently, write x=a+zeta_8 b, with a,b complex in the real extension.
Then q=|a|^2+|b|^2, Norm(f)=(a+1)^2-i b^2 and
Norm(g)=a^2-i(b+1)^2. The constant pairing is i; the matching a^2 and
b^2 terms each contribute B^2/3; all remaining pairings vanish by phase
integration. This verifies unequal-degree pairing and the mB scale without
materializing an embedding tensor.

The [nonholomorphic global-ball extension](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md)
uses a different factorial ratio and does not require holomorphicity.

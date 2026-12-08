# Scalar-slope norm banks: complete dyadic value modules

For a free two-coordinate source, a bank of linear relative norms with Gaussian scalar slopes has **equal physical coefficient and value modules at every dyadic precision**. At most 2e explicit source words generate the complete local value module, where e is the relative degree. The result is independent of slope height, separation, and bank size. It supersedes the first-layer-only conclusion of the [previous scalar-slope note](SCALAR_SLOPE_COEFFICIENT_NORMALIZED_RESIDUES.md), using its normalized-jet identity without iterating a Boolean degree bound.

The restrictions to scalar slopes and a free source matter. The [four E-valued-slope example](FOUR_LINEAR_NORMS_AFTER_COEFFICIENT_NORMALIZATION.md) has a genuine extra value divisor. No uniform geometric capture or unary readout follows here. No experiment was run.

## Finite-ring trace lemma

For dyadic e, let

    C_e=F_2[pi]/(pi^e),   zeta=1+pi,

and let tau_e extract the constant coefficient in the basis 1,zeta,...,zeta^(e-1). Thus tau_e(pi^j)=1 for 0<=j<e. The pairing (u,v)->tau_e(u*v) is perfect because its value on the socle pi^(e-1) is one. In particular

    {w : tau_e(c*w)=0 for every c in pi^r C_e}
       = pi^(e-r) C_e.                                           (1)

**Lemma.** The e+1 functions z->tau_e(z^j), 0<=j<=e, are linearly independent over F_2.

For e=1 these are 1 and z on F_2. Suppose e>=2 and H in F_2[T], deg H<=e, satisfies tau_e(H(z))=0 for every z. For c in pi^(e/2)C_e, c^2=0, so

    H(z+c)+H(z)=c*H'(z).

Equation (1) forces H'(z) in pi^(e/2)C_e. Write H'=G^2, with deg G<=e/2-1. If G is nonzero, let a,b be its multiplicities at 0,1. Evaluation at pi,1+pi has valuations a,b whenever these are below e: after removing these roots the remaining factors are units. Since

    min(a,b)<=deg(G)/2<e/4,

one of G(pi)^2 and G(1+pi)^2 has valuation below e/2, a contradiction. For e=2 this simply says a nonzero constant G cannot satisfy the constraint. Hence H'=0.

Now H(T)=H_1(T^2), deg H_1<=e/2. Squaring maps C_e onto the even-power subring, identified with C_(e/2) by pi_small->pi^2. The restriction of tau_e is tau_(e/2): both take value one on each corresponding pi-power basis element. Thus tau_(e/2)(H_1(w))=0 for every w, and induction gives H_1=0.

## At most 2e explicit test points

The proof only needs a small deterministic set. Put S_1={0,1}. For e>=2 use

    S_e={0,1,pi,1+pi}
        union {pi+pi^k,1+pi+pi^k : 2<=k<e}.                     (2)

There are at most 2e elements. To prove independence on S_e, use z=pi,1+pi and increments c=pi^k for e/2<=k<e. These increments form a basis of the square-zero ideal; their endpoints all belong to S_e, including 0,1 when e=2. The pairing argument therefore forces H'=0 using just these tests. Coefficientwise square-root lifts of S_(e/2) also belong to S_e, so the induction applies to H_1.

Consequently the matrix

    E_e=(tau_e(z^j))_(z in S_e,0<=j<=e)

has column rank e+1. This proves its rank without enumerating C_e, which has 2^e elements.

## Application to normalized polarizations

Let A=Z_2[i], rho=1-i, B=A[zeta], zeta^e=i, and pi=1-zeta. Define

    N(x+Ty)=sum_(j=0)^e A_j(x,y) T^j,
    d_j=e/gcd(e,j),  d_0=d_e=1,  G_j=A_j/d_j.

The [normalized-jet theorem](TRACE_NORMALIZED_NORM_JET_RESIDUES.md) proves coefficient integrality of G_j and the value identity

    G_j(1,y) mod rho=tau_e(y^j),  0<=j<=e.                       (3)

The endpoints fit the same formula: G_0(1,y)=1, while N(y) mod rho is the augmentation, equal to tau_e(y^e).

Each G_j is coefficient-primitive at rho: its restriction to scalar x,y has coefficient binomial(e,j)/d_j, which is odd. Different j have disjoint physical bidegrees (e-j,j). The physical coefficient module of (G_0,...,G_e) is therefore A^(e+1).

Lift (2) using the same integral expressions in the actual pi in B. Their value matrix has full column rank modulo rho by (3). Some square minor is a unit in A, so its rows generate A^(e+1). Thus

    span_A {(G_0(x,y),...,G_e(x,y)) : (x,y) in B^2}
      =span_A {(G_0(1,z),...,G_e(1,z)) : z in S_e}
      =A^(e+1).                                                 (4)

This is exact DVR-module equality, not only equality of first residues. It supplies every precision level simultaneously.

## Projection to any written scalar-slope bank

For P_i=N(x+t_i y), where the t_i are arbitrary Gaussian-rational scalars, write

    (P_1,...,P_P)=sum_(j=0)^e G_j r_j,
    r_j=d_j*(t_1^j,...,t_P^j).                                  (5)

Disjoint bidegrees and coefficient primitivity show that its physical coefficient module is C=sum_j A r_j. Projecting (4) by the matrix with rows r_j proves

    V=span_A {(P_1(x,y),...,P_P(x,y)) : (x,y) in B^2}
     =C
     =span_A {(P_1(1,z),...,P_P(1,z)) : z in S_e}.                 (6)

This permits fractional C and exact dependencies. After any complete coefficient normalization, the value module is full; no extra dyadic saturation depth remains. An endpoint column N(y) is allowed through its evident coefficient column in (5).

## Acquisition, certificates, and scope

Construct the at most 2e words (1,z) in (2), evaluate the written norm bank, and compute its exact local row module. Equation (6) proves completeness. Alternatively acquire C from (5), express the evaluation rows in a basis of C, and record a full-rank minor modulo rho as a compact inclusion-and-index certificate. Exact dependency quotienting is performed before this comparison.

Norm evaluation by multiplication matrices and exact local HNF have polynomial cost in e, written bank size, and original input/output bit lengths. The powers pi^k have polynomial coefficient height. There is no modulus-sized residue enumeration or numerical-precision exponent. Actual representatives are global cyclotomic words; no approximation to local inputs is used.

The proof does not apply to arbitrary E-valued slopes, a coupled/nonfree source image, norm powers, affine offsets, or mixtures outside the scalar polarization span. It does not imply a small geometric norm, a vanishing polynomial at a minimum, or a tractable child readout.

## Global Gaussian module, without factoring

There is also a global consequence on O_E^2. Away rho, the existing [unramified coefficient/value theorem](UNRAMIFIED_NORM_COEFFICIENT_MODULES.md) has local degree k=1<Q for every raw linear norm, so V=C at every odd Gaussian prime. The normalized polarization basis is invertibly equivalent over Q(i) to e+1 distinct scalar-slope norm columns. Both modules transform by the same matrix; that matrix need not be locally integral.

At an odd prime the change to independent embedding coordinates is integral and invertible after an unramified splitting extension: its discriminant is a power of two up to a unit, hence invertible at every odd prime. A_j is the sum of the distinct monomials selecting y in j embedding blocks and x in all remaining blocks, each with coefficient one. Its coefficient ideal is therefore the unit ideal after this faithfully flat extension, and hence before extension. Dividing by d_j does not change that conclusion, since d_j is dyadic. Together with the proved dyadic primitivity and disjoint bidegrees, this gives

    C_G=Z[i]^(e+1),    V_G=C_G

globally. Equality of the finite full-rank modules follows from equality at every Gaussian prime. Consequently, for any rational Gaussian scalar-slope bank on O_E^2,

    V=C=sum_(j=0)^e Z[i] * d_j*(t_1^j,...,t_P^j).                (7)

Clearing denominators and Gaussian HNF acquire this full global module in polynomial written-bit time without factoring a determinant or enumerating primes. This also acquires all Gaussian-integer-valued linear combinations and their exact value ideals within the supplied span.

The at most 2e actual rows in (2) certify only the dyadic equality. Their global index can have odd factors; they must not be reported as a global generating set without a separate index check. Formula (7) uses the unramified theorem for the remaining localizations.

Root and the independent theory peer checked the complete finite-ring argument, the explicit test set, endpoint identity, and exact module conclusion. This proof supersedes the earlier first-layer-only scope for scalar slopes. No numerical run accompanied the reviews.

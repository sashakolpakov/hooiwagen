# Finite coverage of one characteristic logarithmic-derivative equation

Analytical proof audit, 2026-12-09. All four full private and final source-copy reviews by root, proof auditor, Socratic peer and results auditor: PASS. Mathematics and citations are frozen; the final update records review status only.

## 1. Exact domain and operator

Let E be a number field, let K/E be a written finite extension of degree m, and for z in K set

    f_z(T)=Norm_(K/E)(T-z),   g_z(T)=f'_z(T)/f_z(T).

Consider ONE nonzero characteristic-zero operator and ONE fixed right-hand side,

    Lg=sum_(j in J) sum_(a=0)^u_j A_(j,a)(T) g^(a)(T+j)=-C(T),
    t=sum_(j in J)(u_j+1).                                      (1)

The shifts are distinct elements of E; J is nonempty; A_(j,u_j) is nonzero after discarding empty blocks. Initially rational-function coefficients are allowed; clear their common denominator and henceforth use polynomial A and C. Missing intermediate derivative coefficients do not reduce the definition of t. No reduction modulo a prime is asserted below.

## 2. Rational kernel and finite coverage

The rational kernel of L has E-dimension at most t-1. Here is the inherited determinant argument. For any t independent rational functions, clear a common denominator and use the product rule within each derivative block; these are invertible triangular row changes. Constant column operations put the resulting polynomials in distinct increasing degrees. The first nonzero coefficient at infinity of their ordinary shifted-evaluation determinant is, up to nonzero factorials, the product of their leading coefficients and the Vandermondes of their degrees and symbolic shifts. Divide by the within-block shift Vandermondes and coalesce each block. The inter-block shifts remain distinct, so the resulting confluent derivative determinant is nonzero. A nonzero row of coefficients in (1) cannot annihilate t independent columns.

For a monic E-minimal polynomial h of an element of K,

    f_z=h^(m/deg h),   g_z=(m/deg h)h'/h.                       (2)

The functions in (2) for distinct h are E-linearly independent: the irreducible polynomials are separable and have disjoint sets of poles. If r of these functions solve (1), their r-1 differences from the first one are independent elements of ker L. Therefore

    number of covered E-conjugacy classes <= t,
    number of covered field points z in K <= m t.              (3)

If C=0, all r independent functions themselves lie in ker L, and both bounds improve to t-1 and m(t-1). Each class contains at most deg h<=m elements of K. The zero field element, with g_0=1/T times m, is included if desired. These bounds do not depend on the coefficient degrees of A or C.

## 3. A finite canonical cap control

Let K be dyadic cyclotomic of degree n>=4, R=Z[zeta] in its standard n-element power basis, E=Q(i), and m=n/2. For the canonical metric q(x)=Tr_(K/Q)(x bar x)/n, orthogonality gives q(sum a_i zeta^i)=sum a_i^2. The nonzero words with q<=2 are precisely the signed basis vectors and the vectors with two distinct signed unit coordinates. Consequently their number is

    2n+4 binom(n,2)=2n^2.                                    (4)

A single characteristic equation (1) covering this entire nonzero cap must therefore have t>=4n. If C=0 it needs t>=4n+1. Multiplication by a fixed nonzero chart normalization b^-1 is injective and does not alter the count. This easy input is a control on whole-cap certificate supply, not a hard shortest-vector instance.

For a finite portfolio of equations covering a set by their union, the same reasoning gives at most m sum_i t_i covered points. This charges the entire portfolio; it does not say that a minimum-hit portfolio must cover the whole ball.

## 4. Finite interpolation and the surviving acquisition question

There is also a coefficient-degree necessity. Distinct E-conjugates of z cannot differ by a nonzero element of E: an automorphism of a normal closure effecting that difference would repeatedly add it and contradict its finite order. Thus the highest pole at T=z-j in (1) has no cancellation from another shift, and A_(j,u_j)(z-j)=0 for every j. For a finite covered set S, let H_S be the squarefree least common multiple of its E-minimal polynomials. Then H_S divides every A_(j,u_j)(T-j), and hence their gcd. This is finite unisolvency; an infinite-density assumption is unnecessary.

Conversely, if a polynomial H in E[T] is supplied with H(z)=0 for all z in S, then H g_z is a polynomial of degree less than deg H, and (H g_z)^(deg H)=0 is a one-shift equation covering S. Its derivative-row count is deg H+1 and must be charged. This converse does not acquire H from capped words or from a whole-source value module.

An isolated Q-ball or a minimum-hit certificate can contain only a few desired points, so (3)--(4) do not obstruct that task. They also do not assert a lower bound for other readers, rational-function classes other than these characteristic logarithmic derivatives, or finite-field kernels. Complete uncapped characteristic-coefficient value acquisition does not by itself produce a passing equation on such an isolated ball. The remaining constructive obligation is a suitably small supplied bank and an exact, affordable cap-vanishing test that succeeds there; neither an occupied-value oracle nor a strict margin is assumed here.

The rational-kernel and highest-pole arguments are the inherited ingredients of the separate unpublished, unbundled workspace manuscript `research-audits/dyadic-single-row/LOGARITHMIC_DERIVATIVES_OF_SHIFTED_PHYSICAL_WORDS.md`, fully read at SHA256 `871d218b757f58ad067182abd2863fdecb2ae90fa792fd8c2efcf837ba227d77`. Its operative determinant and pole arguments are reproduced above; this citation is attribution rather than an imported proof dependency. The finite conjugacy-class count and explicit cap count are the present scope deduction. The manuscript's newer modular reader has a separate contract and is not a dependency of a modular coverage claim here.

All four full private and final source-copy analytical reviews: PASS. Mathematics and citations are frozen. No implementation, benchmark or unconditional global SVP algorithm is asserted.

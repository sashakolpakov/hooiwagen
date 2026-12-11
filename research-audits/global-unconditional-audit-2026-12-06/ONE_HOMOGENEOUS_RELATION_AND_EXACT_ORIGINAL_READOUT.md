# One homogeneous relation gives a shortest word through complex root centers

Alexander Kolpakov — Advent 2026

Research corollary, 10 December 2026. The one-place observation and the norm-polynomial route were proposed by the independent checkpoint reviewer. This note supplies complete coefficient, precision, and false-root bookkeeping, including a certified root-approximation algorithm using fixed-dimensional real quantifier elimination. Once the exact polynomial is supplied, a simpler entirely classical field-factorization reader is also available and is stated below. The complex-center route is a geometric interface, not a claim that solving a supplied equation needs quantum computation. No mathematical program, numerical experiment, test, or build was run.

## 1. The actual relation required

Use any weighted unary dyadic source (I,alpha), n>=4, and sigma(zeta)=zeta^5. The original norm is q_alpha and the ordinary fixed field is Q(i). Suppose an acquired nonzero homogeneous polynomial

    P(U,V) in K[U,V], degree D>=1,                            (1)

satisfies P(sigma x,x)=0 for at least one original shortest word x. Its numerical degree D, complete coefficients, and their bit lengths are input costs. The relation need not hold on every first, on an unbounded branch, or on a positive-dimensional global algebraic family. No word or ratio is supplied.

A nonzero constant cannot satisfy the premise and is rejected. A formally zero polynomial is not an eligible relation. The following reader handles every false relation as well: it either returns actual nonzero source words or returns no candidate. Taking the least verified grade over any relation bank containing one valid (1) recovers a global first.

## 2. A rational polynomial covering all required complex roots

Compute the homogeneous field norm

    Q(U,V)=Norm_(K/Q) P(U,V)
          = product_(gamma in Gal(K/Q)) gamma(P)(U,V).        (2)

It is nonzero, rational, and homogeneous of degree N=nD. Equivalently compute the norm by the determinant of multiplication by P(U,1) on K over Q and homogenize with total degree N. Exact polynomial arithmetic computes it in poly(n,D,beta_P) bit time. Coefficient heights are polynomial in these written parameters; the determinant is not enumerated as n! permutations.

At a fixed chosen complex place nu_0, the finite ratio

    z=nu_0(sigma x)/nu_0(x)

is a root of Q(T,1), because the factor nu_0(P) vanishes there. Both numerator and denominator are nonzero. No identification of the correct conjugate factor is required.

Let L be the degree of the nonzero univariate polynomial Q(T,1). Clear its rational coefficient denominators and content, obtaining an integer polynomial with coefficient bit length tau=poly(n,D,beta_P). There are at most L distinct finite roots. If L<N, also retain the projective point at infinity; otherwise do not add it. The total number of distinct projective candidates is at most N. Repeated roots do not increase this count, and no factorization over K or over an extension field is required.

## 3. Certified approximation of every complex root in polynomial bit cost

Here is a deliberately elementary implementation; faster numerical root algorithms are unnecessary. For a nonzero integer polynomial Q_0 of degree L>=1 and coefficient bit length tau, Cauchy's bound puts every root in the square [-R,R]^2 with R=2^(tau+2). Form the two integer polynomials

    F(u,v)=Re Q_0(u+i v),
    G(u,v)=Im Q_0(u+i v).                                   (3)

Their degrees are at most L and coefficient heights are polynomial in L,tau. Their common real zero set is precisely the finite set of complex roots, with at most L points, whether or not Q_0 has repeated factors.

Maintain a disjoint partition into rational boxes, using half-open sides and assigning the outer boundary to its boundary boxes. For every candidate box decide the existential sentence

    exists real u,v: F(u,v)=G(u,v)=0 and (u,v) lies in box.   (4)

This is an exact two-variable semialgebraic decision, including strict side inequalities. One-block real quantifier elimination gives bit cost poly(L,tau+p) at binary depth p. This is the fixed-dimensional case of [Basu's survey, Theorem 2.18](https://www.math.purdue.edu/~sbasu/raag_survey2011_final.pdf#page=13), including its stated intermediate integer bit-size bound.

At each depth there are at most L occupied boxes, since the boxes are disjoint and each contains a distinct root from the finite zero set. Split each occupied box into four and pay all four decisions, discarding empty children. After O(tau+p) levels its side is at most 2^(-p), and the rational midpoint is within sqrt(2)*2^(-p-1) of every root in that box. Consequently this procedure produces at most L rational complex centers covering every root to error 2^(-p), in poly(L,tau+p) bit operations. It requires neither root separation nor a numerical scan through the square. Multiple roots, roots on subdivision boundaries, and several roots in a terminal box are all covered. One midpoint may cover several roots, which is harmless here.

One can run the same procedure on Q(1,T) for reciprocal charts. The two charts cover the projective line; using both only doubles the stated polynomial list bound. Their midpoint lists need not be matched root by root. A constant chart polynomial has an empty finite root list.

## 4. Weight conversion and the required accuracy

At nu_0 put a=nu_0(sigma alpha)>0, b=nu_0(alpha)>0, and lambda=sqrt(a/b). The weighted projective target for the actual pair is [lambda z,1]. In the reciprocal chart it is [1,lambda^(-1)w], w=1/z.

Compute a certified integer H_w whose numerical value is bounded by poly(n,beta_in), such that

    2^(-H_w)<=lambda<=2^(H_w).

This uses only the written positive weight and its selected embedding: elementary coefficient bounds give an exponential upper bound with polynomial exponent on every embedding of the nonzero written alpha and sigma alpha; their rational norms and the same bounds on the other embeddings give the reciprocal lower bounds. Taking the ratio and a square root therefore gives the displayed bounds with polynomial numerical H_w. Define

    d=1/[2(8n)^(n/2)],
    epsilon=d*2^(-H_w)/16.                                (5)

Obtain rational root midpoints with error at most epsilon and a positive rational lambda_tilde with relative error at most d/16. Then turn a finite-chart midpoint z_tilde into the rational complex line

    [lambda_tilde*z_tilde,1],                             (6)

and analogously use reciprocal weight for the other chart. All these computations have bit cost polynomial in n,D,beta_in,beta_P. The requested precision is O(n log n+H_w); root heights only add the already charged polynomial Cauchy-bound length.

For completeness the projective sine distance between [s,1] and [t,1] is

    |s-t|/(sqrt(1+|s|^2)*sqrt(1+|t|^2)).                   (7)

At exact lambda, the midpoint error contributes at most lambda*epsilon<=d/16. Changing lambda by relative error e, |e|<=d/16<1/2, changes the same projective line by at most |e|/[2(1-|e|)]<=d/16. Thus the total error is less than d; the triangle bound may equivalently be applied to twice this sine distance via the Hopf sphere. Reciprocal charts obey the same argument. Approximate each positive weight root separately; no common field containing all conjugate square roots is introduced.

The list from (6) therefore contains a weighted Hopf center satisfying the one-place promise for the actual first in (1). Other roots, conjugate factors, repeated-root boxes, zero roots, and infinity are false trials with the same paid handling.

## 5. Original-word reconstruction and cost

There is first an entirely classical alternative for the exact input (1). Factor P(T,1) over K, retain its distinct linear roots z in K, and discard z=0. There are at most D such roots. For each solve sigma x=z x over Q, discard a zero solution space, intersect the resulting Gaussian line with I, and solve its two-dimensional exact SVP in q_alpha. The actual ratio sigma x/x is one of these roots, so a valid relation retains an original first. Nonzero source words cannot correspond to the point at infinity. Number-field polynomial factorization is unconditionally polynomial in the field presentation, numerical degree and coefficient bit lengths; see [A. K. Lenstra, Factoring polynomials over algebraic number fields, abstract and Section 4](https://ir.cwi.nl/pub/2541/2541D.pdf). Thus this exact-relation reader has classical poly(n,D,beta_in+beta_P) bit cost, with all false roots charged.

Alternatively, the complex-center interface avoids field-root factorization and can compose with geometric approximate-center processing:

Apply [ONE_ARCHIMEDEAN_HOPF_CENTER_FOR_AN_ORIGINAL_FIRST.md](ONE_ARCHIMEDEAN_HOPF_CENTER_FOR_AN_ORIGINAL_FIRST.md) to every rational local center. Its actual Gamma, rational invariant metric, and known cutoff turn each successful local center into an exact global pair K-line. Solving its sigma equation and minimizing in the resulting Gaussian section returns a valid original word, all in q_alpha. All other centers are rejected or produce verified original competitors.

The number of trials is O(nD), and total cost is

    poly(n,D,beta_in+beta_P)
       + O(nD)*2^O(log^2 n)*poly(beta_in+beta_P+D).          (8)

The polynomial exponents on original heights are fixed. If the numerical degree D and the bank size are strict quasipolynomial in n, the complete procedure remains strict quasipolynomial. Root approximation is classical; the quantum cost is the certified native-rank-two filtration, with recognized failures and their retry/amplification costs charged.

This avoids a finite global Zariski quotient, field-root factorization, root-to-source assignments, or a degree-dependent fixed-field section. It still requires the acquired nonzero relation (1) to vanish on at least one actual first. A nonzero relation valid on a domain containing a first certainly qualifies. A formally zero relation is rejected, and no guarantee of acquiring a nonzero first-vanishing polynomial on every original input is proved here.


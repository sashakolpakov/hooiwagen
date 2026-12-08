# Residues and sampling mass for trace-normalized norm coefficients

Known trace divisions admit an explicit low-Boolean-degree residue
representation, even at large tensor multiplicity. This gives exact
first-value-module acquisition and proved sampling mass. Further
arbitrary divisions remain outside the theorem.

## Integral columns and residue algebra

Let A=Z_2[i], rho=1-i, B=Z_2[zeta_(4e)], pi=1-zeta_(4e), e dyadic.
Write N and Tr for B/A. The map tau=Tr/e sends B to A integrally.
Modulo rho,

    B/rho B = F_2[pi]/(pi^e).

Frobenius squaring is F_2-linear. Moreover tau(pi^j)=1 for 0<=j<e,
so its reduction sums the pi-coordinate bits. This is a linear
functional, not a ring map.

For x,y in B and s>=1 write

    N(x+Ty)^s = sum_(h=0)^(es) B_h(x,y) T^h,
    d_h=es/gcd(es,h),    Phi_h=B_h/d_h.            (1)

Use gcd(es,0)=es. The coefficientwise trace derivative gives
es | h B_h, hence Phi_h is coefficient-integral. This known divisor
mechanism is recorded in
[RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
and [SHARP_DYADIC_NORM_CONGRUENCE](SHARP_DYADIC_NORM_CONGRUENCE.md).
It is not asserted to be full primitive-value normalization.

## Binary norm polarizations

First write N(x+Ty)=sum A_j T^j. For 0<j<e,

    A_j/(e/gcd(e,j)) = tau(x^(e-j)y^j) mod rho.    (2)

At x=1, Newton's identity divided by e reads

    j A_j/e = sum_(l=1)^j (-1)^(l-1) A_(j-l) tau(y^l).

Every mixed A_l is divisible by 2, so only l=j survives modulo rho;
j/gcd(e,j) is odd. For unit x, substitute y/x, using N(x)=1 modulo
rho and x^e=1 in B/rho B. Symmetry covers unit y. If both inputs
are nonunits, common division by pi multiplies the left side by rho,
and the right side contains pi^e=rho times a unit. This proves (2).

Equivalently the adjugate of multiplication by z reduces to
multiplication by z^(e-1) in B/rho B: its characteristic polynomial
is (U-bar(z))^e=U^e-bar(z)^e. Thus

    T(d/dT)N(x+Ty)/e
       = sum_(j=1)^e tau(x^(e-j)y^j)T^j mod rho.   (3)

The left side is coefficient-integral; no nonunit input is inverted.

## Arbitrary multiplicity: exact formulas

Write h=eq+r. If 0<r<e, then 0<=q<=s-1 and

    Phi_h = binom(s-1,q) bar(x)^(s-q-1) bar(y)^q
               * tau(x^(e-r)y^r) mod rho.         (4)

Bars mean residues in B/pi B=F_2, and a zeroth power is one even
at zero. For h=eq, 0<=q<=s,

    Phi_h = [binom(s,q)/(s/gcd(s,q))]
                bar(x)^(s-q) bar(y)^q mod rho.     (5)

The bracket is integral. Its parity follows from binary digit sums;
the parity in (4) follows from Lucas' criterion. Neither binomial
coefficient needs to be materialized.

For (4), at x=1 use Newton on N(1+Tz)^s after division by es.
Only coefficients B_(eb)=binom(s,b)bar(z)^b survive modulo rho.
Since z^e=bar(z), all terms share bar(z)^q tau(z^r), with scalar
sum_(b<=q)binom(s,b)=binom(s-1,q) modulo two. Unit-x homogenization,
unit-y symmetry, and common-pi scaling prove the displayed formula
on all inputs.

For (5), write N(x+Ty)=N(x)+N(y)T^e+2M(T). The inequality

    v_2(2^w binom(s,w)) >= v_2(s)+1,  w>=1,

follows from v_2 binom(s,w)>=v_2(s)-v_2(w) and w-v_2(w)>=1.
Thus discarding 2M before taking the s-th power changes every
coefficient by a multiple of 2^(v_2(s)+1). Division by d_(eq)
still leaves an even error, proving (5).

## A mixed product with different positive weights

The same structure handles a coefficient of the ENTIRE mixed product,
not just products of separately normalized coefficients. Give t pairs
x_i,y_i and positive weights s_i, put g=gcd_i(s_i), and define

    A_i(T)=N(x_i+Ty_i),
    B(T)=product_i A_i(T)^s_i=sum_h B_h T^h,
    d_h=eg/gcd(eg,h),       Phi_h=B_h/d_h.         (6)

The derivative shows eg | h B_h, so these columns are again
coefficient-integral. Set X_i=bar(x_i), Y_i=bar(y_i). For h=eq+r,
0<r<e, put

    C_(i,q)(X,Y)=[U^q] (X_i+Y_i U)^(s_i-1)
                              product_(l!=i)(X_l+Y_l U)^s_l.

Then

    Phi_h = sum_i (s_i/g mod 2) C_(i,q)(X,Y)
                       tau(x_i^(e-r)y_i^r) mod rho.         (7)

For h=eq, including both endpoints, the formula is

    Phi_h = [U^q] product_i(X_i+Y_i U)^s_i
                         / (g/gcd(g,q)) mod rho.           (8)

Division in (8) is performed in the coefficient-integral integer
polynomial BEFORE reduction; it is not division by zero in F_2.

For (7), the integral identity

    TB'/(eg)=sum_i (s_i/g) A_i^(s_i-1)
                       product_(l!=i) A_l^s_l * (T A_i'/e)

reduces by (3) and A_i=X_i+Y_i T^e modulo rho. Only degree r of
T A_i'/e contributes. Since h/gcd(eg,h) is odd, its left coefficient
is Phi_h modulo rho. This proves (7) without unit charts.

For (8), replace every A_i by N(x_i)+N(y_i)T^e. The error in its
s_i-th power is divisible by 2^(v_2(s_i)+1), so the product error is
divisible by 2^(v_2(g)+1). It still vanishes modulo rho after the
division g/gcd(g,q). For the remaining polynomial in U, the weighted
Euler identity gives g | q[U^q]product_i(X_i+Y_i U)^s_i
coefficientwise. This proves the integrality required in (8).

Every C_(i,q) is simply a Boolean function of the 2t bits X,Y. Its
value is computed with polynomial cost in t and the BINARY weights:
on a bit assignment, the relevant product is either zero or

    U^a(1+U)^b,

where a,b are sums of the relevant exponents. Coefficient extraction
is binom(b,q-a), with value zero outside 0<=q-a<=b. For (7), use
Lucas parity; for (8), the integer quotient by g/gcd(g,q) is even
exactly when its 2-adic valuation is positive. Kummer's digit-sum
formula computes this without expanding a huge binomial coefficient.
A factor of exponent zero is one, including when X=Y=0.

Thus (7)--(8) are explicit residue algorithms with no enumeration
depending on numerical multiplicity. The two endpoint coefficients
have divisor one and the usual product of norm powers.

## Boolean degree, exact acquisition and sampling

Suppose x_i,y_i are written integral affine B-linear forms in a common
word z in B^R. Reduce z modulo rho B and use the N=eR binary
pi-coordinate bits. Affine forms become affine F_2-linear maps on
these bits. Frobenius powers of their values remain affine-linear.
For 0<r<e,

    degree_Boolean tau(x^(e-r)y^r)
       <= s_2(e-r)+s_2(r)
       = log_2(e)+1-v_2(r).                       (9)

Consequently the single-power residues (4)--(5) have degree at most
log_2(e)+3. The mixed-weight residue (7)--(8) has the initial bound

    d = 2t+log_2(e)+1,                            (10)

because a function of 2t bits has Boolean degree at most 2t.
There is a stronger common-input bound: all X_i,Y_i depend affinely
on only the R input residues modulo pi. If their combined residue map
has rank r_0<=min(2t,R), every coefficient function C_(i,q) has Boolean
degree at most r_0 after substitution. Therefore a single mixed jet
has degree at most

    r_0+log_2(e)+1 <= min(2t,R)+log_2(e)+1.        (10a)

The endpoint branch (8) has degree at most r_0. No independence of
the factor residues is assumed. These bounds are independent of
numerical weights, heights, and bank size. The e=1 case follows
directly from (8).

Products of v separately normalized single-power columns have the
bound v(log_2(e)+3). For mixed jets on the SAME source there is also
a stronger bound: each jet is a sum of a function of the common residue
bits times one tau term, or purely such a function. Products of all
coefficient functions still depend on those same bits. Thus products
of at most v jets have degree at most

    R+v(log_2(e)+1).                              (10b)

Replace R by the combined residue-map rank if smaller. Distinct-factor
counts affect evaluation work, not this support exponent. For degree-k
integral local x_i,y_i, rather than affine forms, multiplying the earlier
conservative bounds by k is valid; written evaluation costs remain charged.

For any bank of P such columns with Boolean degree at most d, evaluate
all Boolean input words of support at most d. Boolean finite differences
recover every nonzero coefficient row from these values, and all other
coefficient rows vanish. Thus their joint row span is the ENTIRE first
value module, acquired in

    P (1+eR)^O(d) poly(e,R,t,log weights,written bits).      (11)

This is exact, including all linear congruences between columns. It
does not merely acquire their separate value ideals. The structural
cost is QP(n) for polylogarithmic R and jet-product count v under (10b).
Explicit factor counts t and bank size may be QP(n), since they affect
polynomial evaluation work rather than that support exponent. The
first-residue acquisition permits unrestricted binary weights with a
fixed polynomial dependence on their written bit lengths via
Lucas/Kummer arithmetic. The degree-k variant retains its stated
structural degree charge. Unlike a raw-degree bound, (11) does not
contain numerical multiplicity in its exponent.

A nonzero multilinear Boolean polynomial of degree at most d is nonzero
on at least 2^(-d) of the cube. For example, take a highest-degree
monomial; fixing all variables outside its support leaves a nonzero
polynomial for every such fixing. Therefore any Gaussian-integral
combination of the bank that is not identically zero modulo rho has
nonzero residue probability at least 2^(-d) under independent uniform
physical bits. In the single-power case this is at least 1/(8e); in
the mixed-weight case it is at least 1/(2e*4^t), sharpened to
1/(2e*2^r_0). Bound (10b) gives the corresponding common-input
sparse-product guarantee.

In particular O(2^d(P+log(1/epsilon))) random words span the entire
first value module with probability at least 1-epsilon, by a union
bound over its at most 2^P dual linear tests. Each sample has polynomial
written cost, including Lucas/Kummer evaluation of the coefficient
formulas. A proposed congruence can independently be certified by the
exact support-at-most-d evaluation test; sample consensus alone is
not called a zero-error certificate.

## Representation and scope

A column is specified by its local forms, binary positive weights,
coefficient index h, and the proved divisor in (1) or (6). The residue
algorithms compute this COEFFICIENT-EXTRACTION representation exactly;
they do not print its expanded polynomial or a huge rational divisor.
Acquiring full rational kernels, explicit coefficients, or a conventional
arithmetic certificate circuit can still require numerical-degree and
output-bit costs. Those downstream operations retain their separate
pricing. No polynomial-in-log-degree kernel theorem is inferred here.

The result proves the uniform inlier mass for this explicit known-division
family. It does not prove that an arbitrary fully coefficient-saturated
or subsequently value-divided mixture has the same degree bound.
A combination may vanish identically in this first layer and require
another division; the theorem does not silently iterate on it. Nor
does the acquired congruence bank necessarily certify an SVP threshold.

The root and proof auditor independently checked the complete formulas,
mixed weights, common-input degree bounds and exact acquisition costs.
The saved [TRACE_NORM_JET_INDEPENDENT_AUDIT](TRACE_NORM_JET_INDEPENDENT_AUDIT.md)
records that review. No numerical experiment or frozen artifact was
changed.

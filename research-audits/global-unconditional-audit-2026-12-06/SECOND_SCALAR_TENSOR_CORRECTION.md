# A second homogeneous scalar-tensor correction and its exact price

Analytical research note, 2026-12-09. All four full working-copy and final repository-copy reviews through (12), Sections 1--6, by author/Socratic peer, root, proof auditor and results auditor PASS. This acquires a two-column value module, records its precise relation to earlier integer-valued closure, and computes its isolated arithmetic radius gain. It does not establish geometric capture at an arbitrary original minimum. No mathematical program or experiment was run.

## 1. Relative block and the two columns

Use the setting and actual-source interfaces of [small-block scalar tensor modules](SMALL_BLOCK_SCALAR_TENSOR_VALUE_MODULES.md) and [the first tensor correction](TENSOR_CORRECTION_OF_SCALAR_SLOPE_MODULES.md). Let E/F be a standard dyadic cyclotomic extension of degree e>=4, F contain Q(i), zeta^e=w, pi=1-zeta and rho=1-w. Put r=e/4, A=(O_F)_(rho), B=(O_E)_(pi), and tau=Tr_(E/F)/e. Then tau is integral, Norm_(E/F)(pi)=rho, and 2 belongs to rho^2 A. Write

    Norm_(E/F)(x+Ty)=sum_(j=0)^e A_j(x,y)T^j,
    d_j=e/gcd(e,j), G_j=A_j/d_j, d_0=d_e=1.

The inherited scalar theorem proves that the G_j are coefficient-integral on the physical source B^2 and that their complete linear coefficient and value modules are A^(e+1). Set

    U_1=G_0 G_(3r), U_2=G_e G_r,
    U_3=G_0 G_(2r), U_4=G_e G_(2r),
    T_1=U_1+U_2+U_3+U_4,
    V_1=U_1 U_4, V_2=U_2 U_3,
    Q=V_1+V_2=G_0 G_e G_(2r)(G_(3r)+G_r).             (1)

The physical bidegrees of V_1,V_2 are (7r,9r),(9r,7r). Each has total holomorphic degree 4e. Their restrictions to scalar x,y have unit coefficients because binom(e,j)/d_j is odd at j=r,2r,3r. The disjoint bidegrees imply that their joint PHYSICAL coefficient module is A^2.

## 2. Exact first residue and an attaining word

The exact residue image of U on B^2 is

    {0000,1010,0101,1100,0011,1111} subset F_2^4.       (2)

For clarity, if x is a unit, put z=y/x and u=z^r=a+bp+cp^2+dp^3 in C_4, p=pi^r. The inherited normalized-trace identities give

    tau(u)=a+b+c+d, tau(u^2)=a+b,
    tau(u^3)=a(1+c+d)+b, tau(u^4)=a.

Thus U=(tau(u^3),a tau(u),tau(u^2),a tau(u^2)). For a=0 this gives 0000 or1010; for a=1 it gives 0000,1100,0011 or1111. Swapping x,y adds0101. If both are nonunits, their common pi factor makes every U_i rho^2-divisible. Conversely each displayed unit-case row occurs by choosing a,b,c,d, so (2) is exact. The polynomial U_1 U_4+U_2 U_3 vanishes on (2). Hence

    Q(B^2) subset rho A.                              (3)

The first linear congruence sum U_i=0 together with the Boolean relations U_i^2=U_i permits also1001 and0110; Q is nonzero there. Thus (3) is not a consequence of just those residue equations in independent U coordinates.

The inherited next-layer identity is

    G_j(1,y)=tau(y^j) modulo rho^2 A, 0<=j<=e.         (4)

Take y=1+pi^3. In B/rho^2 B, characteristic two and r a power of two give u=y^r=1+p^3 and p^8=0. Consequently u^3+u=p^6+p^9=p^6 there. Extracting the constant coefficient in the zeta-basis gives tau(p^6)=1+w=-rho modulo rho^2: the relevant coefficient binom(6,4)=15 is odd, while 2 vanishes in this quotient. Therefore

    G_(3r)(1,y)+G_r(1,y)=-rho modulo rho^2 A.

Here G_e is a unit, and G_(2r)=tau(u^2)=1-rho modulo rho^2 is a unit. We obtain

    v_rho Q(1,1+pi^3)=1.                              (5)

The residue row of U at this word is0011, so V_1 and V_2 are both divisible by rho. In particular (5) proves exact valuation one, not merely a nonzero residue constraint.

## 3. Two actual rows acquire the whole local module

Evaluate V=(V_1,V_2) at the two words

    (x,y)=(1,1), (1,1+pi^3).                          (6)

At the first word G_r=G_(3r), while G_0=G_e=1. Thus V_1=V_2 is a unit, and their sum has valuation v_rho(2)>=2. It has valuation exactly two over Q(i), but that equality is not asserted over a larger base. At the second word both entries are rho-divisible and their sum has valuation one by (5).

Replace the second column by the sum column, an invertible A-column operation. The two-row determinant now has valuation one: its unit-times-valuation-one term cannot cancel the term of valuation at least three. The row module is therefore index two in A^2. By (3) it lies inside the index-two congruence module, which proves the all-precision identity

    V_local=span_A{the two rows (6)}
           ={(v_1,v_2) in A^2:v_1+v_2 belongs to rho A}.  (7)

The coefficient dual adds exactly Q/rho to this two-column bank. No enumeration of all source residues or search through precision layers is used.

## 4. Exact global acquisition on a nonfree input

Use the acquired dyadic-local coordinate pair of the small-block source, represented by actual global words b_1,b_2 of the original module. Their coordinate images are the local pair (1,y), so the two calibration words b_1+b_2 and b_1+(1+pi^3)b_2 are original global words. Retain all global source ideals and finite-index conditions.

Choose a known nonzero scalar b in F clearing both requested columns on the actual original module, and work temporarily with bV. Its written denominator and height are charged. Acquire the ideal-weighted INDEPENDENT-EMBEDDING coefficient module C' by the inherited compact norm-product/Hadamard module procedure. At the dyadic prime,

    C'_(rho)=(b/8) A^2.                               (8)

Indeed each column has denominator d_(3r)d_(2r)=8 or d_r d_(2r)=8. Its numerator is G_0 G_e times A_(3r)A_(2r), or A_r A_(2r). In the independent embedding expansion, choose nested y-selection sets: intersection2r for the first pair, and intersectionr for the second. The resulting monomial has coefficient one. Thus each numerator is coefficient-primitive there, and the distinct total bidegrees separate the axes. This is the independent-embedding module, not the physical coefficient module A^2 of Section 1; conflating them would omit the factor8.

For an explicit compact acquisition, interpolate the two nonendpoint G-coefficients from e+1 scalar slopes. Each requested column becomes a rational combination of O(e^2) products of FOUR linear relative norms, retaining all known divisors and ideal weights. Local polynomial degree is four. At every odd prime, E/F is unramified and its residue size is at least five because F contains Q(i). The inherited unramified Q_res>4 theorem therefore gives exact coefficient/value equality for this raw bank; exact rational projection preserves it for the two columns. Hence V_global=C' at every odd prime.

Let S_rows be the global O_F-span of the two ACTUAL values of bV at (6). The complete global value module is

    V_global=S_rows+8 rho C'.                         (9)

At the dyadic prime, S_rows supplies the full module bV_local by (7), while 8rho C'=b rho A^2 is contained in it. At all odd primes 8rho is a unit and V_global=C'. Equality at every localization proves (9). The two rows alone are not asserted to generate the global module.

Dualize (9) after the requested coefficient transport and restore b exactly. This is valid for nonfree modules and nonprincipal coefficient ideals. Two evaluations, O(e^2) fixed-degree raw columns and polynomial-size ideal/normal-form arithmetic acquire the full two-column module with polynomial dependence on field degree and original written height. The expression8rho is fixed; its dyadic valuation grows with the base, and the algorithm does not iterate through those layers. No determinant factorization or favorable random sample is needed.

## 5. Non-generation and the exact integer-valued-closure boundary

The four U-polynomials are algebraically independent over F. After scalar extension, the coefficients G_0,...,G_e of a generic degree-e norm pencil are algebraically independent: prescribe its leading scale and its e roots in independent embedding coordinates. The selected five coefficients G_0,G_e,G_r,G_(2r),G_(3r) are therefore independent. The four U monomials in them have exponent rank four. Consequently U_1,U_2,U_3,S with S=T_1/rho are algebraically independent as well.

In these FOUR independent normalized coordinates,

    Q/rho=U_1 S+(-U_1^2-U_1 U_2-U_1 U_3+U_2 U_3)/rho.  (10)

At (U_1,U_2,U_3,S)=(1,0,0,0) its value is -1/rho. Thus it is not even integer-valued on independent A^4. In particular it is not generated by taking the coefficient polynomial algebra, or its independent-coordinate integer-valued closure, of this four-column normalized bank. The actual correlated source is essential to its integrality.

It is also not in the coefficient polynomial algebra A[G_0,...,G_e,S]. One can grade each G_j by degree one and S by degree two. An expression for Q/rho of degree four would be h_0+S h_1+S^2 h_2, with h_i integral and of degrees4,2,0 respectively. Multiplication by rho^2 and reduction modulo rho first forces h_2 divisible by rho, and then forces Q modulo rho to be divisible by T_1 modulo rho. This fails: with a=G_0,b=G_e,c=G_r,d=G_(2r),f=G_(3r), the substitution T_1=af+bc+(a+b)d=0 leaves Q=b(a+b)d(c+d), a nonzero polynomial, after localizing at a.

There is an IMPORTANT stronger-bank qualification. Over the full G-bank the following identity is exact in characteristic zero:

    Q=a b d T_1-b d(f+d)(a^2-a)
        -a d(c+d)(b^2-b)-2 a b d^2.                  (11)

Both (a^2-a)/rho and (b^2-b)/rho are integer-valued on independent A because its residue field is F_2, and 2/rho belongs to A. Therefore Q/rho IS generated after adjoining T_1/rho and these endpoint integer-valued polynomials to the full G-bank. The right side uses terms of G-degree five which cancel to degree four. Thus the new homogeneous two-column module illustrates a useful cancellation of larger-degree integer-valued expressions; it is not a separation from full independent-coordinate integer-valued closure of the entire G-bank. This qualification is consistent with (10), whose independent coordinate space is different.

## 6. Arithmetic radius gain and the unresolved recursive question

Put n=[E:Q], f_0=[F:Q], so n=e f_0. The exact divisor rho has absolute F-norm two. For the SAME numerator polynomial and the SAME homogeneous evaluation bound, division by rho reduces the squared norm of its full Gaussian norm by a factor two. Q has holomorphic degree4e before Norm_(F/Q(i)), and degree2n afterwards. Consequently its isolated improvement to an energy threshold is exactly

    2^(1/(2n)).                                      (12)

Equivalently GM_F |rho|^2=2^(2/f_0), which is raised to power1/(4e). The previous T_1/rho correction had degree2e and factor2^(1/n). These statements measure only the arithmetic divisor; they do not assert any particular geometric norm or actual passing threshold for Q/rho.

Taking k copies of the present correction gives degree4ek and divisor rho^k, so the same normalized factor (12) persists. More generally products of the known first and second corrections over blocks E/F_i and with arbitrary multiplicities contribute absolute top-field divisor norm2^(sum_i k_i e_i), while their total physical degree is at least2 sum_i k_i e_i. Their isolated arithmetic threshold factor is therefore at most2^(1/n). All parallel degrees and multiplicities must be counted; multiplying already known divisors does not accumulate a growing radius gain.

Further JOINT value resaturation of a correlated tensor space is not bounded by this last product calculation. A genuine recursive theorem would have to acquire that enlarged module and quantify its extra divisor, its actual homogeneous metric, total degree, written rank and original-word readout. The two-column acquisition (9) supplies none of those missing uniform assertions by itself. Generic q-ordering already prices fixed-block value acquisition; the advance here is the explicit two-word all-precision formula and its exact comparison with the normalized four-column and full G-bank closures.

Review record: all four full working-copy and final repository-copy analytical readbacks through (12), Sections 1--6 PASS, including the growing-base valuation qualification, independent-embedding factor8, full-G endpoint identity and exact normalized divisor price. Promotion changed only links and review metadata; this factual final-review update changes no mathematical body or citation. Publication is separately controlled.

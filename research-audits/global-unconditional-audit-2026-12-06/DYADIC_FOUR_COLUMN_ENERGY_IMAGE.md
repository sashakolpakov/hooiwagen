# An exact dyadic four-column mixed image after retaining energy

Analytical continuation, 2026-12-09. Root derived the quartic jet and four local interpolation points; proof auditor and Socratic peer independently checked the communicated argument. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. Source, image and exact statement

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta_(2n), and O=R tensor Z_2. The dyadic valuation satisfies v_pi(2)=n and the residue field is F_2. In power-basis coordinates put q=sum x_i^2, S=sum i x_i, L=sum 5^(i-1)x_i, tau=sigma_(-3), and W=x^3 tau(x).

For any odd prime p use the ORIGINAL unbounded source A={x in R:S(x)=-n,q(x)=1 mod p}, which contains -e_n. Let Gamma_D be the ACTUAL q=1 image of the complete integral-valued total-degree<=D bank P(q,L,W), with global source identities removed as in the energy-retaining theorem. Its positive-radius reference {q=1,S=-n} has zero identity kernel in L,W, so image polynomials have unique representatives F(L,W).

For V4=span_K{1,L,W,LW}, put T_D=(Gamma_D intersect V4) tensor Z_2. For EVERY D>=2,

    T_D=O + O A0 + O Y0 + O A0Y0,
    A0=(L-1)/2, Y0=(W-1)/pi^6.                         (1)

The separate degree-one energy-retaining images in span{1,L} and span{1,W} complete to O+O A0 and O+O Y0. Thus their degree-two products already generate(1). This is a DYADIC four-column equality, not a global odd-prime module or a larger-bank claim.

## 2. The quartic jet

Modulo pi^7, 2=0 since n>=8. Write x=sum_(j=0)^6 a_j pi^j, a_j in F_2. Binomial expansion gives tau(pi)=pi+pi^4+pi^5 modulo pi^7, hence tau(x)-x=a_1 pi^4+a_1 pi^5+a_3 pi^6. Therefore

    W=a_0+a_1(1+a_0)pi^4
               +a_0(a_1a_2+a_3)pi^6 mod pi^7.           (2)

Indeed W=x^4+x^3(tau(x)-x). The pi^5 coefficient is a_0a_1(a_1+1)=0; the degree-two coefficient of x^3 is a_0(a_2+a_1), giving the displayed pi^6 term. These are residue digits, so a_j^2=a_j.

In power coordinates a_0=sum x_i and a_1=sum(i-1)x_i modulo2. Thus S mod2=a_0+a_1 and q mod2=a_0. Even S gives a_1=a_0, proving W-q is divisible by pi^6 throughout the dyadic score fiber. The degree-one polynomials P_L=(L-q)/2 and P_W=(W-q)/pi^6 are globally R-valued on A: their dyadic integrality was proved, and their denominators are units at every odd prime. Their images are A0,Y0; their product is an integral degree-two lift of A0Y0.

At q=1 and even S one has a_0=a_1=1, so

    Y0 mod pi=a_2+a_3=sum_(i=3 mod4) x_i mod2.          (3)

Use binom(j,2)+binom(j,3)=binom(j+1,3) and its parity to obtain the last identity. Changes by 2u preserve the jet since v_pi(2)>=8.

## 3. Four exact local points

Choose binary vectors b_0=e_2 and b_1=e_1+e_2+e_3+e_4+e_8. Both have S even, L odd and q=1 modulo4. Their residues in(3) are zero and one. Neither lies in the F_2 row span of S,L, whose four elements are the zero, all-coordinate, odd-index and even-index patterns. This holds for every dyadic n>=8.

The row map (S,L):Z_2^n->Z_2^2 is onto, since its first two columns have determinant3. For each b_e and each l=1,3, solve by a change 2u for a=b_e+2u with S(a)=-n,L(a)=l. Both target differences are even. This preserves q(a)=1 modulo4 and the jet residue.

Let Lambda=ker(S,L) over Z_2. Its reduction is the full codimension-two kernel. Since b_e is outside the row span, choose v in Lambda with a dot v odd. Also q(v) is even because L(v)=0 and all L coefficients are odd. Along 2t v,

    [q(a+2t v)-q(a)]/4=t(a dot v)+t^2 q(v).             (4)

This polynomial reduces to t modulo2 and has odd formal derivative everywhere. Hensel lifting reaches (1-q(a))/4. The resulting x_(e,l) has EXACT q=1,S=-n,L=l and Y0=e modulo pi. These are local existence witnesses; no bounded global words or p-adic enumeration are asserted.

At these four points A0 is exactly zero or one, independently of Y0 being zero or one modulo pi. The evaluation matrix on {1,A0,Y0,A0Y0} reduces to the full binary Cartesian grid matrix, whose determinant is one. It is invertible over O.

## 4. Upper containment and scope

The source A is dense in the entire dyadic score fiber. In an ordinary integral kernel basis for S, approximate a local point modulo 2^k and impose the coordinates of -e_n modulo p. CRT gives original A-words with exact score. Thus any integral lift P of ANY finite degree takes values in O on the dyadic score fiber, by continuity and closedness. At x_(e,l), its value equals its q=1 image F(L,W).

Expand any four-column image F uniquely in {1,A0,Y0,A0Y0}. All four evaluated values lie in O, so the inverse unit matrix forces every coefficient into O. The same upper containment holds after completion, since the four evaluations are continuous and O is closed. The explicit degree-two lower lifts prove(1); the same argument and the degree-one lower lifts give the two-column equalities.

This controls every complete energy-retaining lift whose FINAL image lies in the four-column space, even at higher lift degree. It is confined to dyadic arithmetic on this canonical q=1,S=-n source. It proves neither a continuous norm ceiling nor failure of higher L/W-degree banks, other scores or ideals, extra readings, genuinely capped source arithmetic or implicit tensors. No uniformly passing relation is supplied.

The [energy-retaining exact-score proof](ENERGY_RETAINING_EXACT_SCORE_IMAGE_READOUT.md) supplies the image and zero-identity-kernel interface. The [scalar parity-closure note](SCALAR_PARITY_CLOSURE_ON_EXACT_SCORE_FIBERS.md) supplies the scalar comparison and posed the four-column mixed question. The additional proof here is the quartic jet and four-point local grid. Existing ONE-quadratic and exact-score acquisition price the finite modules. The explicit lower lifts have constant formal degree and polynomial written height in n. The upper proof uses four local points, not an algorithm for finding a minimum or a new solvability oracle.

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.

# Complete radial-plus-linear-quartic joint modules on unitary ideals

Research audit, 9 December 2026. All four full working- and final-copy reviews through (8), Sections1--8: PASS (proof auditor/author, root, Socratic peer and results auditor). Mathematical body and citations are frozen after all four final reviews. This determines every joint division for an arbitrary radial polynomial plus ONE linear quartic reading. It includes all energy powers and a sharp continuous-evaluation limitation. Higher powers of the quartic reading, mixed q^a W terms and additional taps are not covered. No mathematical execution is used.

## 1. Actual ideal, complete module and scope

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], pi=1-zeta and tau(zeta)=zeta^(-3). Give an actual fractional ideal I with I bar(I)=R, with canonical integral unimodular coefficient metric q(x)=Tr_K/Q(x bar(x))/n. Equivalently I=J_0/bar(J_0) for some fractional ideal: conjugation-fixed primes have I-valuation zero, and opposite valuations at exchanged primes can be allocated to J_0. This is an existence assertion; the algorithm is not given a generator of J_0. Put W(x)=x^3 tau(x), J=I^3 tau(I), and note N(I)=N(J)=1.

For d>=1 let Int_<=d(Z,R) denote the K-polynomials of degree at most d taking integer arguments into R. Its R-basis is binom(T,j),0<=j<=d, by the ordinary integer Newton identity. Define the COMPLETE joint coefficient module

    C_d={P(T)+bY:deg P<=d, b in K,
                  P(q(x))+b W(x) in R for every x in I}.

Acquire r in J^(-1) with r=1 modulo pi^4 in R_2=R tensor Z_2. Then

    C_d=Int_<=d(Z,R)+J^(-1)Y+R (T-rY)/pi^4,
    [C_d:Int_<=d(Z,R)+J^(-1)Y]=16.                         (1)

Here T and Y are formal independent coordinates. For d=0 the module is only R+J^(-1)Y, as follows by testing x=0 and then using the complete ideal span of W-values. That span is J: a coherent local generator b of I has W(b) generating J locally, and density supplies actual words with the same required valuations. Formula (1) permits arbitrarily high radial degree, but the coefficient of Y is constant; products T^a Y with a>0 and Y^2 are excluded.

## 2. Dyadic correlation and equal-energy sharpness

The unique dyadic prime is fixed by conjugation, so I_2=J_2=R_2. In R_2/pi^4 the characteristic is2, zeta^4=1 and tau(zeta)=zeta^(-3)=zeta. Thus tau acts identically and, for x=sum_(j<n)c_j zeta^j,

    W(x)=x^4=sum_j c_j modulo pi^4.

The last expression is the parity, represented by0 or1. Since q(x)=sum_j c_j^2 in the coefficient basis, it has the same parity. Therefore

    W(x)-q(x) belongs to pi^4 R_2 for every x in R_2.        (2)

There are two local points with EXACTLY the same energy and quartic values differing at depth4: z_1=1+zeta and z_2=1+zeta^2 have q(z_1)=q(z_2)=2, pi-valuations1 and2, and W-valuations4 and8. Their W-difference consequently has valuation4. If P(q)+bW is integral on the completed source, subtracting these two values forces

    pi^4 b in R_2.                                        (3)

Density of actual I-words in I_2 justifies testing completed-source points: polynomial evaluation is continuous and the target lattice is closed. This does not assert that every local shell point is approximated by global points on that same shell.

## 3. Odd-prime separation without exceptional primes

Fix an odd rational prime p. Choose ONE semilocal generator t of J_0 at all primes above p and put b_0=t/bar(t). It generates I_p and satisfies b_0 bar(b_0)=1 exactly. Thus q(b_0 z)=q(z), while W(b_0 z)=W(b_0)W(z). An arbitrary generator of I_p is not asserted to be norm one. This coherent chart is proof-only; the output construction does not need t,b_0 or J_0.

Fix an output prime P above p and put c=b W(b_0). All points z=1+zeta^j for odd j have q(z)=2. If c had negative P-valuation, integrality of P(2)+cW(z) would force all W(z) to have one common residue a modulo P. Multiplying W(1+T)-a by T^3 gives

    T^6+3T^5+3T^4+(2-a)T^3+3T^2+3T+1.                    (4)

It is monic of degree6 in every odd characteristic. The n primitive2n-th roots T=zeta^j remain distinct modulo P because p does not divide2n. Since n>=8, (4) cannot vanish at all of them. Therefore c is integral, which proves

    b belongs to J_p^(-1) at EVERY odd p.                  (5)

No denominator or scalar-scaling argument at p=3 is omitted. Notice that the odd separation used only equal-energy points, not variation of the radial polynomial.

## 4. The scalar radial ring is exactly Int(Z,R)

For every rational prime p, the completed energy image q(I_p) is all of Z_p. At odd p use the norm-one chart above and the coefficient identity q(z)=sum_(j<n)c_j^2. Every residue a modulo p is represented with a nonsingular coordinate: fix one coordinate1 and represent a-1 by two squares, possible because two subsets of F_p of size(p+1)/2 must intersect. Lift at the coordinate1 by ordinary Hensel. At2, I_2=R_2. Choose s in{1,...,8} with s=a modulo8. Set s-1 coordinates equal to1 and one coordinate to a square root of a-s+1, which is1 modulo8 and therefore an odd square in Z_2. The remaining coordinates are zero. There are enough coordinates since n>=8.

Consequently a K-polynomial P satisfies P(q(x)) in R for all original x in I if and only if P belongs to Int(Z,R). For the forward implication, density extends integrality to I_p and the displayed surjectivity gives P(a) in R_p for every a in Z_p. In particular P(m) is integral at every prime for each integer m, so is in R. Conversely q(I) is integral and Int(Z,R) has the required values. Newton differences then identify its exact degree-d coefficient module with sum_(j=0)^d R binom(T,j).

This local surjectivity is not a global shell-occupancy theorem. It supplies no original word of a specified integer energy and does not assume that global points on a fixed shell are dense in its local shell.

## 5. Deterministic CRT and global completeness

Compute J and J^(-1) from the actual ideal basis. Since J_2^(-1)=R_2, its reduced rational power-basis coordinates have odd denominators. Take their positive odd common denominator D_0 and the integral ideal M=D_0 J^(-1), coprime to pi. Extended ideal HNF/CRT acquires v in M with v=D_0 modulo pi^4 R. Set r=v/D_0. Then r is in J^(-1), r-1 is in pi^4 R_2, and rW(I) is integral. The computation has polynomial bit cost and output height in n and the ORIGINAL ideal height beta. No norm-equation solver or unknown principal generator is needed.

Conditions (3) and (5) give b in pi^(-4)J^(-1). Since r generates J^(-1) at pi, acquire t in R such that b+t r/pi^4 is in J^(-1). Subtract t(T-rY)/pi^4 and that separate integral W-term. The remainder is a polynomial P_0(T) taking q(I) into R. Section4 puts it in Int_<=d(Z,R); its degree stays at most d because d>=1. This proves the containment in (1); the reverse containment follows from (2), odd integrality and the scalar radial ring.

The additional generator has annihilator exactly pi^4 R modulo the separate module: its Y coefficient forces t r/pi^4 in J^(-1), which is equivalent to t in pi^4 R. Its quotient has size Norm(pi^4)=16. Formula(1), the Newton basis and ordinary HNF acquire the whole module with polynomial bit cost in n,d+1,beta. Degree-dependent factorials in binom(T,j) have polynomial log height in numerical d. No geometrically short choice of r is asserted.

This joint division is outside even the separately integer-valued product bank. An actual I-word has odd energy m by density at2; W(0)=0 is an actual base value. At the independent pair(T,Y)=(m,0), (T-rY)/pi^4 is nonintegral. Every finite R-linear sum of products separately integer-valued on q(I) and W(I) would be integral there.

## 6. Every two-column energy power has the same module

Restrict to P(T)=A T^k for any k>=1. Formula(1) first gives b in pi^(-4)J^(-1). At every odd p the separate quartic term is integral and q(I_p)=Z_p, so testing the energy1 forces A integral. At2, testing x=1 gives A+b integral. Conversely q(x)^k has the same parity as q(x), hence q(x)^k-W(x) belongs to pi^4 R_2; these conditions suffice. The exact result is

    {(A,b):A q(x)^k+bW(x) in R for all x in I}
       =(R directsum J^(-1))+R(pi^(-4),-r pi^(-4)).          (6)

Equivalently T^k-T takes integer values divisible by2, so (T^k-T)/pi^4 belongs to Int(Z,R). Thus the acquired generator can use T^k in place of T. Its index is again16. The equality includes k=2, where both physical degrees are4, as well as arbitrarily high k. Actual evaluation and downstream physical-degree work charge numerical k; compressed exponent notation does not make that work free.

## 7. Arbitrary coefficient metrics and the continuous-circle ceiling

Give any nonzero projective R-submodule of C_d any positive K-Hermitian coefficient metric, compatible at conjugate embeddings. Let U be its first semistable term and lambda its SQUARED normalized determinant scale. The physical functions P(q)+bW have no universal linear identity: Gaussian scalar rotation isolates the W coefficient, and then varying the positive real q-value isolates P. Hence these are honest coefficient spaces.

Assume the W-coefficient functional ell_b is nonzero on U. Let A_b=ell_b(U) be its fractional image ideal and kappa_sigma>0 its squared operator norm. Formula(1) gives A_b subset pi^(-4)J^(-1), so Norm(A_b)>=1/16. Its exact quotient metric is |y|^2/kappa_sigma. Semistability of U and the saturated-kernel/quotient covolume product imply that the quotient's scale is at most lambda. Consequently

    lambda GM_sigma kappa_sigma
       >=Norm(A_b)^(2/n)>=16^(-2/n).                       (7)

Indeed, in rank r>1 the saturated kernel has scale at least lambda, while lambda^r=g(kernel)^(r-1)g(quotient); rank one is immediate. This is the coefficient-image argument already proved in the published arbitrary-metric Witt audit; the direction uses the quotient metric, not a restriction to a chosen coefficient line.

For H>0 let K_(sigma,U)(x) be the squared operator norm of evaluation at the physical continuous point x, and set E_H(U)=max_(q(x)<=H) GM_sigma K_(sigma,U)(x). Take a balanced point with every squared embedding modulus equal to H. Then q=H and every |sigma W|=H^2. Rotate all coordinates above i by one scalar exp(i theta) and the conjugate coordinates by exp(-i theta). Energy remains fixed; tau fixes Q(i), so W receives phase exp(4i theta), or its conjugate.

At each embedding choose a unit coefficient vector f_sigma attaining the b-functional norm sqrt(kappa_sigma). On this circle its value is P_sigma(H)+b_sigma W_sigma exp(+/-4i theta). The elementary Jensen formula gives average log squared absolute value at least log(kappa_sigma H^4), including zeros by integrability. Pointwise evaluation norm dominates |f_sigma|^2. Average logarithms across embeddings and the circle before taking the maximum. Thus

    E_H(U)>=H^4 GM_sigma kappa_sigma,
    lambda E_H(U)>=H^4 16^(-2/n).                          (8)

The strict canonical evaluation certificate lambda E_H(U)<1 therefore requires H<16^(1/(2n))=2^(2/n), INDEPENDENTLY of the radial degree d and of all metric cross terms. If U has zero W projection, it supplies only energy equations and leaves their original shell preimages unresolved. No field-point phase-density claim is used: the circle is in the full continuous original source I tensor R.

For an individual F=P(q)+bW with b!=0 the same Jensen argument and pi^4 bJ integral give sup_(q<=H)GM|F|>=H^2 16^(-1/n). For the two-column case with A!=0, additionally pi^4 A is integral, so the additional A-projection bound requires H<16^(1/(kn)). These statements concern the declared continuous evaluation tests only, not bounds justified on a smaller arithmetic set.

## 8. Prior credit and remaining scope

[IDEAL_CLASS_MINIMUM.md](../../IDEAL_CLASS_MINIMUM.md) supplies canonical unitary ideals of polynomial written height with integral unimodular metric and minimum at least c n. The tag W, root invariance and exact inversion are inherited from [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md). The coefficient-quotient/Jensen method is reproduced above from [WITT_ARBITRARY_METRIC_MAHLER_CEILING.md](WITT_ARBITRARY_METRIC_MAHLER_CEILING.md); no unbundled manuscript is required for it. [ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION.md](ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION.md) supplies the fixed-dimensional joint-division motivation and scalar local-isometry scope. Root proposed the uniform odd-root test and its arbitrary-radial extension; proof auditor and peers independently checked them.

The positive result is that a genuinely joint integer-valued coefficient exists uniformly, and the COMPLETE radial-plus-linear-W module is acquired exactly. Its exact index16 and bound(8) prevent presenting this specific correction as a continuous certificate at the high minima above. No conclusion is made for W^2, T^a W, several quartic taps, non-invariant isolated energies, arithmetic-conditioned shells, Schur quotients, or tensor operations leaving this honest coefficient space. A pure energy equation still needs its own original-word readout. This is a scoped arithmetic/evaluation result, not a global complexity lower bound.

All four full working- and final-copy analytical reviews through (8), Sections1--8: PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniformly adequate coefficient supplier is asserted.

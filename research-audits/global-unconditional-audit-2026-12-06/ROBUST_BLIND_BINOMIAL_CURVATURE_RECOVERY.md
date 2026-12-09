# Robust blind recovery of arbitrary-height binomial towers

Analytical proof, 2026-12-09. Root derivation; all four full working-copy reviews PASS. Full final-copy reviews by root, proof auditor, Socratic peer and as-of/results auditor PASS; mathematics and citations are frozen. This is a broader recognized-family algorithm, not unrestricted SVP.

## 1. Contract

Let K=Q(zeta_(2n)) have dyadic degree n. Supply an actual fractional ideal I, q(x)=av(alpha x bar(x)) with alpha totally positive, an integral nonzero guard d of certified house at most a FIXED D, and |N d|<=T^n for FIXED 1<T<2*3^(8/27). Fix a standard base E of degree b>=4, b=O(log^2(2n)). A smaller promised base may be enlarged to degree four. Suppose

    F=product_(j=2b,4b,...,n)(a_j+b_j zeta_(2j)),
    gcd(a_j,b_j)=1, (|a_j|-|b_j|)^2>=|a_j b_j|,
    alpha c bar(c) in E,
    d F c A O_K subset I subset bar(d)^(-1) F c A O_K,      (1)

for some unknown c in K*, E-ideal A and UNKNOWN integer layer coefficients, without a numerical coefficient-height bound. Rational common factors can be absorbed in A; unit layers are allowed. The algorithm below finds a reference and the original minimum and all ties in bounded-error quantum 2^{O_(D,T)(log^2(2n))} beta^C time, with absolute C and ORIGINAL written length beta. Failed trials are charged. The constants are not asserted practical; no benchmark is claimed.

A rational invariant Gram and an integral cyclotomic marking can first be converted to these actual rank-one ideal coordinates by the [exact field-action chart](../../COEFFICIENT_REDUCTION.md#1-identify-the-field-action-exactly), preserving the original metric with polynomial written height. Only that exact chart is used, not the subsequent approximate metric reduction.

## 2. One noisy curvature layer

In degree t>=8 let tau(zeta)=-zeta, S=zeta+zeta^(-1), pi=1-zeta and K0 the half-field. Suppose given ideals satisfy

    P subset h B subset V, h=C+pS,
    C=a^2+b^2, p=ab, gcd(a,b)=1, B extended from K0.       (2)

Put D0=P/V, an integral ideal, and M=P+tau(P). The ideal E0=(h,tau(h)) is R or pi^2 R. At odd primes its common divisor would divide C and pS; gcd(C,p)=1 and S is a unit away from two. At two, opposite parity gives a unit; both odd give v_pi(C)=t, v_pi(pS)=2. Try both E0.

Since D0 hB subset P subset hB,

    D0 tau(D0) E0 B subset M subset E0 B,
    L=(D0 tau(D0)) E0 P/M,
    D0^2 tau(D0) hR subset L subset hR.                   (3)

Let Q=N(D0)^3. An integral ideal contains its norm times R, so Qh belongs to L. Intersect L with Z+ZS and find a shortest nonzero u=C'+p'S in the exact planar norm ||u||_*^2=C'^2+2p'^2. On the true E0 trial,

    ||u||_*<=Q||h||_*.                                   (4)

The intersection and planar reduction also have polynomial bit cost on false trials, including fractional L. No full-dimensional shortest vector, divisor enumeration, or numerical-Q loop is used.

## 3. Resultant separation

Write H=max(|a|,|b|). For ab!=0 and |a|!=|b|, the reciprocal quadratic f(X)=pX^2+CX+p=(a+bX)(b+aX) has distinct nonzero reciprocal rational roots. A reciprocal g(X)=p'X^2+C'X+p' sharing one root shares both and is proportional to f. When p'=0 its only root is zero. Thus u not proportional to h gives a nonzero resultant, using the actual degree of g.

The group R/(h) is generated additively by 1,zeta: gcd(p,N(h))=1 and f(zeta)=0 reduce all powers modulo (h). Evaluation therefore maps the Sylvester cokernel onto R/(h), since both polynomials vanish there and its coefficient positions include 1,zeta. Hence N(h) divides the nonzero resultant. Hadamard and (4) give

    H^(2t)<=(a^t+b^t)^2=N(h)
       <=|Res(f,g)|<=Q^2||h||_*^4<=36Q^2 H^8.             (5)

Consequently H^(2t-8)>36N(D0)^6 forces every shortest u on the true trial to be proportional to h. Divide its two coefficients by their gcd and choose positive C to recover h, since gcd(C,p)=1. Test C+2p and C-2p for nonnegative integer squares and recover a+b,a-b, retaining only primitive integral pairs satisfying the safe split in (1). Different accepted choices for the same h have identical absolute square.

If the inequality fails and log N(D0)/t<=w0, then

    H<=(36 exp(6w0 t))^(1/(2t-8))<=2 exp(6w0), t>=8.      (6)

Enumerate primitive pairs in this FIXED box alongside the at most two planar candidates. The exceptional ab=0 or |a|=|b| have H=1. Below w0=4log T, so ceil(2 T^24) is a uniform box bound; the exact smaller bound from (5) may be used per node. These constants do not depend on original coefficient heights, but may be large.

## 4. Recursing on intervals

For every candidate positive h, the exact allowable half-field endpoints are

    V0=(V/h) intersect K0,
    P0=((P/h)^(-1) intersect K0)^(-1).                     (7)

Reject P0 not subset V0. Their valuation endpoints are max_(Q|q) ceil(v_Q(V/h)/e(Q/q)) and min_(Q|q) floor(v_Q(P/h)/e(Q/q)). Their difference times each e is bounded by the old width at Q. Sum with residue-degree weights to get

    log[V0:P0]/[K0:Q] <= log[V:P]/t.                      (8)

A true h preserves the true residual B. The number of candidates per level is constant at fixed w0, so logarithmic depth gives n^{O_(w0)(1)} paths.

At the original root put H_I=alpha I bar(I), G=d bar(d), P=G H_I, V=G^(-1) H_I. Then P subset F bar(F)(alpha c bar(c))A bar(A)O_K subset V, with normalized width 4log|Nd|/n<=4log T. Its top curvature has the form (2), with the remaining ideal extended from the half-field. Repeated (2)--(8) therefore recover a path with every correct curvature. Pick any binomial representative for each, and form F'. On that path F'bar(F')=Fbar(F); replacing c by cF/F' preserves (1) and its metric condition. No unknown phase is needed during curvature recovery.

## 5. Original-height reset, including false paths

The Socratic peer supplied the following reset. Suppose S0 R subset P subset V subset S0^(-1)R, with positive integer S0 acquired from denominator/HNF bounds. After any accepted h and nonempty (7), BOTH extremal extended ideals B_-=P0 R and B_+=V0 R obey P subset h B_± subset V. Thus the same sum sandwich gives

    E0^(-1) M subset B_± subset (D0 tau(D0) E0)^(-1) M.

Since S0 R subset M subset S0^(-1)R, E0 contains 2R, and D0 tau(D0) contains N(D0)^2R, the symmetric reset

    S1=2N(D0)^2S0,
    S1 O_(K0) subset P0 subset V0 subset S1^(-1) O_(K0)   (9)

works independently of h, including false retained paths. By (8), log N(D0)<=w0 t; summing over halving t increases log S0 by only O(w0 n+log n).

Before acceptance, every trial L contains 2N(D0)^2 S0^2 R: P/M contains S0^2R, and the other factors contain 2N(D0)^2R. Its planar shortest vector is no larger than that constant polynomial. Therefore every recovered primitive curvature has polynomial ORIGINAL bit height even on a wrong E0 trial. Small-catalogue candidates have bounded height. Their logarithmically many lifted products, divisions, and failed endpoint tests retain polynomial original height. This avoids compounding a height exponent at successive levels.

## 6. Recovering the reference and original minimum

For each curvature path invoke the [unary ideal-interval algorithm](IDEAL_INTERVAL_DESCENT.md) on P'=bar(d)I/F', V'=I/(dF'), alpha and E. Their index is |Nd|^2<=T^(2n). With its bounded quantum error it declines or returns C'=c'A'O_K with P' subset C' subset V' and alpha c'bar(c') in E. Verify these exact conditions. Let L'=F'C'. Then dL' subset I subset bar(d)^(-1)L'.

Every accepted F' has the actual safe-binomial split proved in Section 7 below: at a layer with C=a^2+b^2 and p=|ab|, the arm weight is (C-2p)/C>=1/3 and the two mixed weights are p/C. Unit factors give orthogonal splits. The complete-list proof applies uniformly in coefficient heights and arbitrary positive base weight.

Multiplying a shortest word of L' by d gives mu(I)<=D^2mu(L'). Every original minimizer x has bar(d)x in L' through D^4mu(L'). List that complete reference ball, divide by bar(d), test original membership, and compare ORIGINAL grades. This recovers every minimum and all ties. Its cost is 2^{O_D(b+log(2n))} times polynomial written arithmetic, including rejected reconstructed pairs. Every accepted path is a complete valid solver; it need not be identified as the originally promised path.

Recognition has n^{O_T(1)} paths, exact planar/HNF operations and polynomial ORIGINAL heights by (9). The final interval calls, amplification across the full finite search, and base/tower lists give 2^{O_(D,T)(log^2(2n))} beta^C with absolute C. Positive outputs are exactly verified; completeness has the inherited bounded quantum error. Exhaustion declines the family, not the unrestricted lattice problem.

## 7. Self-contained complete list on the safe reference

Here is the required special case of the earlier all-depth tower theorem, including its cost. On one quadratic layer write X=zeta_(2t), Y=X^2 and the parent word as f(u+Xv), where f=a+bX and u,v lie in the same actual lower-field ideal U. The inherited lower metric q0 is invariant. Orthogonality of the two relative power blocks gives

    q(f(u+Xv))=q0(au+bYv)+q0(bu+av).

Set H=Cq0, C=a^2+b^2, rho=(C-2|ab|)/C and w=|ab|/C. Direct expansion gives

    q(f(u+Xv))=rho(H[u]+H[v])
                  +w H[u+epsilon v]+w H[u+epsilon Yv],   (10)

where epsilon=sign(ab) when ab!=0. The safe inequality gives rho>=1/3 and w<=rho; rho+2w=1. When ab=0, use only the orthogonal arm readings, with rho=1. All readings lie in U, since Y and epsilon are unit scalar rotations. At each lower level the same argument uses its actual inherited metric, including all preceding C factors. The final base weight is the positive E-weight alpha c'bar(c') times those scalars.

Any two distinct active readings determine u,v: the only nontrivial inverse is a nonzero scalar difference of the two mixed rotations. A nonzero word has at most one zero reading. The total reading weight is 1+rho and the largest weight is at most rho. Hence nonzero readings have total weight at least one, proving mu(parent)=mu(H); the vector (u,0) for a shortest u attains equality. This applies to nonprincipal U using its ordinary integer basis.

Normalize squared grades by that common minimum. If a word of grade t has a zero reading, some other reading has grade <=t; those two reconstruct it with one nonzero recursive record. Otherwise let a0<=b0 be its two cheapest reading grades and w0 the first reading's weight. Since w0<=rho,

    t>=w0 a0+(1+rho-w0)b0>=b0+rho a0>=b0+a0/3.

For 0<=a0<=b0, expanding the last cube gives t^3>=a0^3+b0^3. Thus a word through a fixed normalized cap R>=1 has a reconstruction using at most R^3 nonzero bottom records; all bottom nonzero grades are at least one. Both selected child grades stay within R. This also covers the orthogonal unit-layer case.

Compute one complete list at the SAME cap R at every depth. At a parent try all pairs of distinct readings and all two values in the child list, including zero; solve the two equations, test actual membership and grade, and deduplicate in ordinary coordinates. The preceding selection proves completeness. With l=log2(n/b), each reconstruction tree has at most 1+l ceil(R^3) nodes, constant reading choices per node, and at most R^3 nonzero bottom records. Packing bounds the bottom list by (1+2sqrt(R))^b. Hence every list has log-size O_R(b+log n). Every level tries at most a constant times the SQUARE of its child list size, so every failed pair and empty branch fits the same 2^{O_R(b+log n)} cost.

At the bottom obtain the minimum by exact ordinary SVP in rank b. For an integer r>2sqrt(R), compute a closest representative to zero in every class modulo rU. There is at most one point through R mu(U) per class, since distinct such points have distance at most 2sqrt(R mu(U)), whereas class separation is at least r sqrt(mu(U)). These r^b exact CVPs therefore list the full cap, including ties. Deterministic single-exponential exact SVP/CVP is the standard finite-dimensional primitive, with polynomial written-height cost; no unpriced base oracle is assumed. All exact SVP/CVP operations use rational Gram inner products in ordinary integer coordinates; no algebraic Cholesky extension is needed. A direct source is [Micciancio--Voulgaris](https://doi.org/10.1137/100811970).

All retained words have polynomial written height from an eigenvalue lower bound on their positive rational Gram and the cap. Rejected pair reconstruction applies only inverses of known field-scalar differences to bounded child coordinates, so it has the same polynomial bit bound. The acquired F',c',A' and all transported Grams already have polynomial ORIGINAL height. Taking R=D^4 proves the complete-list contract used in Section 6 without importing an unpublished list theorem.

## 8. Credit and remaining scope

The additional step is noisy planar recovery (3)--(6) followed by interval contraction and the all-path reset (9). Exact-equality binomial and reciprocal-curvature recognition are prior work in the separate unpublished, unbundled workspace manuscripts `research-audits/dyadic-single-row/BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md` (SHA256 f9d9c319e894d38f702a29827e0863049353870c4779410e94b1f9908248b33f) and `research-audits/dyadic-single-row/RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md` (SHA256 bbde3eadd3c4ba3eb3a5c89e389d4050e3b21e3dc9f5920912112003d16c58c2); the necessary algebra is reproduced above. The operative [unary interval companion](IDEAL_INTERVAL_DESCENT.md) reproduces the required theorem from the unpublished, unbundled `research-audits/dyadic-single-row/DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md`, reviewed at SHA256 2697eb1c62b68a82f47ac91945f9b6de121fab3cfc554eba371c83500dc4ca15. Section 7 reproduces the needed special case of the unpublished, unbundled `research-audits/dyadic-single-row/ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md` (SHA256 789622c5a1eb9b01e6530c66bf7ab53ae1df0b12bbd841906fcf3a81ab484697), with a simpler cubic leaf bound. These external manuscripts are attribution, not omitted operative proof dependencies.

This removes the fixed coefficient-height restriction on UNKNOWN safe-binomial layers under the stated bounded guard, retaining the guard's norm/house bounds, a small base and the tower shape. An unknown guard of fixed house D can additionally be tried by the existing n^{O_D(1)} coefficient catalogue, charging every failure. No uniformly available reference data, passing general mixed certificate, or unconditional global SVP bound is supplied.

All four full working-copy and full final-copy reviews PASS. Mathematical body and citations are frozen; mathematical execution is not part of this proof.

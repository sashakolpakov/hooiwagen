# Exact scalar parity closure after retaining energy

Analytical companion, 2026-12-09. Root requested an exact all-degree audit of the parity seed from the energy-retaining image theorem. Proof auditor derived the local regular-point argument and degree-preserving global lifts. This concerns the SCALAR q/L bank only; W-containing mixed corrections remain separate. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. The source and the two coefficient images

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, and use ordinary power-basis coordinates x_1,...,x_n on R. Put q(x)=sum x_i^2, S(x)=sum i x_i and L(x)=sum 5^(i-1)x_i. Fix integers s,B and an odd prime p. The actual UNBOUNDED source is A={x in Z^n:S(x)=s,q(x)=B mod p}. It is nonempty by the local argument and integer normal forms below.

For numerical D>=0 let C_D be the complete R-coefficient module of P(U,V) in K[U,V] of total degree<=D with P(q(x),L(x)) in R for every x in A. Let T_D(B) be its ACTUAL image under U=B. The theorem is

    T_D(B)=Int_D(B+2Z,R)
          =sum_(j=0)^D R binom((V-B)/2,j),
    {F in K[V],deg F<=D:F(L(x)) in R for all x in A}
          =Int_D(Z,R)=sum_(j=0)^D R binom(V,j).           (1)

Int_D(T,R) means degree<=D polynomials taking every integer in T into R. The formal specialization U=B need not have any GLOBAL original word. B may be negative or the real energy/score fiber empty. No capped occupancy is asserted.

The two-row map (S,L):Z^n->Z^2 is surjective: its column1,2 and column1,3 minors are 3 and22, with gcd one. Integer normal forms acquire a particular solution for every integer pair and a full kernel Lambda of rank n-2. Tensoring at any prime gives the entire local kernel, not a finite-index substitute. The heights are polynomial in n and the written target pair; coefficients5^(i-1) have O(n) bits.

## 2. Exact local quadratic images

At an odd prime l, prescribe exact S=s,L=v in Z_l and choose a local point x0. Restrict q to x0+Lambda tensor Z_l. Its quadratic matrix has rank at least n-4 modulo l, because each hyperplane restriction lowers rank by at most two. Any affine quadratic of rank>=3 over odd F_l has a regular point at every level. A nonzero radical linear term solves directly; otherwise complete the square and use a nondegenerate ternary diagonal subform. Two square-multiple sets of size(l+1)/2 intersect to give every nonzero target with nonzero vector; fixing the third coordinate to one gives a nonzero vector for target zero. A unit derivative permits Hensel lifting, preserving S,L. Hence every exact q-value is attained.

At2 the necessary condition is q=L modulo2. Fix S=s,L=v and choose x0 in Z_2^n. Every u in Lambda has q(u) even. In a basis matrix U for Lambda the polynomial

    f(t)=[q(x0+U t)-q(x0)]/2

has coefficients in Z_2. Its reduction has alternating polar matrix equal to the ordinary dot product restricted to ker(S,L) modulo2, with rank at least n-4>=4. Primitivity of (S,L) ensures that reduction of the kernel is the full codimension-two kernel. The evenness of q on that kernel makes the restricted matrix alternating.

An affine quadratic over F_2 with polar rank>=4 attains BOTH values at regular points. Restrict to a nondegenerate four-dimensional polar subspace and fix other variables. Its quadratic Boolean function splits into two nondegenerate planes. Each plane has value counts3 and1 in some order, so the four-plane has at least6 points of each value. The FORMAL derivative of f modulo2 is an invertible alternating matrix times these four coordinates plus a constant vector, and vanishes at at most one point. Thus each level has a unit derivative. Square terms are allowed: their Boolean values affect the counts but their formal derivatives vanish; these are not confused in this argument.

For an exact target u=v mod2, [u-q(x0)]/2 is in Z_2. Lift a regular residue solution of f to that target by Hensel, keeping S,L fixed. This proves

    image(q,L on S=s over Z_l)=Z_l^2 for odd l,
    image(q,L on S=s over Z_2)
                      ={(u,v) in Z_2^2:u=v mod2}.        (2)

## 3. Actual-source density and the global image equality

The full ordinary score fiber S=s has an integer point and primitive kernel. At the source prime p, its integer points are dense in the exact local score fiber; restricting to the open-and-closed condition q=B mod p gives exactly that local congruence source. At a different prime l, keep one actual admissible point modulo p and approximate an arbitrary local score-fiber point modulo l^k in the acquired kernel coordinates. CRT gives actual source words. Therefore the closures of A have q/L images Z_l^2 for odd l!=p, (B+pZ_p) times Z_p at l=p, and the parity set in(2) at2. Nonemptiness of A follows already by solving the odd-p quadratic modulo p on any exact integer (S,L) fiber and lifting those kernel coordinates to integers.

Let P belong to C_D and F(V)=P(B,V). Fix any integer v=B mod2. At EVERY prime l, (B,v) is in the preceding local image. Approximate a realizing local word by actual A-words. Continuity and closedness of R tensor Z_l give F(v) in R tensor Z_l. Intersection over all rational primes gives F(v) in R. This proves T_D(B) is contained in Int_D(B+2Z,R), without claiming a global word at q=B,L=v.

Conversely for every0<=j<=D use the explicit lift

    P_j(U,V)=binom((V-U)/2,j).                            (3)

It has TOTAL degree j and is integer-valued on all original words because L-q is even. Its specialization is binom((V-B)/2,j). Newton finite differences show these form an R-basis of Int_D(B+2Z,R): substitute V=B+2T and use values at integers0,...,D. This proves the first equality in(1), including degree preservation and global attainment of every coefficient vector, not merely separate local possibilities.

For the direct source module, L takes every integer value on A. Fix an integer pair S=s,L=v by normal forms; the odd-p residual quadratic above attains B modulo p on its kernel, and an integer lift is an actual word of A with that exact L. Hence direct integrality is exactly integer-valuedness on Z. Ordinary Newton differences give the second basis in(1).

## 4. Finite degree, index and the price of this scalar image

Both modules in(1) have R-rank D+1. The direct module is contained in the image module, because integer-valuedness on all Z implies integer-valuedness on B+2Z. Their respective Newton bases have leading coefficients 1/j! and 1/(2^j j!), so the triangular determinant comparison gives the exact ordinary lattice index

    [T_D(B):Int_D(Z,R)]=2^(n D(D+1)/2).                 (4)

This is independent of B,s and the odd source prime p. For ANY same compatible positive coefficient metric, the normalized squared ambient determinant scale of the larger image divided by that of the direct module is therefore 2^(-D): raise the index to -2/[n(D+1)]. This concerns ambient determinant scale, not a first slope, a pointwise evaluation margin or an acquired successful relation. The complete higher-degree scalar gain in this example is exactly the parity-rescaled integer-valued bank; no additional q/L division is hidden beyond it.

The displayed bases can be written directly with coefficient bit lengths polynomial in n,D,log(2+|B|). In particular no enumeration up to numerical |B| is required. The factorial contribution is O(D log(D+2)), and translation by B contributes O(D log(2+|B|)). The whole source bank P(q,L) has binom(D+2,2) formal columns and physical degree at most2D. The already acquired ONE-quadratic/exact-score/residue procedure also obtains its full coefficient lattice, using a downward q/L bank of O((D+1)^2) features. Its numerical n,p,D and written s,B costs, all p states if requested, and fixed ORIGINAL-height exponent remain charged. The exact image and its Newton basis have only D+1 native columns. No finite list of occupied cap classes or global q=B points is acquired by this equality.

## 5. Prior credit and a concrete remaining mixed comparison

The tracked [QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md), [QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES](QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES.md) and [EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION](EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION.md) supply the whole-source and actual-image arithmetic. [ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION](ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION.md) already gives a stronger fixed-dimensional joint division example. The [energy-retaining exact-score companion](ENERGY_RETAINING_EXACT_SCORE_IMAGE_READOUT.md) specializes the parity seed to the acquired fine code and proves strictness even after the ell/W sphere image. The present result is the exact ALL-DEGREE scalar closure of that seed for the specified canonical chart; it is not a new general acquisition algorithm.

A concrete next mixed local question uses the SAME source and grade. Let A_L be the degree-one actual image from complete P(q,L), and A_W the degree-one actual image from complete P(q,W), where W=x^3 sigma_(-3)(x). Their products are integral image elements in span_K{1,L,W,LW}. They lie in the intersection of that four-column target span with the degree-two actual image from complete P(q,L,W). Is this inclusion strict after dyadic localization? A positive answer would exhibit a genuinely joint correction beyond BOTH separately energy-retained banks; a negative answer at this degree would be only an exact four-column calculation. The complete ONE-quadratic acquisition and image/intersection are already priced, but no result for this comparison is assumed here.

The theorem does not identify the scalar part obtainable by arbitrary W-containing lifts that cancel only after q=B, and does not cover arbitrary unitary ideals, different score/reading charts, exact occupied shells or capped source modules. In particular it supplies no general mixed-bank obstruction and no uniform separated norm margin.

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.

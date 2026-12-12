# Affine hash occupancy and the shortest vector in a tagged embedding

Take R=ℤ[X]/(Xⁿ+1), n a power of two, and let q₀ denote squared coefficient norm. For a rational coefficient-space target τ, one proposed embedding of CVP has words (x,y) satisfying φ(x)=b y(ω) and objective

    q₀(x−τy)+a q₀(y),       a>0.

The check is homogeneous over R. At a root tag y, normalizing by y makes the condition φ(x/y)=b. Two additional requirements are therefore necessary for recovering a closest point from the root-tagged first shell. The shortest homogeneous-kernel cost must exceed the retained target cost, and a nonroot tag must not win. The zero-tag term cancels in the repo's *counting* construction by parity; that operation has no counterpart for shortest-vector comparison. [Orbit parity, affine isolation and cancellation](../../ONE_PLACE_ORBIT_PARITY.md) · [Odd syndromes and tag separation](../../NEGACYCLIC_LEE_GRAPH.md)

## Coupled probability bound

Let F be a finite set of M candidate words and G a finite set of nonzero homogeneous competitors. Suppose every nonzero element of G and difference of two distinct elements in F vanishes under the random homomorphism φ to a field of order p∈[Q,2Q] with probability at most A/Q. The affine offset b is independently uniform. Choosing Q≥2A|G| gives

    Pr[F hits b and no g∈G hashes to zero] ≥ 1/[8(Q/M+A)].

Indeed the event E that every competitor survives as a nonzero field element has probability ≥1/2 by union bound. The bucket multiplicities Nⱼ of F have sum M and expected sum of squares at most M+AM²/Q. Cauchy–Schwarz on each hash, and then on the joint measure restricted to E, gives E[1_E |φ(F)|]≥M² Pr(E)²/E[∑Nⱼ²]. Divide by 2Q. Thus correlation of the bad homogeneous event with the affine image does not require an independence assumption. Taking G empty gives the usual image occupancy bound. An inverse-polynomial joint success estimate needs compatible scales for the two populations. In a root-tag metric with no auxiliaries, setting a>d², where d is the target distance, excludes every tag of coefficient norm squared ≥2 through d²+a. The homogeneous competitors to exclude then run through d²+a, not just through d².

For the single-track split-prime evaluation in the proposed large-Q regime, the per-difference numerator in this argument can be taken O(n log(4h)) if h bounds the largest **squared norm** of each word of F (also bound q₀(g) on G). Parseval and AM–GM give log |Norm(f)|≤(n/2)log q₀(f). Each vanishing primitive root modulo p consumes one factor p in that nonzero integer since p is unramified and split. Thus each difference accounts for at most n log(4h)/(2 log Q) exceptional prime-root pairs. There are ≫Q/log Q available pairs when log Q≥n^δ for fixed δ>0, by the stated progression count and n roots per prime. A coefficient height bound H instead gives q₀(f)≤4nH². For several tracks first guarantee one nonzero evaluated component by the same estimate, then apply an independent field-linear row, whose extra collision probability is at most 1/Q. The earlier dyadic affine isolation note also gives a progression bound for Q≥(2n)^C and prices uniform prime and primitive-root generation. [Previous affine split-prime lemma](../../ONE_PLACE_ORBIT_PARITY.md#a-split-prime-affine-bucket)

## A unique closest word with incompatible hash scales

Let n≥16 be dyadic. Take the rank-one coefficient lattice R, and τ=w+c(1+X+⋯+Xⁿ⁻¹) for any w∈R and 1/2−1/n≤c<1/2. The unique closest word is w and d²=nc²≥n/4−1+1/n. The next squared grade is d²+1−2c. Choosing c=1/2−2⁻ⁿ makes even the absolute grade gap exponentially small with polynomial-bit input.

Set k=n/8−1. For **any** additive hash with target group size p<binomial(n,k), two distinct binary words of weight k have the same image. Their nonzero difference z has q₀(z)≤2k=n/4−2<d². Therefore (z,0) is strictly cheaper than every correct root-tagged closest vector, independently of b and a. If p≥binomial(n,k), the probability under a uniform independent offset that any root-tagged closest vector exists is exactly 1/p. All 2n rotations ask for the single normalized offset φ(w). Thus for every distribution of hash sizes and hash families the one-trial probability of a correct **root-tagged minimizer** is at most 1/binomial(n,k)=exp(−Ω(n)). A quasipolynomial number of fresh uniform-offset trials has exponentially small coverage by union bound. This bound counts trials, and does not arise from the bit length of p. Setting b to a guess for φ(w) uses a different selector. An auxiliary gadget supplying M valid copies of the target can change the large-p upper bound to min(1,M/p); the proof above neither rules out exponential auxiliary multiplicity nor provides it. Nor does it cover a decoder recovering w from arbitrary nonroot answers. The cube itself has an elementary CVP algorithm.

## A nonroot tag wins after the homogeneous competitors have been removed

In degree eight take p=17, ω=3, φ the evaluation at ω, b=0, and f=1+X²−X³. Then f(3)=−17, and 3 has order 16 modulo 17. The ideal ker φ has squared minimum exactly 3. Every one-coordinate unit evaluates nontrivially, and equality of signed powers at two distinct coordinates among the first eight is impossible. The displayed f attains grade 3.

Set τ=(49/100)f, a=1/10. The unique closest word in R is zero, with squared distance 7203/10000, and its required affine bucket is present. The best unit-tag cost is 8203/10000. Every nonzero zero-tag word costs at least 3. Nevertheless (f,2) is admissible and has cost 4012/10000. Every pair (0,y), y≠0, costs at least 8203/10000, because 0≠fy∈ker φ and q₀(y)≥1. Consequently **every** SVP minimizer has nonroot y and nonzero x. None gives the genuine closest word zero even by taking the field quotient x/y. This is an exact failure of the proposed extraction, not a hardness assertion about CVP or SVP.

The missing constructive step for this strategy is a metric-compatible source of enough equal-cost target witnesses relative to *all* homogeneous competitors, together with exclusion or correct decoding of the other tag layers. Affine image occupancy alone controls none of those metric comparisons.

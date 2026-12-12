# Smith-width certificates without enumerating residue tables

Alexander Kolpakov — Advent 2026

Analytical note, 11 December 2026. This is a cheaper sufficient certificate for the block construction in [FINITE_SMITH_WIDTH_AND_NATIVE_PROJECTED_BALLS.md](../dyadic-single-row/FINITE_SMITH_WIDTH_AND_NATIVE_PROJECTED_BALLS.md), SHA256 ca54a5ec7bdb4a6259a3b31079153579d14a9f36fa5557d6b46f196cb0e46815. That source supplies the actual block-cost method, its weight-polytope optimization and the same-input example. The present observation replaces exact syndrome states by an upper bound for their Smith width. It neither reconstructs a residue nor solves a general integral fiber.

## 1. The written data and the certificate

Let L be an ordinary lattice with positive rational squared norm q and rational target z. Suppose that actual block maps P_i:L -> A_i=P_i(L), i=1,...,m, and positive rational block forms h_i are written. Put t_i=P_i z. Let F be a power-of-two cyclotomic field of degree f, let pi=1-zeta_(2f) generate its unique prime over two (pi=2 when f=1), and take a>=1. Thus A=O_F/(pi^a) is a finite chain ring with residue field F_2. Let additive maps

    phi_i:A_i -> Mat_(u,v)(A)

be written so that the chosen matrix of the original residue reading is exactly M(x)=sum_i phi_i(P_i x). All twists at a relative-basis wrap must be included in these maps. Supply certified integers w_i>=0 bounding the Smith width of EVERY matrix in phi_i(A_i). Here width is the number of nonzero Smith entries, equivalently the least width of a factorization through a free A-module. Also supply nonnegative rational E_i satisfying

    h_i(y-t_i) >= E_i whenever y in A_i and phi_i(y) != 0.       (1)

The inequality is about the actual block image. A block minimum at the origin supplies it when z=0. At an affine target a separate justified lower bound is needed. Nonattainment and empty bounded lists cannot be used to invent an infinite E_i.

For nonnegative rational weights lambda_i suppose the original-space comparison

    sum_i lambda_i h_i(P_i x-t_i) <= q(x-z)                     (2)

has been verified. Let k>=0 and K=k+1. Cap each w_i at K. Define

    R_K(lambda)=min{sum_(i in S) lambda_i E_i:
                         S subset {1,...,m}, sum_(i in S) w_i >= K}, (3)

with value infinity if no such subset exists. Then EVERY original x with width M(x)>k satisfies q(x-z)>=R_K(lambda).

Indeed matrix width is subadditive: concatenate two free factorizations to factor their sum. If S is the set of indices with phi_i(P_i x)!=0, then width M(x)<=sum_(i in S) w_i. Equations (1) and (2), discarding the other nonnegative block energies, give the lower bound in (3). This remains valid when the block images have additional common gluing restrictions: (3) allows more activation sets, which can only lower its answer. It does not claim that a minimizing set is attained.

Consequently R_K(lambda)>B certifies width M(x)<=k for the ENTIRE closed original ball q(x-z)<=B. Equality does not exclude a closed-cap point. If sum_i w_i<K, the width conclusion holds on all original words independently of the metric.

## 2. A small exact calculation

Compute (3) on the states j=0,...,K. Initially state zero has value zero and the other states are unreachable. At block i retain each old state at the same cost and also send it to min(K,j+w_i) at added cost lambda_i E_i. The final value at K is exactly (3). There are O(m(K+1)) rational operations and O(K+1) stored values; rational bit lengths are polynomial in the written costs and m. This count does not contain |A|, a residue alphabet, a quotient index or 2^(a u v).

Suppose a written bounded rational polytope W of nonnegative weights satisfying (2) has been acquired. The best value of (3) over W is obtained by a rational linear program on this same layered graph. Keep its reachable states, put p_(0,0)=0, and for each transition impose

    p_(i,j) <= p_(i-1,j),
    p_(i,min(K,j+w_i)) <= p_(i-1,j)+lambda_i E_i.                (4)

Only transitions from reachable predecessor states are included. Maximize t with t<=p_(m,K) and lambda in W. Every potential is bounded above by every path to its state. Conversely the shortest-path values satisfy all inequalities. Thus this LP returns exactly max_(lambda in W) R_K(lambda), when K is reachable. Its size is polynomial in m,K and the written polytope. The already unreachable case is handled before the LP. Zero costs or zero widths cause no problem.

For several written cuts, a separate potential graph for each cut and a common t optimizes a common lower bound with one shared weight vector. Alternatively one may optimize a different valid vector for each cut. Validity on the whole original ball makes both uses sound. This certificate assumes a written admissible polytope; an empty polytope is detected and supplies no weights. It does not acquire a useful polytope on arbitrary inputs. A finite convex hull of verified weight vectors is one available instance, with exact Gram comparisons at its vertices.

## 3. Acquiring the width bound on a unary block

Suppose A_i is an actual fractional O_F-ideal and phi_i is O_F-linear with target over A. Then phi_i(pi^a A_i)=0, so its whole image is generated by one element over A. This does not require a global principal generator of A_i.

An ordinary integral basis of A_i contains an element a_i of least pi-valuation equal to v_pi(A_i): otherwise the ideal generated by that basis would have larger valuation. Choose such an element by local ideal arithmetic. Multiplication by a_i gives a surjection O_F -> A_i/pi^a A_i. To see this globally, the quotient is supported only at pi; locally a_i generates A_i, and at every other prime pi^a is a unit. Therefore phi_i(A_i)=A phi_i(a_i). The matrix B_i=phi_i(a_i) is attained, and multiplication by any scalar cannot increase factorization width. Its Smith width is exactly the maximum width of the image.

Compute this Smith form over the finite chain ring by pivot valuation and invertible row and column operations. Its cost is polynomial in the matrix dimensions, f, a and the written arithmetic data. If B_i=0 take w_i=0. One may retain a verified larger width bound instead of computing the optimum. General higher-rank or non-native blocks can also be used when a valid w_i has been supplied; no cyclic-image assertion is made for them.

There is also a finite affine acquisition for (1), with its own explicit cost. Let v_i be the minimum valuation of the entries of B_i, capped at a, and put b_i=a-v_i. Then ker(phi_i)=pi^(b_i) A_i. For b_i>0 its complement in A_i is the disjoint union

    pi^j a_i + pi^(j+1) A_i,  0<=j<b_i.                       (5)

The residue field has two elements, so each successive ideal layer has exactly this one nonzero coset. Solve exact CVP in every displayed coset at the actual center t_i and take the least squared cost. This acquires the optimal E_i in b_i 2^O(f) poly(bits) time, including arbitrary rational targets. Precision b_i is charged, not merely its bit length; the ring data already has this modulus precision. When b_i=0 the image is zero and no positive credit is needed. Certified lower bounds or affordable native-ball truncations remain alternatives; the latter retain their measured radius hypotheses and bounded-error completeness convention. This optional acquisition uses no finite-group residue enumeration, but it does not make a large-degree exact CVP call free.

For a coefficient table of length N=2^t, every cut matrix has N entries. There are at most N subsets of the t positions. Thus all whole-cut bounds can be formed and tested in polynomially many such Smith computations, followed by the ordinary 3^t safe-tree dynamic program. This avoids enumerating (k+1)-by-(k+1) submatrices and their residue assignments. A passed tree covers every original cap word. An actual word still requires the separately priced local-coset decoder or another original terminal. A failed test is inconclusive.

## 4. The example and the actual improvement

In the same-input family of ca54, there are m=N lower unary blocks, each nonzero block has original squared cost at least E, and q>= (7/8) times the sum of their coefficient costs. Each block's entire table has width at most four on every low-to-high prefix cut, including all scalar inputs and cyclic wraps. Use w_i<=4, E_i=E, lambda_i=7/8 and k=4. A width at least five requires at least two active blocks. Its squared cost is therefore at least 7E/4>E. The prefix-tree certificate follows without enumerating any residue assignment or finite syndrome group.

The general syndrome recurrence in ca54 has |H|=2^50 for the chosen five-by-five witness at precision two and O(m|H|^2) arithmetic work after the tables. The present certificate uses a six-state graph for k=4, and in this equal-cost example even that graph is replaced by the displayed two-active-block inequality. The source's explicit factorization bounds may be verified directly; local Smith arithmetic is an alternative. This is a reduction in the specified certificate's cost, not a measured implementation speedup. No numerical experiment is reported.

All firsts are still obtained by the original paid lower-family shell procedure and its one-block lifts, as in ca54. Precision two alone does not meet the complete original ideal-ball radius gate. The simplification does not expand the class of inputs for which a useful block decomposition, block lower costs or final decoder are available.

## 5. Relation to exact syndrome costs

The finite syndrome method can be strictly stronger: a set whose total width credits exceed K may have only low-width attainable sums or may violate the actual additive equations. The present graph deliberately forgets those constraints. It is useful when a width excess already forces enough expensive nonzero blocks. One can keep the cheap certificate and invoke the full syndrome calculation only when its result is insufficient; their validity does not require a prediction of which will pass.

The finite-ring factorization notion, block costs, actual additive equations and weight-potential LP come from the cited ca54 source and its preceding local-tree notes. Subadditivity and the bounded-integer knapsack recurrence are elementary existing operations. The contribution here is their explicit composition with the same original metric and the removal of the very large fixed residue table in that example. No universal shortest-word theorem, arbitrary affine-fiber optimizer, or practical benchmark follows.

Publication provenance: the reviewed original text has SHA256 392271c85a0c7311cf00a1e022b3f8793f8ceb3963d49b835da0bf2d08b93847. This copy changes only the private-status wording and source-reference presentation; the mathematical statements, proofs and cost bounds are unchanged.

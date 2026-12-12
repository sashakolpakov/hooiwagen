# Exact coupling certificates for affine lane projections

Let the current affine section be $x+M$ in its physical integer coordinates. For lane $j$, let $K_j=P_jM$. The exact local grade set is $D_j$. A projection test asks whether some choices in the selected $D_j$ agree with the corresponding projection of the affine section. Use the actual projected integer lattice, including torsion in its ambient quotient. This note gives input-computed certificates for when a pair test adds information, and when a tree of pair tests gives an exact joint search. [Affine flag and original grade tests](AFFINE_RESIDUAL_CARRY_SEARCH.md)

## Bucket the pair test by its marginal classes

For two lanes $a,b$, put $L=P_{ab}M$, $K=K_a\oplus K_b$, and $U=K/L$. Both coordinate projections of $L$ are onto their respective marginal lattices by definition. Consequently in the ambient quotient $G=(\mathbb Z^{m_a}\oplus\mathbb Z^{m_b})/L$, the two embedded coordinate subgroups intersect in exactly $U$. A class from $K/L$ can be represented on either axis by eliminating the opposite coordinate using an element of $L$. Conversely an equality of axis classes places their difference in $L$ and therefore both axis coordinates in the true marginals.

**Zero coupling.** If $U=0$, the pair condition is exactly the conjunction of the two marginal conditions. This can be checked by comparing the pair HNF with the direct sum of the two marginal HNFs. The test applies even for rank-deficient projections. Once both marginal tests pass, skip such a pair. This uses neither the sizes of the grade sets nor a statistical independence assertion.

**Only the within-class variation can matter.** Bucket each $D_j$ by its class modulo $K_j$. At a query, select the two buckets whose classes match $x_a,x_b$. If either is empty, reject. Within each nonempty bucket, fix a local representative $w_j$. Subtracting $w_j$ places its choices in $K_j$. Let $E_j\subset U$ consist of the distinct resulting axis classes. The pair passes precisely when the defect
\[
             [(x_a-w_a,x_b-w_b)]\in U
\]
belongs to $E_a+E_b$. A hash lookup costs at most $\min(|E_a|,|E_b|)$ quotient operations. This is the smaller *eligible class bucket*, not the smaller whole grade list. Since the full quotient class determines the marginal class, storing the buckets needs no duplicate copies of the same projected class. Record the bucket keys and memoized pair queries in addition to those projected classes.

If $U$ is finite and $|E_a|+|E_b|>|U|$, the sumset equals $U$. Compare one subset with the translated negative of the other. Their sizes force intersection for every target. This gives a further zero-scan certificate on the particular marginal classes. Comparing the sum of the minimum nonempty bucket sizes gives a sufficient whole-depth test.

## The determinant recurrence along one flag

Write $L_i=P_{ab}M_i$ for the tail lattice at level $i$. The whole pair changes by at most one cyclic quotient, because $L_i=L_{i+1}+\mathbb Z P_{ab}v_i$. Suppose the rational span of the projected pair does not change in this step. Both marginal rational spans are then also unchanged. Define the three finite indices
\[
 d=[L_i:L_{i+1}],\qquad d_j=[P_jL_i:P_jL_{i+1}]\quad(j=a,b).
\]
The marginal cyclic quotients are images of the pair's cyclic quotient, so $\operatorname{lcm}(d_a,d_b)$ divides $d$. The kernel of the joint marginal refinement has order $d/\operatorname{lcm}(d_a,d_b)$.

When the pair coupling groups have rank zero, put $\gamma_i=[P_aL_i\oplus P_bL_i:L_i]$. Index multiplicativity in the nested pair and direct-sum lattices gives
\[
                     \gamma_{i+1}=\gamma_i\frac{d}{d_a d_b}.
\]
A fine pair quotient of large order $d$ can consequently give no new coupled information. For example, if the new pair lattice is a direct sum, the large index can be entirely inherited from the two marginal steps. When rational ranks change, recompute the free rank and torsion order of the coupling group by integer normal form. These operations require no factorization.

### Track where the native prime enters a projection

Suppose the only congruences on the tail are the original prime check $w\cdot y=0\pmod p$ and the lane parities, with any number of exact rational homogeneous equations. Write $A_i$ for the tail lattice with the prime check removed. It is the $p$-saturation of $M_i$ in the ambient integer lattice, because the remaining congruences are mod two and $p$ is odd. Hence $A_i/M_i$ has order either one or $p$. In the latter case take one $u_i\in A_i\setminus M_i$ with $pu_i\in M_i$. At the initial depth, a nontrivial dependency between the flag basis rows modulo $p$ gives such a vector by lifting the row combination and dividing by $p$.

Let $\ell_i$ be the next integral flag reading on $M_i$, $v_i$ its lift with $\ell_i(v_i)=1$, and $a_i=\ell_i(pu_i)\in\mathbb Z$. If $a_i$ is a unit modulo $p$, any $m+t u_i\in A_i$ with $\ell_i(m+t u_i)=0$ has $t\equiv0\pmod p$. The next tail and its saturation then coincide, and so do all later tails. If $a_i$ is zero modulo $p$, take $u_{i+1}=u_i-(a_i/p)v_i$. This one recurrence supplies the generator of the saturation quotient at every earlier depth.

While the quotient has order $p$, the projection on a coalition $C$ genuinely sees the native prime exactly when $P_Cu_i\notin P_CM_i$. Test this with one reduction by the projected HNF already used by that guard. Equivalently the kernel of $P_C$ on $A_i$ is killed by $w$ modulo $p$. These kernels are nested as a fixed coalition moves down the flag. Thus among the depths with a live prime quotient, each coalition can acquire visibility once. No claim about the nonprime determinants or the grade-bucket sizes follows from visibility alone.

On $p=67073$, no singleton saw the prime at any depth of the 312 compiled flags. Pair visibility occurred in six two-lane and 42 three-lane profiles. In those three-lane profiles it first occurred at rank 16 and the prime quotient was gone at rank 15. None of the eight winning profiles acquired one- or two-lane visibility. In four of the winning profiles the prime quotient was gone at rank 31, and in four at rank 23. The replay independently checks the one-generator saturation recurrence by modular row reduction at every live depth. [Visibility replay](../code/experiments/projection_tree_closure.py)

### Force visibility by a new exact reading

Write $A$ for the $p$-saturated lattice and $B=\ker(P_C|_A)$. Suppose $w$ is nonzero on $B$ modulo $p$ and $P_CA$ has positive rank. Choose an integral primitive reading $\ell$ on $A$ whose restriction to $B$ is a nonzero multiple of $w$ modulo $p$, while $\ell$ and $w$ are independent modulo $p$ on $A$. Extend the restriction from a basis of the primitive sublattice $B$ and adjust one complementary coefficient. Dividing by the gcd of the coefficients preserves the properties because $\ell$ is nonzero modulo $p$ on $B$. In every affine fiber of $\ell$, the tail sees the live prime on $C$. The restriction kills $w$ modulo $p$ on $B\cap\ker\ell$, and independence leaves a live prime quotient on $A\cap\ker\ell$.

This extra reading can have expensive physical support. In the uncut coefficient chart with lane parities, suppose an omitted lane is a full conductor lane of degree $m$ with root $\theta$ at the prime. If a single reading makes $C$ visible, its restriction to $B$, after dividing by its gcd, is a primitive integer map $\ell_B$ with $w$ a nonzero multiple of $\ell_B$ modulo $p$. Indeed $w$ factors through the primitive map once it is zero on its kernel. On the omitted lane, the coefficients $\ell_B(2e_j)$ are then proportional to $\theta^j$ modulo $p$. The polynomial of these coefficients vanishes at $m-1$ of the split roots of $X^m+1$. Its nonzero integer norm has magnitude at least $p^{m-1}$. The geometric mean of the embedding magnitudes is at most the Euclidean norm of its coefficients. Thus the Euclidean norm of the reading, in ordinary physical coordinates, is at least $p^{1-1/m}/2$ even after making its exterior restriction primitive.

More directly, two grade-$b$ words of that lane with the same reading differ by a vector in $B\cap\ker\ell$ of squared length at most $4b$. If distinct, its nonzero relative field norm has magnitude at least $p$, from invisibility becoming visibility. Hence when $4b<p^{2/m}$ all the attained readings in that lane are distinct. For $p\ge2^{n/4}$, a dyadic lane degree $m\asymp n/\log n$ with a small enough constant and $b\asymp m$ gives exponentially many separate first readings in $m$. This charges literal reading enumeration. A compact joint interval representation could still pay for the fiber without such an enumeration.

This observation also supports an exact pre-child interval test for an acquired fine support. If $L_i=L_{i+1}+\mathbb Z v$ in one projected group, the fine classes over any fixed coarse class form a coset of the cyclic group generated by $[v]$. Bucket the fine support by coarse class, encode the occupied readings relative to one anchor, then intersect their classes with the real quadratic interval. The order can be zero, indicating literal values rather than residues. For a cheap extractor compute the reverse HNF as $H=T[v;\operatorname{basis}(L_{i+1})]$. Reduction of a vector in $L_i$ by the nonzero HNF rows gives their integer coefficients. Pair those coefficients with the first column of $T$ to calculate its coefficient of $v$ modulo the cyclic order. The order is the gcd of that column's entries on the zero HNF rows, and is zero if there is no such nonzero relation.

## Recognize an exact tree of lane constraints

Use all active lanes, and let $K=\bigoplus_jK_j$. A proposed tree $T$ associates to edge $ab$ the pair coupling group $U_{ab}=(K_a\oplus K_b)/P_{ab}M$. The natural map
\[
          K\longrightarrow\bigoplus_{ab\in T}U_{ab}
\]
is onto. For each edge the map from either single endpoint lattice to the edge coupling group is onto. Choose the root coordinate arbitrarily and walk down the tree. With the parent fixed, choose its child to supply the requested edge class. Once a coordinate is chosen, it can be kept for every descendant. Hence the kernel $M_T$ is exactly the set satisfying the marginal and tree-edge conditions, and $M\subseteq M_T$.

Write $U_{\rm all}=K/M$. The map above induces a surjection from $U_{\rm all}$ onto the direct sum of edge groups, with kernel $M_T/M$. Compare the free ranks. If they disagree, the defect has positive rank. If they agree, the kernel is finite and the quotient map on torsion is onto. Indeed a lift of a torsion element becomes a kernel element after multiplication by its order, and a further multiplication annihilates the finite kernel. Therefore
\[
[M_T:M] = \frac{|\operatorname{tors}(U_{\rm all})|}
                  {\prod_{ab\in T}|\operatorname{tors}(U_{ab})|}
\]
whenever the free ranks agree. In particular the two comparisons certify exact tree closure, including mixed rank and torsion cases.

Choose a maximum spanning tree with edge weights ordered lexicographically by free rank and the logarithm of the torsion order. The weights are additive over edges, and their comparisons use only integers. The usual greedy spanning-tree exchange argument applies in this ordered abelian group. If an exact tree exists, this finds one. If there is any finite-defect tree, the chosen tree minimizes its defect order. These conclusions also hold for a prescribed connected menu of candidate edges. A forest of zero-defect constraints can be extended to a spanning tree since every extra pair condition already holds on $M$.

## Price the physical completion on that tree

On an exact tree, retain the local words $w_j\in D_j$ with $u_j=w_j-x_j\in K_j$. Each edge constrains the two opposing images in $U_{ab}$ to match. At a child, group surviving subtree choices by this edge label. The parent tests the required label with one lookup per parent word. Backward messages followed by one top-down path recover an exact physical completion, or certify that there is none. Multiplicity messages can count all completions. With written local word lists the message work is linear in their total incidences with tree vertices and edges, apart from the bit cost of group operations and counts. It does not build the pair product.

When a local grade class table is available without listing its physical words, one may retain only one witness per complete tuple of incident edge labels and the marginal class. In the exact tree case those labels are all the constraints that distinguish local words. An ordinary exact grade DP in the corresponding finite quotient supplies both domains and witnesses if that quotient is affordable. This also applies to a local energy sublevel with energy carried as an extra message grade.

An affordable finite defect order $J=[M_T:M]$ can be charged as an extra aggregate. Orient the tree. For every edge $a\to b$, choose an integral group homomorphism $f_{ab}:K_a\to K_b$ with $(u,f_{ab}(u))\in P_{ab}M$. The projection to $K_a$ is onto and $K_a$ is free, so choose lifts of basis vectors by HNF. The root coordinate and the differences $z_b=u_b-f_{ab}(u_a)$ parametrize $M_T$, with each $z_b$ in the isolated child kernel of its parent edge. Propagating separately from each vertex writes a global tree assignment as the sum of these contributions. In the finite quotient $M_T/M$ each edge supplies the class of its propagated difference and the root supplies its own term.

Per child glue label choose any corresponding local reference $u_\lambda$. On a compatible edge split $z_b=(u_b-u_\lambda)+(u_\lambda-f_{ab}(u_a))$. Both terms lie in the child kernel, so the quotient label splits into one contribution from the child and another from the parent. Group the child messages once by edge label and aggregate their $J$-label vectors. The parent's choice shifts this vector by its own contribution. Combine children by finite-group convolution, and require the total label to be zero. Straight convolution gives a factor $O(J^2)$ on the otherwise linear-in-incidences work. This avoids expanding a product of child word lists. The lattice basis computations and the tree plan do not depend on the affine translation, so they are reusable across prefixes of the flag.

## Native limit and controls

At the uncut prime section with at least three nonempty lanes, every proper subset can be projected onto the full independent marginal lattice. An omitted coefficient can adjust the original prime, including by even changes if lane parity is already imposed. Thus every pair glue is trivial although the full glue has order $p$. The best tree has defect $p$ there. This prevents a determinant shortcut that assumes the prime gluing is visible in pairs.

For the degree-64 replay with $p=67073$ and root 1266, the pair-bucketing continuation preserves all 128 minimum words and the same 349,653 affine visits. Of 18,204 changed pair-depth projections, 9,949 have zero glue, 1,072 have finite nontrivial glue and 7,183 have positive-rank glue. The replay checks 877 fixed-span index recurrences exactly. Skipping zero glue and using marginal buckets reduces guard queries from 716,444 to 452,718, memoized pair targets from 143,234 to 84,224, and pair lookup steps from 711,129 to 355,676. The retained pair and singleton classes decrease from 967,205 to 706,327, with 187,551 added bucket keys. The 50,784 HNFs are unchanged. [Bucket replay](../code/experiments/projection_glue_buckets.py)

The same input's surviving profiles with at least three active lanes include 188 three-lane profiles and 70 four-lane profiles. An exact tree first appears at residual ranks 4–16 with three lanes and 3–8 with four lanes. All eight winning profiles start with defect $p$ and attain their first exact trees at ranks 3, 6 or 7. They have no earlier finite defect at most 16. These data show where the tree continuation can begin and why it cannot replace the initial cuts on this input. [Tree replay](../code/experiments/projection_tree_closure.py)

Switching to exact tree messages when the certificate first holds again recovers all 128 minimum words. The 2,606 terminal calls include 1,024 empty local buckets and 1,454 empty message joins. The affine visit count falls from 349,653 to 348,897, but the separately compiled certificates add 50,240 HNFs and 4,477 tree comparison tests. The terminal continuation does more work on this replay. [Tree terminal replay](../code/experiments/projection_tree_closure.py)

A finite-defect control uses three integer coordinates with $x\equiv y\equiv z\pmod 2$ and $x+y+z\equiv0\pmod3$. Each pair has coupling order two, and the full coupling order is 12. A path tree records the common parity and leaves defect order three. Its additive defect counter accepts two of the eight grade-one sign choices, just as an independent HNF membership test does. [Finite-defect control](../code/experiments/projection_tree_closure.py)

## Short lane lists alone do not bound a joint pre-child interval

For general integral affine flags, deciding whether all fine lane tests pass at any integer in one quadratic window is NP-hard. Choose one prime $q_i>3$ per variable of a 3-SAT instance. A Boolean assignment is represented by a digit $k$ modulo $D=3\prod_i q_i$, with $k\equiv1\pmod3$ and $k\bmod q_i$ its Boolean value. Each variable needs at most two allowed classes modulo $3q_i$. A three-variable clause needs its seven satisfying classes modulo $3q_iq_jq_h$. Restrict to clauses with three distinct variables. Symmetrize every allowed set by including negatives. At $k\equiv1\pmod3$ only the original classes can occur. At $k\equiv-1\pmod3$ negate $k$ to obtain the same assignment conditions. The common residue zero modulo three passes none of the lane tests.

To realize the classes by actual exact-grade lanes, put one coordinate per positive class and map its unit vector to that class. The grade-one signed unit vectors give the symmetrized list. Each map is onto its lane's cyclic group. For the prime three this follows from the common tag. For every variable prime in a clause there is a satisfying assignment with digit one at that variable. For a variable lane, its two allowed digits already include one. Let $M'$ be the direct sum of the kernels of these quotient maps and of the kernel of a binary-place reading $\lambda$ on one extra block. Use two sites per binary place with respective coefficients $0,2^j$ in $\lambda$, so every nonnegative representative below $D$ has a lift of exactly one unit per pair. Prepend a single row $v$ with $\lambda(v)=1$ and class one on each other lane. Then $M=M'+\mathbb Z v$ is an integral flag step and the fine quotient tests use the one unknown $k$ in its actual coset $kv+M'$.

The orthogonal projection of $v$ off the span of $M'$ has squared norm $1/\|\lambda\|^2$. With enough binary places the radius-one quadratic interval contains $0,\ldots,D-1$. A satisfying choice has a physical lift with energy just the sum of the prescribed grades, polynomial in the instance size. Thus even disjoint fine lane lattices with at most 14 occupied fine classes each can have a hard simultaneous pre-child test. The reduction uses prescribed flags and composite clause moduli. It leaves open how far the single native prime and a specific reduction procedure restrict their attainable joint intervals.

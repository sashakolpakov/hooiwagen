# Shortest words from bases of integral difference maps

Let $L$ be an ordinary lattice of dimension $d$ with positive rational Gram $G$ and squared norm $q$. Its rational span has a given vector space structure over $F$, either the rationals or a dyadic CM field of degree $f$. The search below restricts exact SVP to intersections of kernels in the original lattice. It uses a computable matrix inequality. The heights of the original coordinates and the numerical sizes of finite residue groups do not enter its exponential term.

## Measuring how many nonzero differences a first can have

Form a finite list of nonzero $F$-linear maps $D_e$ from the rational span to itself. Verify that each has field rank one and sends $L$ into $L$. For example, differences from lattice-preserving permutations qualify even when the permutations change the physical metric. In a given packet chart one can also take a rational $F$-linear transposition, compute its difference from the identity and multiply that difference by the least positive integer clearing its matrix in an integral basis of $L$. The extra scaling is then charged by the matrix test. Acquiring the chart and the maps is a separate cost.

Write $a_e$ for the column of coefficients of a functional with kernel $\ker D_e$, using ordinary transpose for evaluation. Compute coordinates for the columns in a fixed basis of their common span of dimension $k$. The common kernel has ordinary dimension $d_0=d-fk$. If $k=0$, solve directly in that dimension. Otherwise write $A$ for the $k$-row full-row-rank column matrix and choose positive rational weights $\theta_e$. On $k$-element column bases $B$ use weights
\[
 w_B=\left(\prod_{e\in B}\theta_e\right)
       \operatorname{Tr}_{F/\mathbb Q}\bigl(\det(A_B)\overline{\det(A_B)}\bigr).
\]
The trace is positive on bases and zero on dependent tuples. The bar is CM conjugation, or identity over the rationals. For each subset $S$ of the column indices $E$, let
\[
 Z(S)=\operatorname{Tr}_{F/\mathbb Q}
       \det\bigl(A_S\operatorname{diag}(\theta_e:e\in S)A_S^*\bigr).
\]
Cauchy–Binet identifies $Z(S)$ with the total weight of the bases supported in $S$. Compute the rational inclusion probabilities $p_e=1-Z(E\setminus\{e\})/Z(E)$. The coordinate choices, weights and probabilities in the test must be the same as those used to compute the conditional expectation vectors.

For an integer $b\ge0$, test in the original ordinary basis whether
\[
                         \sum_e p_eD_e^tGD_e\preceq bG.                 \tag{1}
\]
For every shortest word $x$, every nonzero $D_ex$ is a word of $L$ of squared norm at least $q(x)$. For the basis distribution with probabilities $w_B/Z(E)$, the expected number of nonzero $D_ex$ in a basis is therefore at most $b$. We construct a polynomial-size list of bases that realizes these same marginals exactly. It works for every original first simultaneously.

For forced columns $I$ and permitted columns $S\supseteq I$, the mass of their prefix is the coefficient of $t^{|I|}$ in $Z(S)$ after multiplying each $\theta_e$ for $e\in I$ by $t$. It can be computed by at most $k+1$ evaluations and interpolation, and it vanishes if $|I|>k$. For any positive-mass prefix $C$, dividing the mass with an additional forced column $e$ by the prefix's mass gives the conditional expectation $v_C(e)$ of its inclusion indicator. Use the known values zero or one for decided coordinates. All these expectations are computed from the original field data. Determinants, traces, products of at most $k$ weights and interpolation at integers through $k$ have polynomial bit height in the written data.

Start with the empty prefix, whose vector is $p$. Process the columns in a fixed order. Maintain $p$ in the convex hull of at most $|E|+1$ conditional expectation vectors. When processing the next column expand each retained prefix into its positive-mass children. The conditional mean of those children is the vector of their parent, so $p$ lies in the new convex hull. Its table has at most $2(|E|+1)$ columns. Find nonnegative rational weights with sum one and weighted vector $p$ by ordinary rational linear programming. A basic feasible solution retains at most $|E|+1$ prefixes. Recompute conditional vectors from the original data and use the original right-hand side $p$ at every stage, so the bit bound does not compound over successive stages. At the last stage all vectors are incidence vectors of actual bases. This constructs a deterministic family and weights with the required marginals in polynomially many bit operations. One can also preserve the conditional matrix $\sum_e v_C(e)D_e^tGD_e$ directly, using its independent entries and retaining at most $1+d(d+1)/2$ bases.

For each first $x$, some retained basis has at most $b$ nonzero differences on $x$. Indeed its weighted average count over the bases is the same as in (1) for the incidence-vector construction. For the matrix construction the weighted average of summed squared costs is at most $bq(x)$, which also suffices. From every retained basis delete each possible set of exactly $j=\min(b,k)$ columns in turn. Use rational equations and integer normal forms to intersect the kernels of the remaining functionals with $L$. The saturated section has ordinary rank $d_0+fj$. Skip zero sections and solve exact ordinary SVP in every other section. A deletion in one basis contains all the nonzero images of $x$, so its section attains the original minimum. Return a least-cost original candidate.

For the complete shell, solve all ties in each section, for example by one exact CVP per class modulo three times that section. Two distinct words of length at most the section minimum length cannot differ by a nonzero vector of three times the section. Keep nonzero words at the least sectional grade and deduplicate at the least original grade. This prices all ties. The deterministic cost in either version, using exact single-exponential ordinary lattice algorithms, is
\[
          \binom{k}{j}2^{O(d_0+fj)}
                  \operatorname{poly}(\text{written bits},d,|E|,\log(2+b)).
\]
For a fixed-native-rank application in dyadic field degree $n$, the bound $b\log(2k)+d_0+fb=O(\log^2(2n))$ suffices if the chart and list can also be acquired within the desired time. The exponent of the original bit length is fixed. [Ordinary exact lattice algorithms](https://doi.org/10.1137/100811970)

## A deterministic choice of bases for packet exchanges

In a given rational chart let disjoint groups consist of $m_i$ packets of $f$ ordinary coordinates each. Require the aligned packet exchanges to preserve the original lattice. A forest of verified swaps on each group acquires all its transpositions by composition after consistent alignment along the forest. The signed and rational alignment tests in [ordinary packet exchanges](ORDINARY_PACKET_EXCHANGES_FROM_THE_GRAM_AND_ACTUAL_READING_IMAGE.md) give one input procedure. Here packets need no field structure.

On each group of size at least two take a star of transpositions. Each edge has inclusion probability $2/m_i$ for a uniform center, including a group of size two. To obtain these marginals simultaneously in every group, use a single uniform parameter $u\in[0,1)$ and pick center $1+\lfloor m_i u\rfloor$ in group $i$. Its rational breakpoints give at most $1+\sum_i m_i$ different joint forests. Enumerate all these forests. Exact rational probabilities of the resulting intervals yield (1) by the same expectation argument. Each removed edge frees exactly $f$ coordinates in the kernel of the remaining differences. At least one of the enumerated joint forests has at most $b$ nonzero differences for each first. With $t$ groups, including singletons, the common kernel has dimension $tf$ plus any additional fixed coordinates. Distinct forests determine actual original sublattices; no glued residue is searched.

One sufficient test uses an invariant comparison form $g$ with $g\preceq G\preceq\kappa g$. In a group let $P$ subtract the packet mean and vanish on other groups. For a transposition $s_{ab}$, orthogonality in $g$ gives $(I-s_{ab})^*(I-s_{ab})=2(I-s_{ab})$, and $\sum_{a<b}(I-s_{ab})=m_iP$. The $P$ for different groups are pairwise $g$-orthogonal projections. Consequently the mean sum of the squared differences in the stars is at most $4g(x)$. The physical differences pass (1) with $b=\lceil4\kappa\rceil$. One can always test (1) directly in $G$. Dense perturbations of $g$ are allowed. With exact invariance and one group of $m\ge10$ packets every first has at most two exceptions to a common packet value. Indeed if $U$ counts unequal pairs, the star expectation gives $2U/m\le4$. If the most frequent packet occurs $m-h$ times then $U\ge mh/2$ and $U\ge h(m-h)$. The first bound implies $h\le4$ and the second excludes $h=3,4$. A related unequal-pair count for a particular choice of metric appears in the [critical-band calculation](../../CRITICAL_BAND_NORM_FOLDING.md). In this argument each nonzero exchange difference belongs to the original lattice, so the count applies directly at its unknown minimum.

## A lower bound on the spectral budget

Let $\mu,\mu^\#$ be the squared minima of $L,L^\#$ in dual Euclidean metrics. For any nonzero integral endomorphism $D$ of ordinary rank $f$, set $V=(\ker D)^\perp$ using the physical metric, and $C=L^\#\cap V$. Since the kernel is rational, the projection of $L$ onto $V$ is a lattice with dual $C$ there. The map from that projection onto $DL$ is bijective. The product of its nonzero singular values is therefore $\operatorname{covol}(C)\operatorname{covol}(DL)$. Any rank-$f$ lattice with minimum length $\lambda$ has covolume at least $(\lambda/\sqrt f)^f$ since its open ball of radius $\lambda/2$ injects in its torus and contains an open cube of that side length. Apply this to $C\subseteq L^\#$ and $DL\subseteq L$. By the arithmetic-geometric mean inequality,
\[
                   \|D\|_{\mathrm{Frob},G}^2\ge\mu\mu^\#/f .
\]
Taking the ordinary trace of (1) in an orthonormal frame and using $\sum_e p_e=k=(d-d_0)/f$ gives
\[
                       b\ge(1-d_0/d)\mu\mu^\#/f^2 .                    \tag{2}
\]
This holds for every choice of the maps and weights of these ranks. On a self-dual input it limits the spectral test when the original minimum is high. The [marked rank-one isometry reader](ISOMETRY_DIFFERENCES_AND_HIDDEN_SIMPLEX_CONGRUENCES.md) searches lists of nonzero difference values. The present search charges only the number of maps in a basis on which the unknown first has a nonzero image.

# Recovering a physical vector before choosing the child target

A parent target and grade split can determine an affine lattice of **physical coefficient vectors** directly from the two children. Every compatible word lies in that lattice. Every lattice point satisfies the original parent score equation. A low-rank affine lattice can therefore be searched for a short original word, even when the two child scores are unknown. [Integral span construction](INTEGRAL_SCORE_JOINS.md)

## Computing the affine lattice

Use the integral feature dictionary \(\phi(y)\) from the score join and include the raw score \(y\) and the constant 1. At a child \(v\) with local coefficient vector \(x_v\) and raw score \(y_v=h_v\cdot x_v\), store a row HNF basis of
\[
           L_v=\operatorname{span}_{\mathbb Z}
                   \{(\phi(y_v),x_v):x_v\text{ satisfies the local grades}\}.
\]
To merge left and right rows \((a,x),(b,z)\), use the previous bilinear feature product \(a\star b\). The parent coefficient vector in the product is the interleaving of \(b_0 x\) and \(a_0 z\), where the subscript 0 denotes the constant coordinate. This formula is bilinear on formal integer combinations and gives the physical word on actual rows. HNF on the pairs of basis rows and permitted grade splits therefore computes the exact augmented lattice. Polynomial bit control follows from the same intrinsic HNF bound, with the physical coordinates included in the dimension and entry bound. The physical dimensions over the tree are bounded by the input dimension.

At a root target \(T\), reflect only the right **features** by \(y\mapsto T-y\), leaving the right physical vector as written. Use an integer kernel to impose equality of the two feature rows. On that kernel impose the literal constant one and project to the interleaved coefficient vector \(x\). Integer HNF and an affine Diophantine solve produce an empty set or an explicit translate \(x_0+L\). Every true pair is included by construction. Every physical vector in the translate satisfies \(h\cdot x=T\) because the raw-coordinate equation holds on the original rows and their integer combinations. Taking a modularly admissible \(T\) thus enforces the original congruence. The projected lattice may contain additional vectors of a different grade or larger energy.

## Three certified outcomes

For a fixed trial:

* An empty affine section excludes every compatible physical pair.
* If \(L\) has rank \(r\), choose \(r\) ordinary coordinate projections independent on its rational span. Each vector of squared norm at most \(B\) has an integer value in \([-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\) at each pivot. Enumerating these \(r\) values uniquely determines the full rational vector. Test integrality, lattice membership, the original energy and any specified grade constraints. This costs \((2\lfloor\sqrt B\rfloor+1)^r\operatorname{poly}(S,D,n,B)\) in the native coefficient model. A rank-zero section gives one candidate immediately. At rank one one can also solve a single quadratic interval in the integer line parameter, pricing its nearest point in polynomial bit time.
* At higher rank the section is a computable restriction of the physical target hyperplane. Its basis determines whether the restriction is proper. Retaining the entire section preserves all compatible vectors even if it is too expensive to search. An unresolved section is included in any subsequent coverage requirement.

For an exact shell, checking the grade split on each physical vector prevents overcounting across trials. For bounded SVP any directly verified nonzero native vector through \(B\) is already a valid witness. At known cap \(B\), all centered root carries, grade splits and affordable secondary grades can be tried before selecting a winning branch. When every necessary section is empty or has polylogarithmic rank at polynomial native \(B\), this gives a quasipolynomial search, with no shared residue supplied. The bound depends on the ranks actually obtained from the input.

## Arbitrary Gram height with binary physical coordinates

For a rational positive-definite Gram input at a rational threshold, use the finite-menu additive compilation with grade zero and one root target. The menu choices comprise primary binary digits for the bounded lattice coordinates and auxiliary digits for the energy calculation. Store **only the primary bits** in the appended physical vector. A primary leaf contributes its chosen bit in its own position, all other leaves contribute zero. The same bilinear update and integer-kernel calculation give an affine section \(b_0+L_b\). Every affordable lattice vector has a canonical encoding whose primary bits belong to this section. Its converse need not hold, since this projection discards auxiliary choices. [Gram compiler](../code/experiments/gram_target_compile.py)

True primary bits are zero or one, so reduction modulo 2 reads them exactly. Write \(s=\dim_{\mathbb F_2}(L_b\bmod 2)\). The \(2^s\) elements of the resulting affine binary space list every possible primary code for an affordable vector. For each code recover its integer coordinates with the original box encoding and check the input bounds and the rational Gram energy. Remove zero for the nonzero bounded-SVP query. This yields all affordable physical vectors in deterministic \(2^s\operatorname{poly}(S,D)\) bit cost for the single root, including HNF on every intermediate compiler node. Here \(S\) is input bit size and \(D\) the written feature dimension, with feature powers and coefficients of polynomial bit size in these parameters. There is no intermediate numerical carry bound or assumption on ranks at descendant targets. Binary search on cleared integral energies gives exact SVP when the root dimensions at the thresholds needed by that search are affordable.

The same construction can be applied after fixing primary bits or grading by a bounded additive score. All such branches must be charged. The full-input replay recovers both nonzero vectors of the 181-bit nondiagonal example and both signs at threshold \(2^{256}\) in a one-dimensional example with 261 compiler leaves. Their root binary ranks are four and two, equal to their counts of primary bits. These examples check the bit-height and auxiliary-variable accounting. [Full-input replay](../code/experiments/gram_primary_section.py)

A uniform bound on the dimension of the unpartitioned binary section would be false even for the identity Gram at threshold 1. Every coordinate uses two bits for \(x_i+1\). Relative to the encoding of zero, \(+e_i\) changes its bit pair by \((1,1)\) and \(-e_i\) by \((1,0)\) over \(\mathbb F_2\). All \(2n\) differences are independent. This easy input already has basis witnesses. A worst-case proof using the construction must allow early witnesses or affordable partitions retaining an optimizer and excluding the lower thresholds.

## Native first-shell recovery

Take \(n=8,\ p=241,\ \omega=111\). Use degree one and periods \(5,7,11\), grading child scores by energy and parity. At child grades \((2,3)\), target \(-241\), and even left score, removing the residue features leaves a physical affine space of rank six. Adding them gives the singleton
\[
                     (0,0,-1,-1,1,1,0,1).
\]
Its integer score is \(-241\) and its squared norm is 5. At target zero and odd common score, the same construction gives the odd multiples of \((1,1,0,1,0,0,1,1)\), reducing a rank-seven section to a line.

The search tries every admissible centered carry, child grade split and compatible score parity through 5 from the input. All 30 candidate branches at positive energies below 5 have an empty constant-one section. At energy 5 the sections comprise 14 empty cases, six singletons, two lines and one rank-three case. Starting at cap one and doubling through 2, 4 and 8, the replay searches just the singletons and certifies six shortest vectors after excluding the lower energies. It takes no minimizing grade or winning branch as input. Searching through rank three recovers all 16 shortest vectors. The degree-eight replay also exercises a second prime and checks the physical outputs by exhaustive enumeration. [Physical section replay](../code/experiments/conductor_physical_section.py)

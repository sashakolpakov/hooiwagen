# Selecting affine closest-vector targets at a conductor edge

On the native degree-eight input \((p,\omega)=(337,191)\), the two zero-target conductor children selected below have shortest squared length seven. Two nonzero targets selected by the same input test both recover the true squared minimum six. The certificate applies to every word through the trial cap, so optimizing four named fibers proves the minimum.

## The affine cover

Use the native lattice \(P\), energy \(q\), conductor subfield \(F\) of degree \(d\), and integral signature \(H_s(x)\in\mathbb Z^d\) from the [relative carry construction](RELATIVE_CARRY_COLLISIONS.md). Take \(r\) written nonzero scales with weights \(w_i>0\) summing to one. Certify an upper bound \(v\) on \(\sum_i w_i\|H_{s_i}(x)\|^2\) through the cap \(B\), for instance by the rational matrix comparison there. Choose nonnegative integers \(e_i\) satisfying
\[
v<\sum_i w_i(e_i+1).
\]
At least one signature has squared norm at most its \(e_i\) for every capped native word, by integrality.

Multiplying \(x\) by the lower-field root \(J^{n/d}\) preserves \(P\) and \(q\), and shifts every signature by the signed negacyclic rotation. For each \(i\) and each rotation orbit of integer signatures of squared norm at most \(e_i\), take one representative \(y\) and price the affine lattice \(H_{s_i}(x)=y\). Some rotation of every capped native word belongs to the resulting family. The number of prices is the sum of the numbers of such orbits over the scales. For \(e_i=1\) there are just two representatives, zero and the first standard unit vector, in every degree.

For a named \(y\), form the \(d\) physical integer rows for \(pH_s\). Hermite reduction decides integral solvability at right-hand side \(py\). If soluble it returns an offset and a basis of the homogeneous kernel. This kernel has \(F\)-codimension one by nondegeneracy of the relative trace. All its integral affine solutions are native since the first equation reduces to \(s x(\omega)=0\pmod p\). When \(d=n/2\) the kernel is a rank-one lattice over the conductor subfield. The nonzero target price is the squared distance from the negative offset to this lattice in the original metric. At zero target take its shortest nonzero word. If the minimum of all prices exceeds \(B\), the original cap is empty. Otherwise their minimum equals the original minimum.

This rotation reduction applies at any node whose previously imposed constraints and objective are invariant under the chosen rotations. A fixed nonzero affine target generally loses that invariance. Further steps must keep the old target orientation, transport all old constraints together, or pay the additional targets explicitly. The full complexity includes acquiring the scales, enumerating the signature orbits and pricing every surviving child.

## Finite replay

Use \(n=8,d=4,B=6\). The first 32 integer seeds give 23 distinct lower-field scale classes. Enumerate representative pairs in increasing lexicographic order, with equal weights, and test the strict mean-square threshold two by exact positive definiteness. The 101st test selects \((7,9)\) and proves \(v\le497/256<2\). Taking both \(e_i=1\) selects the four targets before any closest-vector call.

| Scale | Signature target | Exact minimum squared length | Enumeration nodes |
| --- | --- | ---: | ---: |
| 7 | Zero | 7 | 7 |
| 7 | First unit vector | 6 | 4 |
| 9 | Zero | 7 | 15 |
| 9 | First unit vector | 6 | 4 |

The nonzero targets return \((1,0,0,1,0,0,0,2)\) and \((0,0,0,-2,1,0,0,1)\). All four prices use integer Hermite reduction and exact rational Gram–Schmidt enumeration, totaling 30 enumeration nodes after target selection. Direct physical enumeration through six independently finds 16 minima. A uniform bound producing an affordable signature range at every required edge remains open. [Run the exact replay](../code/experiments/relative_carry_affine.py)

## A second cut with the first affine target fixed

Write the current nonempty physical affine lattice as \(x_0+\Lambda\). Let \(W=\operatorname{span}_{\mathbb R}\Lambda\), let \(\Pi_W\) be its orthogonal projector, and put \(z=x_0-\Pi_Wx_0\). The continuous energy minimum is \(q(z)\), so \(q(z)>B\) certifies emptiness at the cap. Otherwise, for every row \(u\) of a proposed lower-degree map \(H_s\), its integer value at any admitted word belongs to the **literal** interval
\[
 (t-\langle u,z\rangle)^2\le (B-q(z))\|\Pi_Wu\|^2.
\]
This follows by writing \(x=z+w\), \(w\in W\). If \(V\) is a rational row basis of \(W\), then \(\Pi_W=V^{\mathsf T}(VV^{\mathsf T})^{-1}V\), so both interval endpoints can be rounded inward by exact integer square roots. The same result follows in a rational positive definite metric by using its inner product and dual rows.

Keep a proposed scale if its restriction to \(W\) has rational rank equal to the next subfield degree. Among such scales in the input menu choose the one minimizing the product of the interval sizes. For each tuple in its box, append the new equations to **all original physical equations on the path** and solve the combined integer system. Empty fibers cost one such test. Every nonempty fiber has the claimed smaller dimension. This construction keeps the previous affine orientation fixed. It requires no symmetry of the chosen coset.

For degree halving a nonzero restriction always exists in a menu containing \(s=\omega^j\) for \(0\le j<n\). Their first rows are the signed rotations of a nonzero rational row. The minimal polynomial of the negacyclic shift is the irreducible polynomial \(X^n+1\), so these first rows span the whole dual space. The previous homogeneous kernel is a vector space over the next field. A nonzero relative trace functional on it therefore has full rank over the rationals equal to that field's degree. At the native rank-one root, successive cuts of ranks \(n/2,n/4,\ldots\) leave one affine line over each successive field. The finite replay selects from scales 1 through 32, where a strict rank test already passes at every parent.

All interval tuples on surviving real nodes satisfy \(|t|\le\sqrt{nB}\) in the native metric, since \(\|u\|\le\sqrt n/2\) and both \(\|z\|\) and \(\sqrt{B-q(z)}\) are at most \(\sqrt B\). The combined original equations have coefficients of magnitude at most \(p\) after clearing the common denominator. Their heights and the rational projection bit sizes stay polynomial in \(n,\log p,\log(2+B)\), by integer linear algebra and determinant bounds. If the largest selected box at depth \(j\) has \(M_j\) tuples, then the number of children tested at depth \(i\) is bounded by the initial number of arms times \(\prod_{j\le i}\max(1,M_j)\). This pays every empty and nonempty branch. At fixed terminal real dimension exact CVP, with SVP in the homogeneous zero case, is polynomial in the input bit size. A polylogarithmic bound on \(\sum_j\log(1+M_j)\) and affordable scale menus thus suffice for a total quasipolynomial bound.

On the degree-eight replay, both coordinates in the second cut use the original powers of \(\omega\), now at lower degree two. The scales are selected and the two-dimensional fibers priced **before** the separate four-dimensional enumeration reported above.

| Original scale, target | Second scale | Literal second-target tuples | Affordable second targets | Enumeration nodes |
| --- | ---: | ---: | --- | ---: |
| 7, zero | 1 | 9 | None | 17 |
| 7, first unit | 5 | 1 | \((-1,0)\) | 1 |
| 9, zero | 1 | 9 | None | 15 |
| 9, first unit | 1 | 2 | \((0,0),(0,1)\) | 3 |

The two nine-tuple boxes are both \(\{-1,0,1\}^2\). Their nonzero target minima all equal seven. Their zero-target nonzero minima are 21 and 9 respectively. All three affordable final targets attain six. The entire degree-eight to degree-four to degree-two search prices 21 literal two-dimensional fibers in 36 enumeration nodes after scale selection. On the parent at scale 7 and first unit target, the next compatible target is forced to \((-1,0)\) by its two rational intervals alone. The direct physical shell check tests every minimum belonging to each fixed first target against the complete second-target table. A uniform bound on the boxes at increasing degrees remains open. [Exact two-cut replay](../code/experiments/relative_carry_affine.py)

## Charging scalar choices across the path

The energy budget can be shared across boxes. Process the rows of the selected trace one at a time, keeping the physical affine lattice \(x_0+\Lambda\), its real direction \(W\) and its nearest real point \(z\). The attainable integers for the next reading \(u\cdot x\) form \(t_0+g\mathbb Z\), where \(t_0=u\cdot x_0\) and \(g\) is the gcd of the readings of a basis of \(\Lambda\). Full row rank gives \(g>0\) even after preceding rows of the trace have been fixed. HNF gives the updated offset and kernel for each chosen value. Adding the equation at value \(t\) increases the least real energy by exactly
\[
 (t-u\cdot z)^2/\|\Pi_W u\|^2.
\]
The increments telescope. Try the value of the progression nearest to \(u\cdot z\) first, using a deterministic tie rule. Every other value spends at least \(g^2/(4\|\Pi_Wu\|^2)\) of squared radius. The signed index relative to the nearest progression value has magnitude at most \(1/2+\sqrt B\,\|\Pi_Wu\|/g\).

Suppose \(g^2/\|\Pi_Wu\|^2\ge\lambda>0\) for every reading used through \(B\). Every affordable path differs from the nearest progression value at most \(\lfloor4B/\lambda\rfloor\) times. With at most \(n\) readings, specifying these positions and their signed offsets bounds the number of feasible prefixes per initial arm by
\[
 (n+1)\bigl(1+2n(1+\lceil\sqrt{B/\lambda}\rceil)\bigr)^{\lfloor4B/\lambda\rfloor}.
\]
Generate only progression values inside the exact real interval. An empty interval costs one prefix test. At each conductor boundary choose one next scale by a deterministic rule, paying for its tested menu. Given the exceptional positions and offsets, all other choices are fixed. For a fixed scale sequence, the strides and projected lengths depend only on homogeneous kernels and can be checked before selecting any target. Thus polylogarithmic \(B/\lambda\) suffices for a total quasipolynomial bound when menus and leaves are affordable, even if multiplying the individual box bounds overcounts the paths. The native determinant alone supplies no such lower bound on every stride.

### Joint target test on the same four pinned parents

For a candidate integer tuple \(y\), let \(M\) be the raw integer reading matrix, so the new physical equation is \(Mx=py\). With \(h=py-Mz\) and \(C=M\Pi_W M^{\mathsf T}\), the minimum squared **real** energy on this joint fiber is \(q(z)+h^{\mathsf T} C^{-1}h\). The projected correction \(\Pi_WM^{\mathsf T}C^{-1}h\) attains the bound and is perpendicular to the remaining kernel. For the integral fiber also require \(py-Mx_0\in M\Lambda\), decided by the Hermite basis of the image. Every target failing either condition can be removed before its CVP.

The second run selects the scale with fewest surviving target tuples, breaking ties by scale. At \((7,0)\) scale 3 admits five of its nine real-feasible tuples after integral image membership. At \((9,0)\) scale 1 admits five of nine box tuples by the real ellipsoid. Both first-unit parents retain precisely the same literal target tuples as above. The four joint counts are \(5,1,5,2\), giving **13 exact two-dimensional prices and 22 enumeration nodes**. Among the 128 candidate-scale checks across all parents, 114 have full rank. Selecting the scales in this replay examines 786 rectangle tuples, of which 539 pass the joint real test and 486 pass both joint tests. The root proof, the forced second target, and the independent physical shell audit apply unchanged. [Exact joint and coordinate replay](../code/experiments/relative_carry_affine.py)

## Joint prices before choosing the next target

A [conditional flow calculation](CONDITIONAL_CARRY_FACES.md) certifies the four degree-eight parents on their physical digit graphs. [Integral trace counters](INTEGRAL_TRACE_COUNTERS.md) recover the unnamed degree-64 targets and all their minimizing lifts. For cyclic compatibility one may also [price an entire interval of targets together](CYCLIC_GLUE_PROFILES.md). The [projection-width theorem](ATTAINED_PROJECTION_WIDTH.md) gives prime inputs on which listing all individually attainable targets has exponential width, and the [adaptive version](ADAPTIVE_PROJECTION_WIDTH.md) accounts for two ways of changing the cut after a prefix.

The [three-register construction](ACTUAL_GLUE_MOMENTS.md) retains the original shared residue and all affordable integral words while pricing low-degree moments on a whole interval. [Joint ternary costs](PROJECTED_TRIT_BLOCKS.md) give a separate exact price when the finite group shared across each block cut is small.

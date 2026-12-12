# Joint lane-grade cuts from the second parity bit

Let \(x_0+L\subseteq\mathbb Z^D\) be the actual integral affine section after any certified conductor cuts. Partition its coordinates into \(d\) lanes of sizes \(m_j\) and prescribe positive squared grades \(e_j\). The native congruence is included in \(L\). This test uses all lane grades on the same attained parity space. It gives preserving finite-index cuts and rejection tests at affine prefixes. [Integral affine flags](AFFINE_RESIDUAL_CARRY_SEARCH.md)

## The parity relation and its exact count

Intersect the integer section with \(\sum_{i\text{ in }j}x_i\equiv e_j\pmod2\), as in the ordinary lane parity test. Compute the actual image of the resulting lattice and its affine origin modulo two, written \(a+U\). For \(b=x\bmod2\), an even digit has square zero modulo four and an odd digit has square one. On lane \(j\) the second bit of this square sum is
\[
q_j(b)=\sum_{i<k\text{ in }j}b_i b_k\in\mathbb F_2,
\]
because \(\binom{w}{2}\equiv \lfloor w/2\rfloor\pmod2\) at bit weight \(w\). Thus an original solution must satisfy \(q_j(b)=\lfloor e_j/2\rfloor\bmod2\) jointly in \(a+U\). Write \(c\) for this target. For any further independent binary affine pins, compute the actual reduced affine space and count
\[
C(a,U)=2^{-d}\sum_{\lambda\in\mathbb F_2^d}(-1)^{\lambda\cdot c}
                  \sum_{u\in U}(-1)^{(\lambda\cdot q)(a+u)}.
\]
Every inner sum is a binary quadratic Gauss sum. The complexity is \(2^d\) times polynomial work in \(D\), including enough bits for the count of parity vectors. The cost depends neither on the original prime nor on the size of the parity space. A zero count excludes the full original affine section under the prescribed grades. A positive count certifies only the second parity bit. [Binary quadratic elimination](JOINT_QUADRATIC_CARRY_SEARCH.md)

Use exact counts under successive binary pins to retrieve a residue or to rank and unrank the admitted residue set. To obtain all its common affine equations, retrieve a first residue \(w_0\). Keep the span \(W\) of differences from \(w_0\) among the residues found so far. For a basis of \(W^\perp\), test the opposite affine slice of every basis row in the original gate. When a slice is nonempty it produces a residue outside \(w_0+W\). Rank strictly increases. When they are all empty, \(w_0+W\) is the exact affine hull of the admitted residues. Polynomially many exact count queries suffice. Lift the resulting equations to the integer section by elementary mod-two basis operations or HNF. A strict cut here reduces the lattice by a finite index, preserving rational rank. It preserves every original point in the affine grade section. A full parity hull certifies that this modular test gives no common binary affine cut on the section.

If the actual parity image splits across sets of lanes, compute each component count and multiply. The finest such partition is obtained by joining lane indices that occur together in any row of the canonical reduced row echelon basis of \(U\). If the row-support graph splits, the row span is a direct sum over its components. Conversely, in any lane-supported direct decomposition, projection onto the pivot coordinates identifies each summand with the pivot space in its own lanes. Uniqueness of the pivot-normalized basis then keeps every row in one summand. Affine hulls of nonempty grade relations also factor over these same components. The count cost becomes proportional to \(\sum_C 2^{|C|}\) up to polynomial factors. The replays below use the full gate and do not depend on this optional decomposition.

## Compile a tail once

For a fixed flag with integral direction lattices \(L_i\), at each depth precompute the true binary image \(U_i=L_i\bmod2\). For each nonzero \(\lambda\), form the polar \(B_\lambda\) of \(q_\lambda=\lambda\cdot q\) and compute a symplectic basis of \(U_i\) with pairs \((v_t,w_t)\) and radical vectors \(r_s\). This basis does not use a prefix origin. Store the values of \(q_\lambda\) on these vectors and the corresponding polar linear functionals in the ambient binary coordinates. Define \(\ell_a(u)=q_\lambda(u)+B_\lambda(a,u)\) on each stored vector. The Gauss contribution is zero if any \(\ell_a(r_s)=1\). Otherwise its sign is
\[
(-1)^{q_\lambda(a)+\lambda\cdot c+\sum_t\ell_a(v_t)\ell_a(w_t)}
\]
and its magnitude is \(2^{\dim U_i-\operatorname{rk}(B_\lambda|_{U_i})/2}\). These follow by summing each coupled binary pair and each radical bit independently. At a prefix, all linear evaluations use its actual affine origin. Memoize by its true parity coset. If the direction parity image is unchanged in one flag step, every child inherits the check because its lift changes the origin by an element of the same image. No original-prime table or lane-word lists are needed. One- and two-lane quotient guards may also be tested during the same walk.

## When no affine cut can follow from this gate

Let \(R_\lambda\) denote the polar ranks on \(U\), and let \(r=\dim U\). Restrict to an affine subspace of \(a+U\) of codimension \(k\). A simultaneous deletion of \(k\) rows and columns from a polar matrix reduces rank by at most \(2k\). The exact count therefore satisfies
\[
\left|\frac{C}{2^{r-k-d}}-1\right|
\le 2^k\sum_{\lambda\ne0}2^{-R_\lambda/2}.
\]
In particular, if the right side is less than one, every such slice is occupied. At \(k=0\) the test can be skipped on all affine origins with the given lower lane parities. At \(k=1\) the gate has full affine hull, so omit the hull search. A sufficient common bound is \(R_\lambda\ge 2(d+k)\) for every nonzero \(\lambda\). All ranks and threshold comparisons here have exact binary arithmetic.

For the native check at odd \(p\) without extra integer equations, every physical parity is attained. One adjusts any lift by a multiple of twice one coordinate to satisfy the native equation. After fixing lane-sum parity, the direction space is the direct sum of the even-weight spaces. On an even-size lane of size \(m\), the polar is ordinary binary dot product on that even-weight space, with rank \(m-2\). The least nonzero joint rank is therefore \(m-2\) on equal-size lanes. In particular, a large-lane profile can have an inexpensive exact second-parity-bit gate and admit every low-codimension affine parity slice. This counts admitted parity classes. It provides no universal bound on their shortest integral lifts.

## Other local precisions

An odd auxiliary prime \(q\) gives the analogous count of joint grade equations over \(\mathbb F_q\) in the integer parameters of the section. Character orthogonality uses \(q^d\) quadratic Gauss sums, with exact arithmetic in the \(q\)-th cyclotomic ring. A nonzero combination of Hessian rank \(R_\lambda\) contributes magnitude at most \(q^{r-R_\lambda/2}\). At both odd and dyadic primes, nonsingular local grade solutions can persist through all further prime powers. [Radical atlas and prime-power scope](QUADRATIC_GRADE_ATLAS.md)

## Exact replays

The executable first checks 500 random small affine Gauss counts and their common affine hulls against all words. It then uses the already checked signed conductor cuts and the full affine flag replay at degree 16 and \(p=47,809\). The input cap is eight and all grade profiles are tried. Beyond 280 ordinary lane-parity exclusions, exact second-bit counting excludes 56 profiles. The aggregate affine parity populations at the roots are 61,992 before the test and 7,065 afterward.

The plain mod-four tail tests use 1,172 compiled spaces, 14,028 Gauss terms and 2,022 distinct queried parity cosets. They reduce visits from 7,240 for the parity-only walk to 6,713, with 36 full leaves in place of 91. With `--hull`, 8,869 extra exact counts find strict finite-index cuts on 93 profiles, of total parity codimension 222. The resulting walk takes 5,787 visits and 36 full leaves. All 32 shortest words survive under each continuation.

At degree 64 and \(p=67,073\), cap four, the plain gate excludes 15 profiles beyond the 182 ordinary parity exclusions. It reduces the root populations from 19,176,688,400 to 1,217,168,248 and visits 587,695 prefixes in place of 1,012,028. This compilation includes 6,457 parity spaces and 60,327 Gauss terms. The universal-nonemptiness test skips 1,967 spaces. The walk queries 128,048 distinct cosets and retains all 128 shortest words.

Testing the existing one- and two-lane quotient guards first already reduces visits to 349,653. Adding the plain mod-four gate then saves 15 root visits, leaving 349,638 and the same 128 full leaves, with 56,819 queried Gauss cosets. This measures limited additional pruning on the combined finite fixture. [Replay](../code/experiments/mod_four_grade_moments.py)

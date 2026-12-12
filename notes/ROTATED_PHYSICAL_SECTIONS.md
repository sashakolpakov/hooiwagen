# Intersecting rotated physical sections

Let \(K=\mathbb Q[X]/(X^n+1)\) for dyadic \(n\), with signed coefficient rotation \(Jx=Xx\). Suppose an input procedure gives a finite list of affine sections covering the physical words under consideration. The list may include many parallel translates. Use their rational affine spans in the intersections below. This enlargement preserves coverage. Check the original integral membership and energy on every returned word. The list from an integer raw-target join has, for each section, a fixed integer score \(h\cdot x=T\). Its direction is contained in \(h^\perp\). [Physical sections](CONDUCTOR_PHYSICAL_SECTION.md)

## Full rotation and a dimension bound

For rational subspaces \(S,U\subset K\),
\[
       \sum_{j=0}^{n-1}\dim(S\cap J^jU)\ \le\ \dim S\,\dim U.
\]
To prove this, subtract \(\dim U\,\dim S\) from the left side and call the result \(D(S)\). The function is supermodular. For each fixed \(U'\), the spaces \(S_1\cap U',S_2\cap U'\) have sum contained in \((S_1+S_2)\cap U'\), and their intersection is \((S_1\cap S_2)\cap U'\). The dimension term is modular. Also \(D\) is invariant under \(J\), since \(J^n=-I\). The maximum is attained, because the function has a finite integer range. Sums of maximizers maximize by supermodularity. The maximizer of largest dimension is therefore unique and \(J\)-invariant. Irreducibility over \(\mathbb Q\) forces it to be zero or all of \(K\), where the value is zero in both cases.

Let \(U_1,\ldots,U_t\) be the distinct directions, or any written subspaces containing the respective directions, grouping all affine translates with the same containing subspace. Set \(\Gamma=\sum_i\dim U_i/n\). Assume every rotation of any sought word belongs to the listed union. At a current affine flat \(c+S\), try the \(n\) rotations and compute intersections with every inverse-rotated listed flat for that orientation. There is a rotation for which every new direction has dimension at most \(\Gamma\dim S\). Indeed the average over rotations of the *sum* of the direction-intersection dimensions is at most that quantity. Select one orientation meeting the bound and retain its nonempty compatible children. Any sought word in the parent remains in at least one child.

For \(0<\Gamma<1\), at most \(1+\lceil\log n/\log(1/\Gamma)\rceil\) contractions suffice to reach a point. If \(\Gamma=0\), one intersection suffices. With \(A\) actual listed affine flats, cost through depth \(k\) is at most \((A+1)^{k+1}\operatorname{poly}(n,S_{\rm input})\) apart from the cost of producing the list. Translates count individually in \(A\), while parallel types count once in \(\Gamma\). At fixed input height every path is one system of original rotated affine equations. Ordinary rational elimination, retaining independent equations, bounds the bits independently of a naive sequence of substitutions. A solver can use the actual maximum child dimension over the feasible affine intersections to find better contractions than this sufficient bound, and merge identical flats.

### An energy test on the exact shell

The same affine intersections can reduce an exact energy allowance. On a current flat choose its minimum-norm real point \(c\) and write \(\Delta=B-\|c\|^2\). For rotation \(j\) and direction type \(i\), put \(S_{ji}=S\cap J^{-j}U_i\) and \(D_{ji}=P_S-P_{S_{ji}}\), with orthogonal projectors in the physical coefficient metric. If the type is the exact direction and the child contains \(f\), its minimum-norm point is \(c'=c+D_{ji}(f-c)\). For an enlarged type the true child center gains at least this much squared norm.

Suppose written rational symmetric forms \(H_j\) satisfy \(H_j\preceq D_{ji}\) on \(S\) for every possible type at orientation \(j\), and \(\sum_jH_j\succeq\gamma n P_S\) on \(S\), with \(\gamma>0\). One input choice to test is \(H_j=P_S-\sum_iP_{S_{ji}}\); the individual forms can be indefinite. For a true word of *exact* energy \(B\), \(\|f-c\|^2=\Delta\). Some rotation has a matching child whose squared center norm increases by at least \(\gamma\Delta\). Explore every orientation and retain children satisfying this measurable condition. If the certificate persists with \(0<\gamma<1\), after \(O(1+\log(2+B)/\gamma)\) selected stages the residual allowance is less than \(1/4\). A possible integer word is then uniquely determined by rounding the center, and can be checked directly. Every orientation and offset is charged, giving at most \((1+nA)^{O(1+\log(2+B)/\gamma)}\) visited branches. This alternative needs a certified lower bound on the tested forms along the relevant paths.

## Keeping the half grades fixed

Write \(m=n/2\), \(F=\mathbb Q[X^2]\subset K\), and \(g=J^2\), so \(K\) has dimension two over \(F\). Each of \(g^j f\), \(0\le j<m\), has the same even and odd coefficient energies as \(f\). Form a separate union for every half-grade pair, retaining every possible raw carry and any secondary-grade choices. The opposite half-grade pair supplies the odd rotations. Choosing the split of a hidden optimizer is unnecessary.

Here is a constructive alternative when \(\sum_i\dim U_i<2\alpha m\), for an explicitly chosen rational \(\alpha=u/v\) in \((0,1)\). On any current rational direction \(S\), test all \(m\) rotations for a simultaneous contraction \(\dim(S\cap g^jU_i)\le\alpha\dim S\) for every \(i\). A tested contraction prices the entire union of affine offsets as above. If the direction test fails, the known subspace \(S\) has positive integer score
\[
  D(S)=v\sum_{j=0}^{m-1}\sum_i\dim(S\cap g^jU_i)-um\dim S.
\]
This follows by summing one violating type for each rotation. The same score is supermodular and \(g\)-invariant. Its value on zero is zero and on \(K\) is negative. Any invariant subspace of positive score is therefore an \(F\)-line \(W\), satisfying
\[
  \sum_i\dim(W\cap U_i)>\alpha m.
\]
There is at most one such line: two different \(F\)-lines meet in zero, so summing their intersections with each type would exceed the allowed total direction dimension.

**Finding the line from the actual failed test.** Start at \(S_0=S\) of positive score. If \(gS_t=S_t\), stop. Otherwise choose \(S_{t+1}=S_t\cap gS_t\) or \(S_t+gS_t\) with equal probabilities. If the current dimension is \(a\), the possible next dimensions are \(a-k,a+k\) for the same integer \(k\ge1\). Conditional expected squared dimension increases by at least one before absorption. Thus the expected stopping time is at most \(n^2\), by stopping first at an arbitrary finite horizon. Supermodularity makes the score a bounded submartingale. With \(M=vm\sum_i\dim U_i\), the probability of terminating at positive score is at least \(q=D(S_0)/M\), by bounded convergence.

The walk also admits a **polynomial bit cap**. Put \(H(D)=\log_2\operatorname{covol}(D\cap\mathbb Z^n)^2\), taking the zero-space covolume to be one. This is nonnegative since squared covolume is a positive integer. For rational \(D,E\),
\[
 H(D\cap E)+H(D+E)\le H(D)+H(E).
\]
Extend a basis of the common saturated lattice to bases of the two lattices. Their combined extensions generate the sum. Orthogonally projecting one extension off the other can only reduce the combined volume, and saturating the lattice sum can only reduce it again. The signed integral isometry \(g\) preserves \(H\). Thus \(H(S_t)\) is a nonnegative supermartingale. A finite-horizon stopping argument at the first crossing gives \(\Pr(\sup_t H(S_t)>h)\le H(S_0)/h\). Cap the walk at \(\lceil4n^2/q\rceil\) steps and height \(\lceil4\max(1,H(S_0))/q\rceil+1\). Together these caps lose at most \(q/2\) success probability. Use the determinant of a Gram matrix of the saturated integer kernel to check the height. A bounded height bounds primitive Plücker coordinates and hence rational row-reduced basis bit lengths. Each single intersection or sum before checking the cap has polynomial bits in the previous bound. Repeating with independent coins gives failure probability \(\varepsilon\) in \(O(q^{-1}\log(1/\varepsilon))\) trials, and a returned invariant line is exactly verified. Costs are polynomial in the *numerical* denominator \(v\), the input sizes and the number of written direction types. An exhausted trial budget reports an unresolved case.

In the quotient \(K/W\) the sum of the projected type dimensions is
\[
  \sum_i\dim U_i-\sum_i\dim(W\cap U_i)<\alpha m.
\]
This quotient is one-dimensional over \(F\). The irreducible rotation bound now applies to every projected affine offset, at factor \(\alpha\), and lists the possible points in the quotient within the previous depth bound with \(n\) replaced by \(m\). Each listed quotient point lifts to **one affine \(F\)-line** in the original rational coordinates. A line found at a failed test depends only on the original type family, so the same quotient computation can replace the search for that entire half-grade pair. If the opposite grade pair gives affine lines with direction \(W'\), intersect their inverse odd rotations with these lines. When \(W\ne J^{-1}W'\), the intersections are points or empty. For parallel directions a positive-dimensional affine fiber can remain. A general closest-point operation on that fiber is an additional cost.

## The raw equation at an uncontracted node

There is an unconditional statement about **complete** stalls, even when \(\sum_i\dim U_i\) is large. All sections in this application have \(U_i\subset h^\perp\). Define the computable rational subspace
\[
             W_h=\bigcap_{j=0}^{m-1} g^{-j}h^\perp .
\]
The nonzero dual vector \(h\) generates an \(F\)-line under \(g\); in particular its first \(m\) even rotations are rationally independent. Thus \(W_h\) has dimension \(m\) and is an \(F\)-line. If a current direction \(S\) is not contained in \(W_h\), at some even rotation \(g^j S\not\subset h^\perp\). At that orientation **all** matching sections strictly reduce the dimension. Once \(S\subset W_h\), use the opposite grade pair and odd rotations. Their common kernel is \(J^{-1}W_h\), a different \(F\)-line since \(J\) has no proper invariant rational subspace. Hence some odd orientation strictly reduces every nonzero \(S\subset W_h\). No tuple of possible carry labels must be guessed to select a cutting orientation. With only one dimension lost per stage the worst-case depth can still be \(n\).

## An exact native replay

On \((n,p,\omega)=(8,113,35)\), use the original integral physical-section transfer with degree one, periods \(5,7\), and energy and raw-score parity grades. The search tries every split and carry at each positive grade through five. It selects the rotation minimizing the maximum feasible child dimension, switches to odd rotations on a flat parallel to \(W_h\), and deduplicates flats. The exact squared norm of the closest real point excludes flats outside the energy ball. All remaining points are checked in the original integer coordinates. [Executable replay](../code/experiments/rotated_physical_sections.py)

| Energy | Distinct words | Visited flats over the grade splits | Nonpoint flats parallel to \(W_h\) |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 |
| 3 | 0 | 1 | 0 |
| 4 | 0 | 18 | 0 |
| 5 | 32 | 88 | 13 |

Direct singleton pricing on these same submitted sections returned no witness through five. Rotated intersections recovered all 32 minima of squared length five. Full physical enumeration checked each shell independently. A separate degree-16 control starts the line walk with a noninvariant eight-dimensional space, meeting the unique heavy eight-dimensional \(F\)-line in seven dimensions. It recovers the whole line on the first seeded trial after five steps. The native replay establishes a strict improvement over direct singleton pricing; it does not establish the fractional contraction or small branching cost on every input.

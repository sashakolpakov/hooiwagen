# Selecting affine conductor targets from a rational binomial

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge4\). The input is a split odd prime \(p\) and a root \(\omega\) of order \(2n\). Use the original squared coefficient length \(q\). Define the observable parameter
\[
 h_*=\min_{\substack{a,b\in\mathbb Z,\ (a,b)\ne(0,0)\\a=\omega b\bmod p}}
             \frac{a^n+b^n}{p}.
\]
There is a deterministic \(h_*\operatorname{poly}(n,\log p)\)-bit-operation algorithm for the original minimum, for an arbitrary prescribed affine residue, and for recovering an attaining word. It selects an actual pair of minimizing child labels by eliminating alternate sites on a cycle. The numerical sizes of the shortest energy, the binomial coefficients and the prime do not appear as iteration bounds. Quasipolynomial time follows when \(h_*\) is quasipolynomial in the input length.

## Acquiring the slope and all of its cosets

Gauss-reduce the planar lattice with basis \((p,0),(\omega,1)\). Let \(u,v\) be a reduced basis with \(u\) Euclidean-shortest, \(\|v\|\ge\|u\|\), and \(|\langle u,v\rangle|\le\|u\|^2/2\). Any pair \(w\) attaining the required minimum satisfies \(\|w\|_n\le\|u\|_n\), hence \(\|w\|_2\le\sqrt2\|u\|_2\). For \(w=i u+jv\), the component of \(v\) perpendicular to \(u\) has length at least \(\sqrt3\|u\|/2\). It follows that \(|j|\le1\) and \(|i|\le\sqrt2+1/2<2\). Evaluate the sum of \(n\)-th powers on these nine pairs, dropping zero. Both coordinates of a minimizer are nonzero and smaller than \(p\) in absolute value, since the competitor \((\operatorname{center}_p\omega,1)\) has \(\ell_n\)-norm less than \(p\). Dividing by any common factor would preserve the congruence and reduce its cost. Thus \(\gcd(a,b)=1\), and changing both signs allows \(b>0\).

Set \(N=a^n+b^n\), \(h=N/p=h_*\), and \(\lambda=a-bX\). We have \(\gcd(b,N)=1\). Evaluation at \(a/b\bmod N\) gives
\[
              R/\lambda R\simeq\mathbb Z/N.
\]
Indeed evaluation is surjective, \(\lambda\) is in its kernel, and multiplication by \(\lambda\) has determinant \(N\). Reducing this evaluation modulo \(p\) recovers the specified native row. For target \(t\) represented in \([0,p)\), the entire affine domain is the disjoint union of \(h\) cosets \(t+jp+\lambda R\) for \(0\le j<h\). This also gives all cosets of the original zero-target ideal without factoring \(N\).

At a descendant of degree \(d=n/2^s\ge2\), set \(a'=a^{2^s}\), \(b'=b^{2^s}\), \(T=X^{2^s}\). The modulus identity \(a'^{\,d}+b'^{\,d}=N\) and coprimality persist. The new root is \(a'/b'\bmod p\), the total number of cosets for **every** requested affine residue is still \(h\), and the metric is ordinary coefficient length. Below, use \(a,b,X,n\) for whichever current node is being priced.

## Removing alternate coordinates in the original objective

Inside coset \(j\), write \(w=\lambda^{-1}x\). The coordinate \(w_i\) runs through one prescribed translate of \(\mathbb Z\). Its residue modulo one is explicit:
\[
 \lambda^{-1}=\frac{\sum_{i=0}^{n-1}a^{n-1-i}b^iX^i}{N},
 \qquad w_i\equiv (t+jp)\frac{a^{n-1-i}b^i}{N}\pmod1 .
\]
Let \(M=\max(|a|,|b|)\). Each coefficient of \(\lambda^{-1}\) has absolute value at most \(1/M\). Every inverse row therefore has Euclidean length at most \(\sqrt n/M\). For an arbitrary affine target, rounding all coordinates of one coset's \(w\) to the nearest representatives to zero gives \(q(x)\le n M^2\), since multiplication by \(\lambda\) has operator norm at most \(2M\). For zero target with a nonzero word required, \(\lambda\) itself gives cap \(a^2+b^2\). These caps justify \(|w_i|\le n\) for each needed optimizer. Every site has at most \(2n+1\) allowed rational values irrespective of \(\log M\). Enumerating them takes a quotient and a bounded loop with stride \(N\) in the integral numerators \(Nw_i\).

Form a cyclic chain with local output \(x_i=a w_i-b w_{i-1}\) at \(i>0\), and \(x_0=a w_0+b w_{n-1}\) at the seam. The coset conditions make **all** outputs integral. Each edge initially carries its two boundary values and the true cost \(x_i^2\). For fixed values at adjacent even sites, minimize the two-edge sum over the intervening odd site. Repeat on each pair of the new arcs until one remains, and equate its boundary values at the root. This is the usual min-plus matrix product applied in the conductor order. A constant pair of binary flags records whether a nonzero physical digit appeared in each parity. Propagate by Boolean OR and discard the all-zero root flag when required.

One additional scalar on an arc is sufficient to select a target. Put \(\eta=\omega^2\bmod p\). An edge at odd site \(i\) contributes \(x_i\eta^{(i-1)/2}\bmod p\), and the even edges contribute zero. Add these scalars along the actual minimizing join. At a tie retain any one scalar together with its minimizing cost for each fixed boundary and flags. Future costs depend only on those boundaries and flags. Consequently the final scalar \(r\) belongs to an actual optimum of the specified coset. There is one minimizing record per boundary and flag, even if attaining paths have many distinct scalar readings. Take the best root cost over all \(h\) cosets.

For a nonzero input target \(t\) this operation is already minimizing on its original affine class. For the original SVP use \(t=0\) and the nonzero flag. In either case the selected \(r\) gives the actual child pair
\[
                  (t-\omega r,\ r).
\]
To realize the cut as a translated conductor symmetry choose, for instance, the odd integer \(e\in[-p,p]\) lifting \(2r\bmod p\). In the class \(x(\omega)=t\), requiring also \((\sigma x+Xe)(\omega)=t\) with \(\sigma X=-X\) imposes exactly the two displayed child residues. Keep the selected flags. If a child was wholly zero its contribution is zero. For a nonzero child minimize on its named residue with that flag. Replacing either leg by a better admissible leg would improve the parent, so both subproblems preserve the original optimum. Recursing recovers a physical word without retaining the optimizing path at the previous node. At degree one choose a least absolute residue, choosing \(\pm p\) if a nonzero zero-residue digit is required.

Each coset costs \(O(n(2n+1)^3)\) arithmetic operations for all arcs and their joins. Summing these costs at all descendant degrees costs \(O(h n^4)\) operations up to a constant flag factor. All numerators and costs have polynomial bit length in \(n,\log p\). The parent optimizer here is the alternate-site cycle contraction. The subsequent ordinary child CVPs recover its word and certify its selected target. Their existence alone would leave the parent target unknown.

## An explicit dense optimum at index two

Suppose \(a>b>0\) are coprime and odd and \(p=(a^n+b^n)/2\) is prime, with \(\omega=a/b\bmod p\). The following closed form also applies to this integer modulus when it is composite and \(\omega=a/b\bmod p\) has the stated evaluation meaning. The two cosets in inverse coordinates are \(\mathbb Z^n\) and \((1/2,\ldots,1/2)+\mathbb Z^n\), since all the inverse numerators are odd. The identity
\[
        q((a-bX)w)=(a-b)^2 q(w)+ab\,q((1-X)w)
\]
gives the exact original minimum
\[
             \mu=\min\{a^2+b^2,\ n(a-b)^2/4+ab\}.
\]
In the integral coset, \(q(w)\ge1\) and the nonzero integral word \((1-X)w\) has even coefficient sum and squared length at least two. A unit coordinate attains both bounds. In the half-integral coset \(q(w)\ge n/4\) and \((1-X)w\) is integral and nonzero. The vector \(w=(1+X+\cdots+X^{n-1})/2\) has \(q((1-X)w)=1\), proving joint attainment.

When the second cost wins, write \(d=(a-b)/2\). The input selects the word with all coefficients \(d\) except the constant coefficient \(b+d\). At each conductor split, each child is a constant coefficient array or a constant array with the same added spike at site zero. Evaluating these two prescribed arrays gives the two correct affine targets directly. All arrays are nonzero, and at any proper cut a sibling stays nonzero, so ordinary minimization on each selected affine class preserves its energy by replacement. This branch supplies the targets without the general parent contraction. At \(a=b+2\) the winner can have full support and energy \((b+1)^2+n-1\).

## Exact checks and scope

At \(n=4,p=113,\omega=69\), planar reduction discovers \((6,5)\) with index 17. The contraction yields child residues \((44,1)\), achieving cost 11 compared with the binomial cost 61. At \(n=4,p=353,\omega=237\) it discovers \((5,3)\) and reaches 19 compared with 34. An independent dense residue calculation checks all 113 affine targets in the first example, five in the second, and all targets for both tested orientations at \(p=41\).

The degree-eight replay starts with the 225-bit prime \(26959949881026906405397016763800926787135473698476742690306898724801\) and root \(18113716324745677137745252045165004344535572727423565212333813925165\). It discovers \((268435461,268435459)\) of index two. All recursive cycle contractions together take 5,076 base-edge trials and arc joins. The minimum \(72\,057\,596\,185\,411\,607\) agrees with the closed form and is below the binomial energy \(144\,115\,192\,370\,823\,202\). The replay uses FLINT's rigorous primality check for this fixture. It was found by looking for prime half-norms with \(a=b+2\). [Executable replay](../code/experiments/rational_binomial_targets.py)

The integer-base method already prices every prescribed affine target at cost polynomial in input length times the radix cofactor. The local-inverse method also prices a banded filter once its index and inverse bounds are established. Here the planar calculation discovers the optimal **rational** slope, the explicit inverse bounds every boundary alphabet uniformly in the coefficient heights, and the cycle itself outputs a compatible child residue. The algebraic-remainder search applies to higher-degree filters and distinguishes exact remainder fibers. Its displayed digit and width bounds depend on the numerical energy cap. In this binomial class the cycle works even when that cap is exponential in input length. [Integer radix search](JOINT_SYNDROME_SEARCH.md) · [Native carry stencils](NATIVE_CARRY_STENCILS.md) · [Algebraic remainder fibers](ALGEBRAIC_REMAINDER_FIBERS.md)

In the dense native interval \(p\asymp2^{n/4}\), every admissible rational pair has \(M\ge2\), since \(\omega\ne\pm1\). Thus \(h_*\ge2^n/p\) there. The small-cofactor hypothesis excludes that asymptotic regime.

For a three-coefficient filter, degree-three lattice reduction can select an odd cofactor even when all reordered binomial indices are large. [Quadratic filters and exact affine targets](QUADRATIC_COFACTOR_TARGETS.md)

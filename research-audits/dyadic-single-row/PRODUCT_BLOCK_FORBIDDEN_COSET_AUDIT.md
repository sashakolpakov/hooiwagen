# Product-block avoidance: sharp support and a shared-sum escape

Alexander Kolpakov

The joint product-block proposal minimizes a sum of independent physical block costs outside a union of \(h\) arbitrary additive cosets. Choosing an optimum with the fewest changes from local nearest choices gives a support bound \(2^h-1\). The bound is sharp for genuine unbounded integer quadratic blocks, already in a canonical unary dyadic coefficient lattice. A different operation solves the sharp family, and more generally one unit-coefficient sum congruence, in polynomial bit time independently of its numerical modulus. Neither operation optimizes a general coupled marked Gram.

## Why the proposed support bound holds

Suppose an optimum changes \(s\) blocks from fixed local nearest choices, and minimizes \(s\) among all optima. Every proper Boolean reversion of these changes has no greater cost and smaller support, so is forbidden. For each forbidden coset choose an additive character which is one on that coset after translation and is not one at the optimum. Such a character exists in the corresponding finitely generated quotient. The product of the \(h\) character differences vanishes at every proper reversion and is nonzero at the full optimum.

On the Boolean cube this product has at most \(2^h\) terms of the form \(c_\ell\prod_j\lambda_{\ell j}^{\epsilon_j}\), with all \(\lambda_{\ell j}\ne0\). A function of this form supported only at the all-one corner needs at least \(s+1\) terms. Subtract \(\lambda_{1s}\) times the last-coordinate-zero slice from the last-coordinate-one slice. One term disappears and the result is the nonzero corner function on \(s-1\) coordinates; induction proves the bound. Thus \(s\le2^h-1\). Characters are existential in this argument, not an uncharged acquisition routine.

## Equality on an ordinary quadratic cube

Let \(h\ge1\), \(s=2^h-1\), \(\varepsilon=2^{-h}\), and \(c=(1-\varepsilon)/2\). On \(\mathbb Z^s\) use
\[
                       q(x)=\sum_{i=1}^s(x_i-c)^2.
\]
The unique local nearest choice on every coordinate is zero. Exclude the \(h\) affine cosets
\[
       \sum_i x_i\equiv2^j-1\pmod{2^{j+1}},
                       \qquad 0\le j<h.                    \tag{1}
\]
Their complement is exactly \(\sum_i x_i\equiv s\pmod{2^h}\).

Relative to the all-zero cost, changing a coordinate to one costs \(\varepsilon\), while changing it outside \(\{0,1\}\) costs at least \(2-\varepsilon\). Every coordinate change has nonnegative incremental cost. The all-one word costs \(s\varepsilon=1-\varepsilon\) above baseline, and is the only allowed binary word. Every nonbinary word is dearer. It is therefore the unique permitted optimum and changes exactly \(2^h-1\) blocks.

Adding one unused coordinate at target zero realizes this in \(O=\mathbb Z[\eta]\) of dyadic degree \(2^h\), with canonical coefficient metric and ordinary additive forbidden cosets. The target denominator is \(2^{h+1}\). The example uses a small written target, not huge coefficients. It tests the actual support bound, not the hardness of this easily recognized instance.

## A polynomial-bit joint solver for one shared sum

Consider arbitrary positive rational \(w_i\), rational \(c_i\), and binary integers \(a,M\), \(M\ge1\). The problem
\[
 \min_{x\in\mathbb Z^D,\ \sum_i x_i\equiv a\pmod M}
                            \sum_i w_i(x_i-c_i)^2             \tag{2}
\]
has a deterministic polynomial-bit algorithm with no loop over \(M\) or over supports.

Let \([l_i,u_i]\cap\mathbb Z\) be the one or two nearest integers to \(c_i\). All unrestricted minimum sums fill the integer interval \([L,U]=[\sum l_i,\sum u_i]\). If a permitted sum lies in this interval, assign the tied coordinates to attain it and return an unrestricted minimum.

Otherwise only two sums need be considered: the largest permitted sum below \(L\), and the smallest above \(U\). To see this, for a fixed \(S\ge U\) an optimum can be chosen with every \(x_i\ge u_i\). A decrease below \(u_i\) paired with an increase above another \(u_j\) can be canceled with strict cost improvement. Starting from the upper local minima, the cost is obtained by taking \(K=S-U\) cheapest increments from the increasing arithmetic sequences
\[
       \Delta_i(k)=w_i\bigl(2(u_i-c_i)+2k-1\bigr),
                               \qquad k\ge1.                \tag{3}
\]
These increments are positive, so the optimum is increasing for \(S>U\). The argument below \(L\) is symmetric. This proves the two-sum restriction, including all local ties.

Clear a common denominator of the rational coefficients in (3). Every sequence then has integral starting value and positive integral step. For an integer threshold \(T\), a floor division counts its increments at most \(T\). Binary search finds the smallest \(T\) whose total count reaches \(K\); taking all increments strictly below \(T\) and the required number tied at \(T\) gives the exact minimizing coordinates. The threshold is at most the cost of taking all \(K\) increments on any one axis. Its bit length is polynomial in the input and \(\log K\); for the two selected sums, \(K\le M\). Common denominators, counts, recovered coordinates, and final comparisons all have polynomial bit size. No individual increment is enumerated. An explicit union of residue classes for this same sum row permits the same method after computing its closest permitted sums; an implicitly represented residue set needs its own membership and predecessor/successor algorithms.

Applying (2) to the complement of (1) returns the sharp example's minimum without enumerating its full support. The source of the saving is a single shared sum with unit coefficients. It is not a generic consequence of having few marginal oracle calls.

Arbitrary input coefficients in the reading do not have the same guarantee. Given positive subset-sum weights \(a_i\), target \(b\in[0,\sum a_i]\), and \(M>\sum a_i\), the canonical quadratic objective \(\sum_i(x_i-1/2)^2\) reaches its lower bound \(D/4\) under \(\sum_i a_ix_i\equiv b\pmod M\) exactly when a binary subset sums to \(b\). This is an exact equivalence on the unbounded integer domain: equality in the physical lower bound forces every coordinate to be binary. It does not imply hardness of homogeneous marked SVP.

## Exact equality cannot always be compressed into few exclusions

On \(\mathbb Z\), any arithmetic progression avoiding \(a+2^L\mathbb Z\) has a fixed valuation \(v_2(x-a)<L\). Indeed for progression step \(k\), disjointness requires its representative minus \(a\) to be nonzero modulo \(\gcd(k,2^L)\); that fixes the valuation below \(v_2(k)\). A singleton also covers at most one of the witnesses below. Thus no excluded coset can contain two distinct witnesses \(a+2^j\), \(0\le j<L\). Covering the entire complement needs at least \(L\) cosets, attained by the valuation layers. For prime modulus \(p\), every avoiding progression has step divisible by \(p\), and at least \(p-1\) cosets are necessary and sufficient.

The same lower bounds apply to any higher-dimensional exact coset description whose restriction to an ordinary cyclic line has the stated allowed set, regardless of the orientations of its predicates. They concern exact equality represented as a union of forbidden cosets, not other arithmetic optimizers or tests needed only at a selected energy cap.

The support argument, sharp quadratic example, and shared-sum solver were independently checked algebraically. No numerical experiments were run, and no published manuscript was changed. The unrestricted task still requires a minimum-bearing joint operation for the original full Gram and its coupled residue conditions.

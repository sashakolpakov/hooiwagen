# One long integer coordinate in a submodular formulation of exact SVP

Alexander Kolpakov

The single-prime reduction takes any fixed-rank marked input to \(W=\mathbb Z^D+\mathbb Z u/Q\) with the Euclidean coefficient metric. Every coordinate of \(u\) is a unit modulo \(Q\), and every shortest word decodes to a source minimum. Construction takes expected polynomial bit time. The next basis change works for composite \(Q>2\) if one unit coordinate is available. [Prime construction and decoder](PRIME_CANONICAL_FIRST_MINIMUM.md) · [Earlier scalar path expression](NEGACYCLIC_PATH_INTERVAL_AUDIT.md)

Move a unit coordinate to the first position, multiply the cyclic generator by its inverse modulo \(Q\), and choose signs on the other ambient axes so their centered residues are \(a_i\in[0,Q/2]\). Integral shifts of the generator preserve \(W\). A basis gives the exact squared energy multiplied by \(Q^2\):
\[
              t^2+\sum_{i=2}^{D}(Qz_i-a_it)^2,\qquad (t,z)\in\mathbb Z^D.
\]
The first physical coordinate is \(t/Q\) and the others are \(a_it/Q-z_i\). This parametrizes every word bijectively, including integer axes. Transport the mark through the same basis. The Gram is positive definite with nonpositive off-diagonal entries. Its graph is a star after deleting zero edges. Leaf row sums are at least \(Q^2/2\). Only the central row can have a negative sum. Thus these sign and graph conditions can be acquired on every input.

Negate the word if necessary. On each nonzero class center \(t\bmod Q\) in \([-Q/2,Q/2]\) and round the leaves independently. The integer class has nonzero minimum one in the original metric. A scan of \(1\le t\le\lfloor Q/2\rfloor\) gives exact homogeneous SVP with \(O(DQ)\) arithmetic operations of polynomial bit cost. Ordered integer threshold indicators also give a graph cut on domains of numerical size \(O(Q)\): the cross coefficients are nonpositive and unary squares telescope into unary differences. Enforce \(t\ge1\) for the noninteger branch. Both methods pay for the central chain.

## Binary compression of the central chain

For even \(s\ge16\), take \(Q=s^n+1\) and the native unary progression \((1,s,\ldots,s^{n-1})\bmod Q\), stable under signed shift since \(s^n\equiv-1\bmod Q\). Choose \(b\) with \(2^b\le s/2\). On \(0\le t<2^b\) all coordinates of \(tu/Q\) are already centered, so the closest-coset score is \(F(t)=ct^2\), where \(c=\sum_{i=0}^{n-1}s^{2i}/Q^2>0\). For each \(0\le j<2^b\) the field \(-2cj\,t\) exposes \(j\) as the unique minimizer of \(F(t)-2cj\,t\) on this interval. This concerns restricted price queries. For \(j>0\), the full cyclic score at \(sj\) equals that at \(j\) by rotation, so the same tangent does not globally expose \(j\).

Consider fixed binary graph-cut models on the ordinary address bits. Each may complement a fixed subset of bits, permute them, and minimize over arbitrary auxiliary cut vertices. Its value \(g\) on the switched bits before the requested field is submodular. Indeed choose minimizing auxiliaries at two strings, apply the cut inequality at meet and join, then minimize the auxiliaries there. The models may depend on the full instance. [Graph representability with auxiliary vertices, Kolmogorov–Zabih](https://www.cs.cornell.edu/~rdz/Papers/KZ-PAMI04.pdf#page=9)

Fix the bits in the smaller of the two slope-sign groups of one model. In the remaining \(m\ge b/2\) bits all address weights have one sign. Suppose endpoints \(j_1<j_2\) are returned exactly at their respective fields, with surviving bit sets \(x,y\). For positive weights compare \(x\) with \(x\cap y\) at price \(2cj_1\), and \(y\) with \(x\cup y\) at price \(2cj_2\). Adding optimality gives
\[
 0\le g(x)+g(y)-g(x\cap y)-g(x\cup y)
      \le 2c(j_1-j_2)\sum_{i\in x\setminus y}2^i .
\]
Thus \(x\subseteq y\). For negative weights complement all remaining bits, which reverses order and preserves submodularity. A chain contains at most \(m+1\) states. Each fixed model can return at most \(2^{\lfloor b/2\rfloor}(b+1)\) required endpoints, even with favorable tie resolution. A bank that answers every affine-field query needs at least \(2^{\lceil b/2\rceil}/(b+1)\) models. The argument only needs the reported bits to minimize that model with the stated field. [Monotone minimizers, Topkis](https://doi.org/10.1287/opre.26.2.305)

Choosing \(s=2^{n+1}\) gives \(b=n\) and \(O(n^2)\)-bit modulus. The interval queries here have a direct arithmetic solution by completing the square. The obstruction concerns reusable cuts on ordinary binary digits for a whole family of fields. Changing the cut with the field or seeking only the unshifted global minimum remains possible.

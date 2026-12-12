# Unrestricted orbit-prefix parity asks more than shortest-vector search

**The general orbit-prefix bit is parity-counting hard even on explicitly presented dyadic modules whose shortest vectors are polynomial-time computable.** This is a scope correction for our proposed sufficient oracle, not a hardness theorem for the original exact-SVP target. A generic evaluator for all prefixes would solve a stronger problem than finding one shortest vector.

For a marked module over `R=Z[zeta_(2n)]`, with dyadic `n>=2`, write

\[
 D(L,T)=\frac{\#\{x\in L:q(x)\le T\}-1}{2n}\pmod2.
\]

Nonzero scalar orbits have size `2n`. The [earlier reduction](../../../ONE_PLACE_ORBIT_PARITY.md) shows that this bit suffices for SVP. It does not show that computing all such bits is no harder than SVP.

## Homogenize an affine count and cancel its background

Let `L` have ring rank `r` and a scalar-invariant metric. Let `tau` be a rational vector in its ambient `K`-space, and let `B>=0` be rational. Choose a positive integer square `A=a^2>B`. Define the rank-`r+1` module

\[
 M=\{(x,u):u\in R,\ x-\tau u\in L\},
 \qquad q_M(x,u)=q(x)+A\|u\|_0^2.
\]

It has a polynomial-bit rational basis and invariant Gram matrix. Clearing denominators scales the Gram and cutoff together. At cutoff `T=A+B`, the integer coefficient norm of `u` is zero or one. The zero choice contributes the entire `L` ball through `T`. Each of its `2n` signed-root choices contributes exactly

\[
 N_{\tau+L}(B)=\#\{x\in\tau+L:q(x)\le B\},
\]

because multiplication by that root is an isometry and preserves `L`. Therefore

\[
 N_M(T)-N_L(T)=2n N_{\tau+L}(B).
\]

For `W=M orthogonal-sum L`, pairs with both components nonzero come in independent orbits of size `(2n)^2`, at every total grade. After subtracting the origin, dividing by `2n`, and reducing modulo two, these pairs vanish. Hence

\[
 \boxed{D(W,A+B)=N_{\tau+L}(B)\pmod2.}
\]

This is one bit query at rank `2r+1`. Alternatively two queries, at ranks `r+1` and `r`, suffice. No affine target is supplied to the output oracle: it is encoded in the written module basis. The count includes zero in the affine coset if present; the displayed formula already accounts for it.

## A parsimonious hard family with an easy minimum

Use the odd-binary family in the repository's [two-string CVP proof](../../../../manuscripts/power-gadget/two-strings.tex):

\[
 L=\{(x,y)\in R^2:x(2)=C y(2)\bmod(2^n+1)\}.
\]

The construction maps each three-dimensional matching instance to a target with entries in `{0,1/2,1}` and a radius `B=O(n)`. Every word through the radius attains each coordinate's minimum possible distance. Its second string specifies a matching, and its first string is the unique digit expansion of the corresponding product. Thus the correspondence is one-to-one, including when no matching exists. Choose `tau` as the negative target.

Parity of three-dimensional matching is hard for `oplus P` under parsimonious reductions: Bosboom and coauthors explicitly give a parsimonious chain from 3SAT through positive 1-in-3 SAT to 3-dimensional matching. This antecedent is essential. Parity of the bipartite permanent alone would not establish the claim. [Bosboom et al., Lemma 2.1 and Theorem 2.2](https://erikdemaine.org/papers/PathPuzzles_GC/paper.pdf#page=3).

Take `A` to be an integer square greater than `max(B,5)`. Multiply every squared norm and the cutoff by four. The result is an integral invariant Gram problem of fixed ring rank five and cutoff `4(A+B)=O(n)`. It can even be presented as an ordinary coefficient submodule: write the first component as `(2x,2a u)` and the second as `2y`, with `y in L`. All basis entries are integers since `2tau` is integral. Its orbit-prefix bit is exactly the matching parity.

Nevertheless its shortest-vector problem is easy. The vector `(2-zeta,0)` belongs to `L` and has squared length five. Any word with nonzero anchor `u` has scaled squared length at least `4A>20`. Thus

\[
 \mu(W_{\rm scaled})=4\mu(L)\le20.
\]

Enumerate the coefficient vectors of `L` through squared length five, check the single congruence, and retain the shortest. There are polynomially many such vectors. The same enumeration lists the full shell of `L`; the full shell of `W` lies in either of the two zero-anchor copies. This proves a concrete separation between the costs being requested, without claiming an unconditional complexity lower bound.

## Complexity class and limits of the conclusion

The orbit bit also belongs to `oplus P` for the explicitly dimensioned marked input. A polynomial-bit coefficient box contains its finite ball, by the Gram inverse bound. Guess one fixed-length encoding of a nonzero vector, verify its energy, and accept only the lexicographically least of its `2n` rotations under the given integral action. Computing those rotations has polynomial bit cost and selects exactly one representative per orbit. Parity of the accepting guesses is `D`. The more specialized [dyadic mark](PERIODIC_SYMBOLIC_ROUTE.md) is useful for arithmetic representations, but is not needed for this complexity-class inclusion.

Consequently the unrestricted problem is `oplus P`-complete, already on the rank-five family above. A classical or quantum quasipolynomial evaluator would put all parity-counting problems in the corresponding quasipolynomial model; this is a complexity consequence, not a proof that such an algorithm cannot exist.

The whole-ball reductions transport this hardness to homogeneous cycle counting with a fixed number of local tracks. This argument does **not** establish the same hardness for the two-weight cycle alone, for first-shell-only queries, or for a narrower promised distribution of queries generated by a shortest-vector algorithm. It also does not reduce the hard affine decision problem to ordinary SVP.

For the full SVP research target, the next step should therefore be minimum-bearing boundary acquisition or a proved restricted scalar oracle. The [two-trace identity](CYCLE_NECKLACE_RETURN.md) remains an exact identity. Its existence does not make a universal coefficient-return algorithm routine.

The construction, scaling, primitivity and counting correspondence also passed an [independent audit](ORBIT_BIT_CVP_HARDNESS_AUDIT.md).

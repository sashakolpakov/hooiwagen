# Optimizing an affine residue family at the physical cap

Alexander Kolpakov

For any binary-written integer \(Q\ge2\), let \(a\in\mathbb Z^N\), \(U\in\mathbb Z^{N\times k}\) and \(B\ge0\) be a rational squared Euclidean cap. We can find a least nonzero word of \(a+U\mathbb Z^k+Q\mathbb Z^N\) through \(B\), or certify emptiness, in deterministic bit time
\[
       (1+s)^{O(k)}(k+2)^{O(k+1)}\operatorname{poly}(\text{written bits}),
       \qquad s=\max(1,B/Q).
\]
All generators and the offset may have arbitrary binary height.

## Searching at either modulus size

If \(Q\le(4s)^2\), enumerate the \(Q^k\) coefficient tuples modulo \(Q\). For each resulting residue, center its physical coordinates to get a cheapest lift. The zero residue has a cheapest nonzero word on a signed \(Q\)-axis. Keep the best eligible result.

Take \(Q>(4s)^2\). If a coordinate prefix of the affine family contains \(h+1\) affinely independent points through \(B\), their differences from one of them have lengths at most \(2\sqrt B\). Some \(h\)-row minor of the difference matrix is a nonzero integer. For \(h>k\) every such minor is divisible by \(Q^{h-k}\). Write the matrix as \(U_{\rm pref}C+QE\) over the integers and expand in columns. Every surviving term takes at most \(k\) columns of the first matrix. Hadamard's inequality gives
\[
                Q^{h-k}\le (2\sqrt B)^h < Q^{3h/4}.
\]
The affordable affine hull on each prefix therefore has dimension at most \(4k\), including the singleton bound when \(k=0\).

Start at the empty prefix. Given its affordable affine hull \(F\), intersect the **original prefix family** on the next coordinate with \(F\times\mathbb R\). Every affordable point survives because projection can only decrease energy. Normal forms produce an integral affine lattice of rank at most \(4k+1\), or detect emptiness. Find a first point through the cap, then repeatedly find another outside the affine span of the witnesses already found. In lattice coordinates clear denominators of equations defining this span and test both signs of an integer violation of at least one. At most \(2(4k+1)\) bounded convex integer feasibility tests per extension suffice, each with the same positive quadratic cap. When the tests fail, the span is exact. An empty prefix ball precludes any final word. [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/pdf/1006.4661#page=2) · [Earlier projected integer feasibility](CYCLIC_PIVOT_PREFIX_SEARCH.md)

Reconstruct each affine hull from actual integer witnesses of norm at most \(\sqrt B\). Their entries have bit length \(O(\log(B+2))\). Hull equations and normal-form intersections with the written prefix congruence have polynomial bit length independently of the preceding stage. An invertible coordinate minor and the physical box bound all parameters of the affine basis by integers of polynomial bit length. At the last coordinate optimize over the restricted lattice by binary grade search. To exclude zero use the \(2N\) half-spaces where a coordinate has the specified sign and absolute value at least one. All calls take place in dimension at most \(4k+1\).

## Joint optimization at the parent minimum

In a systematic graph \(y=Hx\bmod Q\) on two \(d\)-dimensional coefficient arms, the integral graph has covolume \(Q^d\). Minkowski on a cube gives a nonzero word through \(B=2dQ\), including equality by a limit. Restrict \(x\bmod Q\) to offset \(a\) and \(k\) generators \(U\). The whole pair has offset \((a,Ha)\) and generators \((U,HU)\) modulo \(Q\). The algorithm costs \(d^{O(k+1)}(k+2)^{O(k+1)}\operatorname{poly}(\text{bits})\) at this cap. An invertible \(H\bmod Q\) permits either arm. Thus \(k=O(\log d)\) ordinary generators suffice for strict quasipolynomial-time joint optimization at every modulus, including in empty families.

The price also holds for the true restriction \(x\in F\) to a supplied rational affine \(k\)-plane. Compute \(F\cap\mathbb Z^d\) by normal forms. In the large-modulus procedure use prefixes of this actual affine graph lattice, whose differences modulo \(Q\) still have at most \(k\) generators. In the small-modulus branch, for each residue price the input lift within \(F\) by affine integer optimization through the cap in rank at most \(k\). Independently center the output arm. If the cheapest pair is zero, compare the cheapest nonzero input in that fiber with the nonzero output axis at input zero.

All \(k\)-element subsets of a polynomial-size dictionary may be tried at the same type of cost. One family containing a minimum suffices. The unrestricted graph has \(d\) ordinary generators even for one cyclotomic track in each arm. A relaxation inspecting only \(k\) output readings can also leave a large full residue image. The earlier affine hint decoder uses a period multiplied by the source lattice and a cap tied to its determinant scale. The coefficient construction uses the physical period \(Q\mathbb Z^N\) and the ratio \(B/Q\). [Affine hints at unknown moduli](UNKNOWN_MODULUS_AFFINE_HINTS.md) · [Scalar clock optimization at higher caps](CYCLIC_DIVISOR_ENVELOPES.md)

## A family supplied at an earlier level of the tower

Let \(q\mid Q,\ d_0=Q/q\). Suppose only \(x\bmod q\) must lie in \(a+U\mathbb Z^k\bmod q\). Every fine pair reduces modulo \(q\) to \((a,Ha)+(U,HU)\mathbb Z^k\). Impose \(y=Hx\bmod Q\) on the whole pair by normal forms. This permits joint pricing of all fine lifts of the coarse family.

Put \(s_q=\max(1,B/q)\). For \(q>(4s_q)^2\) use the same prefix algorithm, computing each projected affine lattice from the original fine constraints. Its difference minors have the required divisibility by powers of \(q\). For \(q\le(4s_q)^2\) enumerate the at most \(q^k\) coarse pairs of residues. Let \(z_c\) be a coordinatewise centered representative of one pair. Every cheap lift has the form \(z=z_c+q\delta\) with integral \(\delta\). Since \(|(z_c)_i|\le |z_i|\), we have \(q|\delta_i|\le2|z_i|\) and
\[
                   \|\delta\|_1\le\|\delta\|^2\le4B/q^2.
\]
Enumerate these corrections as sums of signed unit vectors, including the zero correction. Check the true fine congruence, the nonzero condition and the actual energy. This includes ties at \(q/2\). If \(q>2\sqrt B\), the centered lift is the only possible cheap one. The formulas also work at \(q=1\), starting with the zero residue.

At the homogeneous parent cap \(B=\min(Q^2,2dQ)\) in \(2d\) physical coordinates, \(s_q\le 2d d_0\) and \(B/q^2\le d_0^2\). The total deterministic cost is
\[
 (1+d d_0)^{O(k+1)}(k+2)^{O(k+1)}(4d+1)^{O(d_0^2)}\operatorname{poly}(\text{bits}).
\]
Thus \(k=O(\log d)\) and \(d_0^2=O(\log d)\) permit an exact joint lift of the entire family in the requested time at any written modulus height. The last factor is unnecessary if \(q>2\sqrt B\) or the large-modulus branch applies. A power-of-two ratio \(d_0\) removes \(\log_2 d_0\) final levels from the data that specify the family, while their congruences still enter the optimization. How the family is selected determines whether it contains a shortest word. [Named dyadic lifts](NAMED_DYADIC_LIFT_COMPLEXITY.md) · [The missing bit plane](PENULTIMATE_BIT_WINNING_FAMILIES.md)

## Why the existing one-generator reduction has a different cap

Suppose a homogeneous family with \(k<n\) ordinary generators contains a full marked orbit of a nonzero word through \(B\). Its first \(n\) rotations are linearly independent over \(\mathbb Q\), since the scalar satisfies the irreducible polynomial \(X^n+1\). The same minor argument applied directly to these columns gives
\[
                      B/Q\ \ge\ Q^{1-2k/n}.
\]
An affine family containing the full signed orbit has the same inequality up to a factor \(1/2\) on the right. For \(n\ge2\) pick one of the signed rotations \(Jw,-Jw\) with nonnegative inner product with \(w\). Its difference from \(w\) is nonzero, has squared length at most \(2B\), and all \(n\) of its rotations are in the direction of the affine family. This argument uses the coefficient isometry of the scalar.

In particular the earlier prime cyclic compiler gives \(k=1,Q=p\) after clearing denominators. Its integer numerator lattice is marked, so any cap containing its first word has \(B/p\ge p^{1-2/n}\). A large binary prime in that construction does not give a bit-polynomial cap ratio by composition. The argument still permits a family containing just one orientation of a shortest word. On native graphs the digits needed to choose even one such orientation can include the last bit plane of the multiplier. [Prime cyclic compiler](PRIME_CANONICAL_FIRST_MINIMUM.md) · [Winning families at the last bit](PENULTIMATE_BIT_WINNING_FAMILIES.md)

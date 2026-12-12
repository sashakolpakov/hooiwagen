The primitive-coset problem now has an input-only arithmetic reconstruction
experiment on the nonfree minimum-three example. The mathematical algorithm
below has a proved bound in two explicit parameters. A uniform bound for the
full problem is still missing.

Let \(R=\mathbb Z[\zeta_{2n}]\), let \(I\) be a fractional ideal, and write

\[
q(x)=\frac1n\operatorname{Tr}(\alpha x\bar x),\qquad
P=\alpha I\bar I\subseteq R,\qquad \pi=1-\zeta_{2n}.
\]

Assume the primitive-decoder promise
\(\min_{0\ne x\in\pi I}q(x)>B\). For a primitive point \(v\) of energy
at most \(B\), put

\[
\sigma_v=\alpha v\bar v,\qquad
D_v=(\sigma_v)P^{-1}.
\]

For a real integral element \(\sigma=\sum_{a<n}s_a\zeta^a\), use
\(\|\sigma\|_1=\sum_a|s_a|\). If \(D_\sigma=(\sigma)P^{-1}\) is
integral, conjugation invariant, and has even exponents at self-conjugate
primes, write

\[
D_\sigma=D_{\rm fixed}
  \prod_{i=1}^{t}(\mathfrak q_i\bar{\mathfrak q}_i)^{e_i},
\qquad w(\sigma)=\sum_i e_i.
\]

Here the displayed primes occur in distinct, nonself-conjugate pairs;
\(D_{\rm fixed}\) contains the forced self-conjugate factors. This width
counts the exponents that create allocation choices, rather than the
absolute norm or the conductor.

**A proved parameterized decoder.** Given integers \(S,W\), there is a
quantum algorithm with cost

\[
\operatorname{poly}(\ell+S+W)(2n+1)^S2^W
\tag{1}
\]

which returns a primitive point of energy at most \(B\), with probability
at least \(2/3\), whenever there is such a point satisfying

\[
\|\sigma_v\|_1\le S,\qquad w(\sigma_v)\le W.
\tag{2}
\]

All returned points are verified. Exhaustion means only that this restricted
search found no point; it is not a negative answer to the unrestricted
primitive problem. In particular (1) is quasipolynomial if
\(S\log(2n+1)+W\le(\log(\ell+2))^{O(1)}\). This statement is at ring rank
one and permits nonfree ideals and arbitrary integral invariant metrics.

Enumerate the real integral elements of coefficient mass at most \(S\),
retaining constant coefficient between
\(\lfloor B/2\rfloor+1\) and \(\min(B,S)\). There are at most
\((2n+1)^S\) candidates: encode any such coefficient vector by a length
\(S\) word in \(\{0,\pm e_0,\ldots,\pm e_{n-1}\}\).
Check positivity, membership in \(P\), integrality of \(D_\sigma\), and its
zero \(\pi\)-valuation. Factor \(D_\sigma\), reject odd exponents at
self-conjugate primes, and skip candidates with \(w(\sigma)>W\).
Quantum integer factorization and polynomial-time finite-field and ideal
arithmetic supply the factorization step with bounded error. Every ideal
and norm identity subsequently used can be verified exactly.

For each surviving candidate, enumerate

\[
A=A_{\rm fixed}\prod_i
   \mathfrak q_i^{a_i}\bar{\mathfrak q}_i^{e_i-a_i},
\qquad 0\le a_i\le e_i.
\]

There are \(\prod_i(e_i+1)\le2^{w(\sigma)}\le2^W\) allocations. Each obeys
\((AI)\overline{(AI)}=(\sigma/\alpha)R\). Apply the exact norm-prescribed
generator algorithm to \((AI,\sigma/\alpha)\). It either returns
\(v\in AI\subseteq I\) with \(v\bar v=\sigma/\alpha\), or rejects that
allocation. Its hypotheses are precisely the displayed norm-ideal identity;
no shortest-generator oracle or unrestricted norm-equation solver is used.
This is [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373).

For a point satisfying (2), its own
\(A_v=(v)I^{-1}\) is one of the enumerated allocations. The corresponding
generator test succeeds. Conversely any verified returned generator has the
required energy and primitive residue. This proves correctness and (1).
The bit lengths are polynomial in \(\ell+S+W\): the candidate coefficients
are bounded by \(S\), and allocation ideals divide the integral ideal
\(D_\sigma\), whose norm has polynomial bit length. Bounded-error arithmetic
is amplified over the stated finite work budget.

**Recovery on an order-seventeen ideal class.** Use the input from
[the nonfree certificate](WITTPIC_ALLOCATION.md):

\[
n=32,\quad R=\mathbb Z[\zeta_{64}],\quad
I=\frac{(193,\zeta_{64}-94)}{(193,\zeta_{64}-154)},\quad
q(x)=\frac{\operatorname{Tr}(x\bar x)}{32},\quad B=3.
\]

Here \(I\bar I=R\), the ordinary ideal class has order seventeen,
the minimum is three, and the \(\pi I\) minimum is four. Those facts have
the independent exact certificate in
[nonfree_class.py](../code/experiments/nonfree_class.py).

The new search takes [the input ideal](../code/experiments/nonfree_input.json) and
threshold, enumerates increasing
coefficient-mass shells, and reconstructs from the bounded allocations.
It does not read a short vector, a correlation of a short vector, or the
successful shell. It finds

\[
\sigma=3-(\zeta^8+\zeta^{-8})+(\zeta^{12}+\zeta^{-12}),
\qquad \|\sigma\|_1=7,\qquad N(\sigma)=31^8.
\tag{3}
\]

The residual ideal has four distinct primes of norm \(31^2\), in two
conjugate pairs, each with exponent one. Hence \(w(\sigma)=2\) and there
are exactly four allocations. The search reaches (3) after 196 correlation
candidates, 63 positive candidates, and 90 allocation proposals in total.
The returned vector has denominator 193; its full coefficients and its
integer coordinates in the input basis are retained in
[nonfree_search.json](../code/experiments/nonfree_search.json).

The experiment currently uses PARI principal-ideal and unit computations
to propose generators, in place of an implementation of the complete
Lenstra--Silverberg algorithm. This distinction matters for negative
answers. The experiment makes no completeness claim for PARI's computed
class group and does not treat a failed proposal as a certified
nonexistence result. Positive output is independently checked over
\(\mathbb Q\): input-ideal membership, primitive residue, energy three,
and the complete identity \(v\bar v=\sigma\).

There is also an independent check of the four-allocation description.
It finds the four irreducible quadratic divisors of both
\(X^{32}+1\) and \(\sigma(X)\) modulo 31; nonsquare discriminants certify
the residue degrees. Their indices and \(N(\sigma)=31^8\) prove the full
factorization of \((\sigma)\). The integer ideal \(v\bar I\) has index
\(31^4\) and lies in exactly one prime from each pair, certifying its
winning allocation. None of these positive-certificate checks uses PARI.

```
python3 experiments/nonfree_search.py
python3 experiments/nonfree_search.py --replay
```

**An unbounded-degree nonfree branch.** The preceding decoder also has a
uniform polynomial bound on all scalar extensions of this example, even
when the input basis is changed arbitrarily. Put

\[
d=2^a,\quad K_a=\mathbb Q[\xi],\quad
\operatorname{ord}(\xi)=64d,\quad
I_a=I\,\mathbb Z[\xi],\quad \zeta=\xi^d,\qquad
q_a(x)=\frac{\operatorname{Tr}_{K_a/\mathbb Q}(x\bar x)}{32d}.
\]

The decomposition
\(I_a=\bigoplus_{j<d}\xi^j I\) is orthogonal for this normalized trace
metric. Thus its minimum is three. The
[bounded scalar-lift theorem](BOUNDED_SCALAR_LIFT.md) shows that its
primitive-kernel minimum remains four. The ordinary ideal class has
order seventeen: extension makes its seventeenth power principal, while
principality itself would imply \([I]^d=1\) by the ideal norm, contrary
to \(\gcd(d,17)=1\).

Substitute \(\xi^d\) for \(\zeta\) in (3), obtaining \(\sigma_a\).
Its coefficient mass is still seven. Each of its four residual primes
remains prime in \(K_a/K_0\). Here is a direct proof of the splitting
assertion, without a class-group assumption:

\[
v_2(31^{2^t}-1)=t+5\quad(t\ge1),\qquad
\operatorname{ord}_{64d}(31)=2d.
\tag{4}
\]

The first identity starts with \(31^2-1=2^6\cdot15\). Each squaring
increases the valuation by one, because the preceding power is \(1\)
modulo four. The second identity follows by finding the smallest
power-of-two exponent for which the valuation reaches \(6+a\).
The checked quadratic prime factors at the base are

\[
X^2+5X-1,\quad X^2+8X-1,\quad
X^2+23X-1,\quad X^2+26X-1\pmod{31}.
\]

After substituting \(X^d\), each has degree \(2d\) and is irreducible
over \(\mathbb F_{31}\): all its roots have order \(64d\), hence
Frobenius orbit length \(2d\) by (4). The conjugate pairings persist.
Consequently

\[
N(\sigma_a)=31^{8d},\qquad w(\sigma_a)=2,\qquad
\#\{\text{allocations for }\sigma_a\}=4
\tag{5}
\]

at every tower level. Large absolute norm has not increased the number
of reconstruction choices.

Apply the decoder with \(B=3,S=7,W=2\), using the complete
norm-prescribed generator algorithm in its mathematical specification.
At this threshold every off-diagonal correlation coefficient has
absolute value at most one. A real candidate of mass at most seven
therefore has at most two nonzero independent off-diagonal coefficients;
there are \(O(n^2)\) candidates, where \(n=32d\). Candidates with larger
allocation width are skipped before reconstruction. The successful
\(\sigma_a\) always survives and has four allocations. The total quantum
running time is polynomial in the full input bit length.

This guarantee includes every integral Gram/action presentation
\(R_a\)-linearly isometric to \((I_a,q_a)\). The correlation polynomial
and the ideal \(P\) are independent of the choice of input
\(\mathbb Z\)-basis; changing the rational \(K_a\)-coordinate multiplies
the ideal by a scalar and divides the metric by its relative norm,
leaving \(P\) and \(\sigma_v\) unchanged. Polynomial-time rational linear
algebra recovers a fractional-ideal presentation from a rank-one scalar
action. Thus the argument does not rely on visibly orthogonal blocks in
the supplied Gram matrix. This is a restricted family, not a novelty
claim or a theorem for every nonfree ideal class.

**The remaining structural issue.** This supplies an explicit arithmetic
decoder on the additional witness promise (2), and a successful nonfree
instance of that decoder. It does not prove that all inputs possess such
a witness with quasipolynomial parameter cost, or supply the higher-rank
analogue.

Absolute coefficient mass alone cannot have the needed universal bound.
For example, for \(n\ge4\) take the free coefficient lattice with

\[
G_N=NI+J+J^{\mathsf T},\qquad N\ge5.
\]

Its Gram content is one. Its shortest vectors are the signed coefficient
basis vectors: for coefficient energy at least two,
\(q_N(x)\ge(N-2)\|x\|^2>N\), whereas a basis vector has energy \(N\).
The primitive-kernel minimum is \(2N-2>N\). Every shortest correlation is
\(N+\zeta+\zeta^{-1}\), of mass \(N+2\), which can be exponentially
large in the bit length of \(N\). The basis already solves these examples.
Thus a full proof needs a candidate construction adapted to the input
metric, or a different sampler; it cannot assert small absolute mass from
fixed ring rank and the kernel promise alone.

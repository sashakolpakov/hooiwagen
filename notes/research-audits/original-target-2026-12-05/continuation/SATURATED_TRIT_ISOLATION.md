# Input-generated phase isolation with local ternary scores

The repository already proves an additive ternary isolation rule in [TERNARY_MINIMUM_ISOLATION.md](../../../TERNARY_MINIMUM_ISOLATION.md). The [exact saturated coefficient embedding](../../../SATURATED_COEFFICIENT_EMBEDDING.md) removes its coordinate-locality obstacle for arbitrary marked invariant metrics. Together they isolate one original shortest **physical vector** with constant probability, keeping the number of coefficient tracks a constant multiple of the original ring rank. The result does not produce a shortest vector, and its scored objective is not a homogeneous invariant quadratic form.

## Saturation makes the intrinsic trits local

Let `L` be an input of ring rank `r`, with arbitrary positive integral invariant Gram matrix and marked dyadic action. The exact construction returns an explicit scaled isometry

\[
 f:L\longrightarrow M=V\cap R^s,\qquad s=6r,
 \qquad q_0(f(x))=c q_L(x),
\]

where `V` is a rational `K`-linear plane and `c` is a positive integer. Write `N=sn` for the ambient integer coefficient dimension. Saturation gives the exact identity

\[
                        M\cap3R^s=3M.
\]

Indeed, if `z=3a` belongs to `M` with `a` integral in the ambient coefficient space, then `a=z/3` belongs to `V` and hence to `M`. The other inclusion is immediate.

Let `mu` be the squared minimum of `M`. If two distinct shortest words `x,y` have the same ambient coefficient trits, then `x-y=3z` for some nonzero `z` in `M`. But

\[
     9\mu\le q_0(x-y)\le(\sqrt{q_0(x)}+\sqrt{q_0(y)})^2=4\mu,
\]

which is impossible. More generally the same injection holds on every ball of squared cap `T<9mu/4`. No value of `mu`, shortest word, line or profile is needed to construct or read these ambient trits.

Saturation is essential to this argument. In the ordinary presentation `M=3R` every shortest vector has zero ambient trits, although its intrinsic class modulo `3M` is nonzero. Merely clearing denominators in an arbitrary coefficient embedding does not fix this. The new saturated plane does.

## A polynomial-range score isolates one original minimum

For each of the `N` coefficient positions `j` and each trit `a` in `{0,1,2}`, choose an independent uniform integer weight `h_(j,a)` from `{1,...,6N}`. Set

\[
 \sigma(x)=\sum_{j=1}^N h_{j,x_j\bmod3},
 \qquad 0\le\sigma(x)\le6N^2,
 \qquad A=6N^2+1.
\]

The isolation lemma applied to the `3N` position/trit literals gives probability at least one half that `sigma` has a unique minimizer on the unknown finite set of shortest words. For completeness, condition on every weight except one literal. The least cost of a set containing that literal is affine of slope one in its weight; the least cost among sets omitting it is constant. There is at most one value of the weight at which these two minima agree. If two different trit words tie globally, some differing literal has this event. A union bound over `3N` literals and `6N` possible weights gives failure probability at most one half. Injection of the trit words lets this conclusion distinguish the actual physical minima.

Now minimize, over nonzero `x` in `M`,

\[
                         A q_0(x)+\sigma(x).
\]

Since `q_0` is integral and the entire score range is less than `A`, every minimizer of this objective is an original shortest word. On the isolating event it is unique. The score table and its evaluation have polynomial bit cost and polynomial description length. The embedding is classical Las Vegas expected-polynomial; sampling the score succeeds with the stated constant probability. This is an input-generated objective construction, not a sampler for the winning word and not a certificate that a given table succeeded.

The winning integer score has an absolute gap of at least one. Its relative gap can be as small as the reciprocal of `A c mu(L)+6N^2`, which may be exponentially small in the written input length. No inverse-polynomial relative approximation gap is asserted, and the construction alone does not prepare a normalized low-temperature state.

The older literal argument supplies the isolation theorem; its general combinatorial source is [Mulmuley, U. Vazirani and V. Vazirani, *Matching is as Easy as Matrix Inversion*](https://ics.uci.edu/~vazirani/MVV.pdf). The new implication is locality in written coefficient positions for all the invariant-metric inputs handled by the saturated embedding, including nonfree modules. No new isolation lemma is claimed.

If scalar invariance itself is desired, set `sigma_orb(x)=min_(0<=k<2n) sigma(zeta^k x)`. This costs only `2n` explicit score evaluations, is scalar-invariant, and on the same good event selects exactly one original shortest scalar orbit. Optimizing `Aq+sigma_orb` has the same value as optimizing `Aq+sigma`, since the feasible set is rotation-stable; a winning scored word gives the winning orbit. This version is still nonquadratic, and its displayed representation is a minimum of shifted separable scores rather than one homogeneous local interaction. Thus it restores invariance without giving a new optimizer or preserving the quadratic metric class.

## Exact transfer to the cycle, with the changed objective stated

Choose any source basis incumbent to obtain a written cap `B`. Apply [exact-grade packing](../../../EXACT_GRADE_ONE_CHECK.md) through cap `cB`, including its one dummy track, and let the separated integer row be `w` with `s+1` entries. Use ternary score zero on the dummy coordinate, which is zero on every physical word through the cap. The original `N` coordinates retain their score table.

The exact packing identifies the physical ball with nonzero signed cycle states. Define at position `j`

\[
 \Phi_j(v)=\min_{\substack{d\in\mathbb Z^{s+1}\\w\cdot d=v}}
       \left(A\|d\|^2+\sum_{a=1}^{s}h_{(a,j),d_a\bmod3}\right).
\]

Then minimizing `sum_j Phi_j(t u_j-u_(j-1))` over nonzero integer states with negative seam `u_(-1)=-u_(n-1)` recovers a shortest source word, uniquely with probability at least one half. The winner is inside the packed ball: an incumbent there has cost at most `A cB+6N^2`, whereas any physical word of squared norm greater than `cB` costs at least `A(cB+1)`. Within this ball separated weights make the physical lift unique. A cheaper alternate local lift would give another physical word with the same emission inside the ball, contradicting that injectivity.

Each local point price is computable at fixed ring rank in polynomial bit time. Enumerate all `3^(s+1)` trit tuples `a`. Write `d=a+3z`; retain a tuple only if `w dot z=(v-w dot a)/3` is an integer affine equation. The first weight is one, so its solution lattice is explicit. Exact closest vector in this fixed-dimensional affine lattice minimizes `||a+3z||^2`; the literal score is constant on the tuple. Compare the resulting prices and retain a witness. This uses `2^O(r)` times polynomial bit work. The global integer state interval is not enumerated by this local operation.

The original quadratic cycle had identical even local costs. The new `Phi_j` are generally position-dependent and not even. Scalar rotation is no longer an isometry of the scored objective. Therefore this is not a reduction to ordinary unique-orbit module SVP, nor may the homogeneous two-trace algorithm be applied without another argument. It is a reduction to unique minimization with explicitly bounded local ternary perturbations. Obtaining the global minimum of that objective remains the research target.

Where the balanced block algorithm already prices an exact physical fiber, a lexicographic pair `(quadratic energy, ternary score)` can select among its quadratic optima without widening its carry windows or quadratic candidate bounds. This observation does not remove the half-window rigidity obstruction: if a low-energy feasible word has no alternative completion in a half window, changing its score cannot create one.

## What the phase question becomes

An automatic phase restriction at polynomial construction cost is available if this modest enlargement of the local objective is allowed. Insisting on a scalar-invariant quadratic objective leaves the peer's unitary-phase obstruction in force. An algorithm for the scored cycle would solve the original full objective, but point-pricing its local terms does not provide such an algorithm.

## Independent audit and frozen finite checks

An independent agent checked the saturation identity, zero-state and dummy-track handling, the incumbent cap argument and the residue-wise fixed-dimensional CVP. The [frozen replay](saturated-trit-isolation/README.md) uses `3R` at degrees four and eight, with the explicit saturated exact embedding `3u -> (u,3u,2u,2u)`. All original minima have zero ambient trits before embedding, whereas the embedded minima have distinct trits. Of 256 fixed trials, 253 and 251 respectively selected a unique minimum. On a separate supplied 64-word degree-sixteen shell there were 254 unique selections; that shell was accepted as fixture data, not certified by this experiment. The theoretical bound is one half uniformly; these observed frequencies are not a stronger general guarantee.

For `w=(1,7)`, all 3,281 tested residue-based local prices agreed with direct enumeration, including every tied optimal lift. These checks validate the local construction and preserve failed trials. They do not measure acquisition coverage or solve the scored cycle globally. [Protocol, source and results](saturated-trit-isolation/README.md)

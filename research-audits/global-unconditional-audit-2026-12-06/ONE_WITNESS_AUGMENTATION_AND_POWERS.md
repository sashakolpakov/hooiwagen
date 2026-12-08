# Two proposed one-witness operations that do not remove the search

This note checks two concrete alternatives to theta-prefix and quotient
enumeration. Neither supplies the missing unrestricted algorithm. The
arguments reject the stated operations, not all local-improvement methods
or all nonlinear amplifications.

## Conformal augmentation

Use the physical coefficient presentation of an integral homogeneous graph
lattice `L ⊂ Z^D`, with energy `q(x)=sum_i x_i²`. Call a nonzero word
conformally indecomposable if it cannot be written `x=u+v` with nonzero
`u,v ∈ L` and `u_i v_i >= 0` at every coordinate. These are its Graver
elements. Every shortest word is conformally indecomposable, since

    q(x)=q(u)+q(v)+2 sum_i u_i v_i > max(q(u),q(v)).

Consequently minimizing energy over the Graver elements is exactly the
original homogeneous SVP. Calling this selection a single augmentation
does not price it. A bounded-support implementation needs an additional
theorem that one of its retained moves suffices on every input.

Ordinary separable-convex augmentation on the whole lattice instead reaches
zero. Excluding zero requires extra constraints or a separate nonzero
search argument. Splitting into coordinate-sign cases is legitimate, but
the resulting pinned integer optimizations still need an algorithm.
Neither a Graver-best oracle nor an unpriced list of all conformal moves
is a new global operation. The argument uses the coefficient graph model;
arbitrary off-diagonal Gram energies need not have this conformal property.

## Ring tensor powers change the objective

For a rank-one ideal with metric `q(x)=av(α x bar(x))`, its tensor power
over `R` has ideal `I^k` and metric coefficient `α^k`. A pure word `x^k`
has energy `av(h_x^k)`, where `h_x=α x bar(x)`. This is generally different
from `q(x)^k`; even written candidate order can reverse.

In `Z[ζ_8]`, let `x=1+sqrt(2)` and `y=2`, with coefficient metric. Then

    q(x)=3 < 4=q(y),
    q(x²)=17 > 16=q(y²).

These equalities follow from the two real embeddings of `sqrt(2)`.
They invalidate trace-order amplification for pure powers, without
asserting that either candidate is shortest in `R`.

The archived canonical unitary ideal `I=P/bar(P)` in degree 32, with
`P=(193,ζ_64-94)`, also supplies a failure at the actual minimum. Existing
exact certificates show `mu(I)=3` and

    I^17 = u R,       u=β/bar(β),       u bar(u)=1.

The written `β` has ideal `P^17`, certified by its multiplication
determinant and Hensel-root divisibility. Hence `mu(I^17)=1`, whereas
`mu(I)^17=3^17`. This uses an explicit polarized certificate, not an
assumption that ordinary principality preserves the metric.
[Order-17 certificate](../../WITTPIC_ALLOCATION.md#an-unconditional-order-17-example)
and [independent theta replay](generic-unitary-theta/README.md).

No norm-one generator `w` of `I^17` has a seventeenth root in the field:
`z^17=w` would imply `(z)^17=I^17`; prime-ideal valuations would then give
`(z)=I`, contradicting the source's proof of ordinary nonprincipality.
Thus a shortest output of this ring tensor cannot be pulled back by taking
a field root. General ideal-tensor elements are sums of products, not only
pure vector powers.

## Explicit ordinary tensor features have a different cost

An ordinary real tensor sends a pure vector to energy `q(x)^k`. Retaining
only pure tensors requires a nonlinear constraint; the full tensor lattice
also permits sums, so no exact-SVP reduction is asserted. Even before that
issue, its ambient dimension is `n^k`, or `binomial(n+k-1,k)` for symmetric
tensors.

For an integral first gap `mu` versus `mu+1`, the pure-power energy ratio
is `(1+1/mu)^k`. Amplification past a fixed factor greater than one requires
`k=Ω(mu)`. Canonical unitary classes with `mu=Ω(n)` occur by the existing
[class minimum bound](../../IDEAL_CLASS_MINIMUM.md). The symmetric dimension
is already exponential on these inputs. A succinct contraction would need
its own acquisition and optimization theorem; a short tensor description
does not provide one.

The unresolved task remains a priced operation that selects an improving
word or certifies global nonzero emptiness. These transformations do not
supply it, and this audit proves no general lower bound against finding it.

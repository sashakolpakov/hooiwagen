# Can a rich chosen syndrome remove the prime-supply assumption?

Alexander Kolpakov

Replacing uniform syndrome filling by a deliberately chosen rich fiber does
not by itself bypass the existing descent obstruction. That obstruction is
pointwise in the syndrome. The newer two-sided parameter range changes its
constant from nine to **36**; the geometric mechanism remains the same.
Pure dyadic unary kernels also admit a simpler polynomial small-ball bound,
including nonlinear families. Neither observation settles coupled modules
with arbitrary invariant metrics or the original unrestricted SVP target.

## What CRT descent actually rules out

Keep the coefficient metric, balanced parity-block layout and root tag of
the [block-floor construction](BLOCK_FLOOR_FIRST_MINIMUM.md). Let
\(K=I\cap\ker D_Q\) be the homogeneous kernel, and require
\(\mu(K)>d+a\), where the root-tagged floor has squared energy \(d+a\).
If the odd ideal extends one standard quadratic step, then
\(K=K_0\perp XK_0\). Each lane of a normalized floor word has squared
energy \(d/2\). For \(M\) distinct projections in one lane of the same
fiber, the pair-distance identity gives
\[
 \binom M2\mu(K)\le M^2d/2,
 \qquad M\le\frac{\mu(K)}{\mu(K)-d}<1+\frac da.
\]
The original condition \(a>d/3\) gives at most three projections per lane
and nine words. The [two-sided construction](TWO_SIDED_BLOCK_FLOOR.md)
permits \(a>d/6\), giving at most six per lane and 36 words. Quoting nine
uniformly for that newer parameter range would be incorrect.

After two standard descent steps, each of the four lanes has squared
energy \(d/4\). Two projections are at squared distance at most \(d\),
below \(\mu(K)\), and therefore must coincide. Every fiber is a singleton
or empty. These conclusions hold for every offset, including one chosen
using the source graph. Products, powers and CRT combinations of odd ideals
which individually descend still descend.

More than the applicable constant number of protected floor words requires
an odd prime splitting at the last step, with unequal valuations over a
lower prime. For dyadic \(n\ge8\), the necessary residue classes are
\(p\equiv1\pmod{2n}\) or \(p\equiv-1\pmod n\). This necessity provides
no upper bound on the size of such a prime and is not a replacement for the
prime-supply hypothesis. [Exact descent and residue-order proof](BLOCK_FLOOR_COMPLEXITY_CONSEQUENCES.md#why-deliberately-chosen-syndromes-still-require-a-prime-splitting-at-the-last-step)

Graph independence is needed only for the subsequent averaging argument
about a designated optimum. A graph-dependent choice could in principle
retain a singleton encoding a satisfying assignment. A small fiber count
alone does not give an algorithm to find that point. For the particular
consecutive-moment constructions, however, the existing
[inert moment recovery](INERT_MOMENT_RECOVERY.md) supplies an actual decoder
in its stated regimes, even for source-dependent targets. Its higher-jet
list bound must not be applied to ordinary residue readings alone.

## A direct small-ball bound for pure dyadic kernels

Let \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\), \(n\ge2\), and
\(K=\pi^eR\) in the coefficient metric. Write
\(e=q n/2+r\), \(0\le r<n/2\). Since
\((1+i)R=\pi^{n/2}R\), multiplication by \((1+i)^{-q}\) identifies
\(K\) with \(\pi^rR\) by a similarity of squared factor \(2^{-q}\).
The remaining lattice has squared minimum one for \(r=0\), and two
otherwise: a proper ideal contains no coefficient unit, while \(1+i\)
belongs to every \(\pi^rR\) in that range.

Consider any rational center and a squared radius strictly below \(\mu(K)\).
After this similarity, the radius squared is below two and the lattice is
contained in \(\mathbb Z^n\). Round the transformed center \(z\) to
\(c\in\mathbb Z^n\). For every point \(u\) in the ball,
\[
 \|u-c\|^2\le4\|u-z\|^2<8.
\]
Thus \(u-c\) is an integer vector of squared energy at most seven and hence
of one-norm at most seven. There are at most \((2n+1)^7\) such vectors;
enumerating padded signed-unit sums and checking membership lists the entire
ball. For a closed radius through \(\mu(K)\), exponent eight suffices.

The same exponent seven applies to orthogonal products of pure dyadic unary
tracks. Normalize each track, let \(a\) be the least squared similarity
scale, and observe \(\mu_{\rm total}\le2a\). The total unweighted squared
radius in normalized coordinates is below two; rounding gives total integer
energy at most seven across all coordinates. Explicit-basis bit height pays
for the powers of \(1+i\); a merely compact binary exponent is a different
input representation.

This is a small-ball/output-size corollary of the existing
[ramified decoder](../../RAMIFIED_BLOCK_TRANSFER.md) and its
[unary theorem](../../manuscript/src/dyadic-decoding/ramified.tex), not a new CVP
algorithm. It rules out exponentially rich protected fibers even when the
witness family is nonlinear and the center is chosen adaptively. Arbitrary
coupled modules or a metric not preserved by these similarities are outside
the argument.

## Binary linear families and nonroot tags are separate issues

For a full affine binary quasi-cyclic code on \(r\) tracks, of dimension
\(k\), the repository proves, in any positive definite metric and at any
center,
\[
 \mu\le4^{4r-1}A/k,
\]
where \(A\) is the mean squared completion energy. At fixed rank a growing
full affine binary code cannot therefore lie below the homogeneous minimum.
This uses XOR closure and does not apply to an arbitrary nonlinear
constant-weight subset; its affine span can contain much more expensive
representatives. [Proof and algorithmic extraction](QC_BINARY_AFFINE_FLOOR.md)

Many nearest representatives also do not suffice to isolate the desired
tagged first shell. For the separable construction
\(x-uy\in I\), cost \(q_0(x)+a q_0(y)\), write
\(c=\min_{u+I}q_0\), \(d=\mu(I)\), and
\(f(y)=\min_{uy+I}q_0\). Strict root-tag isolation requires
\[
 \max\!\left(0,\sup_{y\text{ nonzero, nonroot}}
       \frac{c-f(y)}{q_0(y)-1}\right)<a<d-c.
\]
This is a diagnostic inequality, not a priced oracle for \(f\). The existing
169-binary-word parity repair has \(c=4,d=6\) and a norm-two tag with
residual cost at most two, demanding both \(a>2\) and \(a<2\).
[Exact floor and tag comparison](exact-floor-audit/parity/RESULTS.md)

A new perturbation could instead try to exploit a mixed initial tie while
leaving unwanted first-shell types uncompetitive. The strict-separation
argument alone does not exclude that change. It would need an explicit
proof controlling those types, rather than assuming their shell can be
listed cheaply.

## The remaining structural opening

Two coupled payload tracks with a root tag, for example
\(x-Ay=bz\pmod{P^k}\), need not form an extended residual module even when
the scalar ideal \(P\) descends. Fixing \(y\) returns to the unary issue;
varying \(x,y\) jointly changes it. This is an uncovered case, not a
construction of a rich protected fiber. Generic fixed-prime rows already
meet the [uniform collision and fixed-modulus bounds](FIXED_PRIME_QC_FLOORS.md).
The actual missing construction must supply a written additive module basis,
physically affordable completions, and simultaneous homogeneous/nonroot
control. A nonlinear membership predicate or many formal assignments is
not that basis construction. No unconditional prime bypass or unrestricted
solver follows from this audit. No numerical experiment or publication edit
was performed.

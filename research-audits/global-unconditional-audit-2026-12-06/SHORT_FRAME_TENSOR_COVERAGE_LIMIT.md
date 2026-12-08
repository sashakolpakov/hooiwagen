# Short frames do not by themselves force scheduled tensor coverage

**Status.** Analytic audit, 2026-12-07. The root and Socratic peer
independently checked the construction and count before writing.
The root and Socratic peer completed full saved-text reviews and passed
them without corrections. No mathematical executable, import,
probe, experiment, verifier, or historical replay was run. Only this
new note was written.

The scheduled tensor processor is complete on its stated modular-rank
strata. The approximation guarantee for its frame does not imply that
a minimum lies in those strata. This already occurs on the canonical
free unary lattice: two short primitive orbit frames can jointly
generate the full dual while every minimum misses every scheduled
power and bit order in either frame.

This concerns **allowed source outputs**. It does not refute the
proposed coverage probability for the actual specified randomized
preparation. This example has a one-step additive repair and is also
covered by existing norm-one procedures.

## Antecedents and the additional observation

[Modular tensor directions](../../MODULAR_TENSOR_DIRECTIONS.md#why-one-chirp-does-not-cover-typical-dense-inputs)
already uses counting to limit a particular tensor-rank family on
native prime lattices, with its own mask and original-word bounds.
[Saturation index stabilization](SATURATION_INDEX_STABILIZATION.md#every-proper-section-can-already-be-optimal-far-above-the-minimum)
already gives legal approximate source frames on a coefficient cube
whose incumbent-local saturated sections do not improve the incumbent.
The short-generator example in
[signed multiplier compression](SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md)
already separates complete additive generation from coverage by a
restricted multiplicative family, with an explicit additive escape.

Here the tensor-core count and the at-most-$4n^2$-to-one decoder in
[all-prime tensor-rank readout](ALL_PRIME_TENSOR_RANK_READOUT.md)
give a common-prime count while the original lattice, metric, and
complete minimum shell stay fixed. No generic tensor is being
assumed to arise as a minimum on a constructed hard input.

## A fixed lattice and many short generating banks

Let $n\ge4$ be dyadic, $K=\mathbb Q(\zeta_{2n})$, and use

$$
 R=\mathbb Z[\zeta_{2n}],\qquad L=R,\qquad
 q\left(\sum_{i=0}^{n-1}x_i\zeta^i\right)=\sum_i x_i^2.       \tag{1}
$$

Multiplication by $\zeta$ is the original marked signed cyclic
isometry. The dual is the same coefficient lattice. The minimum is
$1$, and its complete minimum shell is

$$
                      \{\zeta^j:0\le j<2n\}.                \tag{2}
$$

All minima already lie in the single field line $K$. There is no
unresolved field-line selection on this input.

Let $\mathcal K_n$ be the set

$$
 \kappa=\sum_{i=0}^{n-2}\epsilon_i\zeta^i,\qquad
 \epsilon_i\in\{0,1\},\qquad \sum_i\epsilon_i=n/2.
                                                               \tag{3}
$$

Then

$$
 |\mathcal K_n|=\binom{n-1}{n/2},\qquad q(\kappa)=n/2.         \tag{4}
$$

Put $b_\kappa=1+\zeta\kappa$. The absent last coefficient in (3)
prevents a signed wrap into its constant coefficient. Thus $b_\kappa$
also has binary coefficients, with

$$
 q(b_\kappa)=n/2+1,\qquad b_\kappa-\zeta\kappa=1.             \tag{5}
$$

Both elements are primitive ordinary integer vectors. Each nonzero
field element has a rationally independent $n$-element rotation
frame. Equation (5) shows that the two orbit banks jointly generate
all of $R$.

For the convention of
[the original-frame adapter](ORIGINAL_FRAME_POWER_READOUT.md#input-and-the-original-frame),
use coefficient covectors corresponding to $\bar\kappa$ and
$\bar b_\kappa$. Their field-linear readings are

$$
             A_\kappa(x)=\kappa x,\qquad
             A_{b_\kappa}(x)=b_\kappa x.                    \tag{6}
$$

Conjugation is an integral signed permutation preserving the metric.
The conjugated banks generate the full dual because
$\bar b_\kappa-\zeta^{-1}\bar\kappa=1$.

Each independent frame is a legal output under the published
approximate independent-vector guarantee. All successive normalized
determinants of (1) equal $1$, while

$$
 \sqrt{n/2+1}\le\sqrt n
       <\Phi_n=\frac{(\sqrt n+7)^2}{2\pi}.                  \tag{7}
$$

The formal source interface defines SpansFully as a list of the
full ordinary length that is real-linearly independent, not an
integral basis. See the list definition and Theorem B(b) in
[PartTwo.lean](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean).
Each bank separately satisfies that output condition. Joint integral
generation is the extra property (5), not an unstated source promise.

## A common prime and a uniform fiber bound

At cap $B=1$, use the same valid integer width for every bank,

$$
                 U=\left\lceil\sqrt{n/2+1}\right\rceil.      \tag{8}
$$

The row norms, hence this chosen width, do not depend on $\kappa$.
Choose once a prime

$$
       p\equiv3\pmod8,\qquad p>(nU)^2,\qquad p=n^{O(1)},     \tag{9}
$$

using the supplier in
[the modular power decoder](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md).
Its fixed polynomial exponent is independent of the tensor schedule.
The prime is not chosen after inspecting a particular $\kappa$.

Every nonzero $\kappa$, $b_\kappa$, and their root rotations is a
unit in both factors of

$$
 R/pR\cong\mathbb F_{p^{n/2}}\times\mathbb F_{p^{n/2}}.       \tag{10}
$$

Indeed their coefficient magnitudes are at most $U$, so
$|N_{K/\mathbb Q}(y)|\le(nU)^n<p^{n/2}$. Divisibility by either
prime above $p$ would contradict this bound. The two-primary subgroup
in each factor has order $2n$. For every $h\ge0$, therefore,

$$
                         u\longmapsto u^{2^h}              \tag{11}
$$

on the product of unit groups has fibers of size at most $4n^2$.
This includes $h=0$ and enormous implicitly written powers.
Inversion and multiplication by a fixed unit preserve this bound.

Reduction of (3) modulo $p$ is injective. Both
$\kappa\mapsto\kappa$ and $\kappa\mapsto1+\zeta\kappa$ are
injective modulo $p$, the latter because $\zeta$ is a unit. Thus
the finite-field fiber estimate counts actual allowed frames.

## Both generating banks can miss every scheduled minimum

Fix an integer $a\ge1$, independent of $n$, and use the schedule
in the tensor readout note:

$$
 s=\lceil\log_2(2n)\rceil,\qquad b=s^a,\qquad H=2^{s^a},
 \qquad \ell=\log_2 n.                                    \tag{12}
$$

Try every $0\le h<H$, every permutation of the $\ell$ binary
bit positions of the coefficient index, and bond bound $b$.
There is only one coordinate pivot on this unary input.

For a fixed bit order the number of tensors over $\mathbb F_p$
with every unfolding rank at most $b$ is at most

$$
                            p^{2\ell b^2}.                 \tag{13}
$$

The standard tensor-train cores have at most $2\ell b^2$ scalar
entries. Counting all core assignments may overcount tensors, which
is harmless. There is no padding here, since $n$ is dyadic.

Fix one seed $c_\kappa\in\{\kappa,b_\kappa\}$, one minimum
$x=\zeta^j$, one $h$, and one bit order. The actual unary tag is

$$
                    Z=(c_\kappa\zeta^j)^{2^h}\bmod p.       \tag{14}
$$

By (11), (13), and injectivity in $\kappa$, at most
$4n^2p^{2\ell b^2}$ members of $\mathcal K_n$ have low rank in
this test. Union over both seeds, all $2n$ minima, and the schedule
gives

$$
 \#\{\kappa:\text{some scheduled test contains some minimum}\}
       \le16n^3H\,\ell!\,p^{2\ell b^2}.                    \tag{15}
$$

Its logarithm is $O_a((\log n)^{2a+2})$, since $p=n^{O(1)}$.
In contrast,

$$
                 \binom{n-1}{n/2}\ge\frac{2^{n-1}}{n}.      \tag{16}
$$

For every fixed $a$ and all sufficiently large dyadic $n$, (15)
is smaller than (16). Some $\kappa$ therefore has **no** scheduled
low-rank tag of **any** original minimum in **either** short
reading frame, although the two banks generate the whole dual.
For uniform $\kappa\in\mathcal K_n$, the fraction with even one
hit tends to zero, bounded by the ratio of (15) to (16).

This concerns the modular unfolding ranks themselves, not a failure
to find a particular core representation. It covers the entire
stated power and bit-order menu. It does not cover arbitrary
scalar-coordinate permutations, new input-derived masks, or new
linear combinations of the supplied bank.

## Primal normalization removes one dependence, not both

[Primal-frame tensor normalization](PRIMAL_FRAME_TENSOR_NORMALIZATION.md)
correctly removes the auxiliary dual-frame choice. For a unary
primal anchor $a_0$,

$$
                         \frac{A(x)}{A(a_0)}=\frac{x}{a_0}. \tag{17}
$$

It does not assert low tensor ranks for every short allowed anchor.

Use the identity dual frame on (1), and let the allowed primal
output be the rotation frame of $a_0=\kappa\in\mathcal K_n$.
Its known incumbent cap is $B=q(\kappa)=n/2$, and (7) verifies
its approximation guarantee. Equation (8) is still a valid common
width. The anchor is a unit in (10), so the minimum tags are

$$
                         (\zeta^j/\kappa)^{2^h}\bmod p.     \tag{18}
$$

For fixed $j,h$, (18) has at most $4n^2$ preimages per target.
The number of anchors with any scheduled minimum hit is consequently
at most

$$
                            8n^3H\,\ell!\,p^{2\ell b^2}.    \tag{19}
$$

Thus some allowed primal anchors make every minimum miss the
normalized schedule. The incumbent itself has relative coordinate
$1$, so its tag is always rank one: normalization retains this
known capped word without necessarily reaching a true minimum.
The same $\kappa$ can satisfy both this conclusion and the
two-dual-bank conclusion by adding (15) and (19). The resulting
factor $24n^3$ still leaves the exponential gap in (16).

Here the prime was chosen from a common valid bound on the displayed
coefficients. The argument works with any other shared
dimension-polynomial prime satisfying the unit conditions.
It does not assert that an implementation selecting a
frame-dependent prime necessarily uses this common prime.

## Consequence and explicit repair

Shortness, ordinary independence, full dual generation, and
confinement to a single field line do not imply the scheduled
tensor-rank coverage. Quantifying over every output allowed by
the approximation guarantee cannot establish that implication.

Nothing here shows that the actual specified source preparation
returns these frames with appreciable probability. In particular,
this does not refute the input-by-input inverse-quasipolynomial
coverage probability proposed in the final schedule paragraph of
[all-prime tensor-rank readout](ALL_PRIME_TENSOR_RANK_READOUT.md).
That statement concerns an actual acquired distribution, and may
use additional input-derived corrections. An adversarial legal
output is a different quantifier. Nor does the count exclude a
phase-breaking choice of a different minimum chart.

The family is easy. Equation (5) recovers the actual word $1$ from
the two supplied seeds by one marked rotation and one subtraction.
Its conjugate supplies the corresponding dual correction. With
the identity reading frame, the true minimum $1$ has a rank-one
coefficient tensor in every dyadic power. The established unary
norm-one procedures, including
[dyadic norm completion](../../DYADIC_NORM_COMPLETION.md), also
settle this canonical input. These operations remain available.

The constructive requirement is to justify the chosen preparation
or correction using more than its short-frame output bounds,
while retaining common original-word and energy checks. This note
gives no lower bound on general tensor contraction, general exact
SVP, or another possible unconditional quasipolynomial algorithm.

## Review

The root and Socratic peer independently checked the derivation
before writing. Both subsequently completed full saved-text reviews and
passed them without corrections. The prior search
and this write used text inspection only. No mathematical source
was imported or executed, and no prior or frozen file was edited.

# Sparse-leaf products read the first shell with two states

On an explicitly acquired canonical instance of the radical interval grid,
a product of one-coordinate leaves constructs the exact first-shell
indicator, count and original witness with a two-state tensor and O(N)
arithmetic work. On the SAME grid, the complete span of functions supported
on at most s coordinates cannot supply a useful squared-amplitude filter
or the existing positive signed selector when s is polylogarithmic.

These are different representations: the successful product spans ALL
coordinates with interaction order N. The result supports sparse recursive
tensor products; it is not an obstruction to small tensor-train rank or SVP.
No experiment, candidate arithmetic, executable import, compilation,
checker or historical replay was run. Root and two reviewers checked the
derivation before this unsealed note. Root then completed full saved-text
review, including both constructions, constants, prior credit and scope:
PASS. The two reviewers' earlier approvals concern the derivation.

## Prior work and exact acquired input

[BITLIFT_SPECTRAL_WINDOWS.md](../../BITLIFT_SPECTRAL_WINDOWS.md) already gives
the signed energy test and greedy-basis minimum readout from an acquired
weighted automaton with additive energy.
[PACKED_GRAPH_STATE.md](../../PACKED_GRAPH_STATE.md) already contracts
polynomial moments and signed prefixes. The counter below is an explicit
constant-width instance of that automaton principle.

[SPARSE_ENERGY_SA_BOUND.md](SPARSE_ENERGY_SA_BOUND.md) already bounds active
physical digits using energy localizers, with degree at most 2B+4 in its
Boolean encoding. That numerical-energy theorem concerns a different
interface from an unconditioned product-measure filter.
[FIRST_SHELL_SIGN_TENSORS.md](../../FIRST_SHELL_SIGN_TENSORS.md) separately
distinguishes low final tensor rank from costly scalar-syndrome
intermediates on a supplied sign support. Neither is the ternary kernel
calculation below.

Take dyadic N>=2, L=Z^N, G=I and its canonical signed cyclic action J.
Thus J^N=-I and the module rank is one. From the input acquire D=I and
incumbent e_0 of energy B=1. These satisfy the global frame acceptance
conditions. No claim about a particular B(b) implementation's output
is needed.

The exact row widths are one. Put f(T)=binom(T+1,3) and choose u>=1 with
N<12^(2u). The orbit sum

    F(y)=sum_i f(y_i)^(2u)

is J-invariant, integer-valued and strictly below one on the real unit
ball. Its real zero set is Q={-1,0,1}^N. The independent equations
f(y_i)=0 define a split radical ideal. This instantiates the
[adaptive interval construction](ADAPTIVE_INTERVAL_FRAME_DEGREE.md) and
[exact grid interface](GRID_IMAGE_AND_MOMENT_CONTRACTION.md), with tight
width one rather than the loose uniform width 121N^4.

On Q, membership is already exact, F is identically zero, and

    E(y)=sum_i y_i^2.

The first nonzero shell S_1 consists of the 2N vectors +/-e_i.
There are no foreign points or difficult integer fibers in this example.
Knowing the cap does not mean that unfiltered moments already contract
its indicator.

## Positive construction: two states and full-support products

Work modulo z^2 and form

    A_y(z)=product_i [(1-y_i^2)+z*y_i^2],
    H(y)=[z] A_y(z).

On Q each factor is 1 at a zero coordinate and z at a nonzero one.
Therefore H is exactly the indicator of E=1. Starting with (c_0,c_1)=(1,0),
update at each coordinate using a_i=1-y_i^2, b_i=y_i^2:

    c_0'=a_i c_0,
    c_1'=a_i c_1+b_i c_0.

The final c_1 is H. Its explicitly acquired train has bond at most two,
O(N) gates, constant-height rational coefficients and one-coordinate
leaves. Its total polynomial degree is 2N, without monomial expansion.
The local sums of a_i and b_i over {-1,0,1} are 1 and 2, so contracting
the train gives exactly 2N. Coordinate pins replace a local sum by an
actual matrix; prefix/suffix contractions and a positive-prefix walk
return an original word of energy one. Listing +/-e_i is another direct
readout on this recognized family.

The interaction order is N: in t_i=y_i^2, the coefficient of product_i t_i
in H is N*(-1)^(N-1). Centering each t_i by its mean 2/3 preserves that
nonzero highest interaction. Constant bond does not imply bounded support.

The same counter works on larger product integer intervals using local
cardinal polynomials for 0 and {-1,1}. On {-m,...,m}, one may use

    a(T)=product_(j=1..m)(1-T^2/j^2),
    b(T)=T^2 product_(j=2..m)(j^2-T^2)/(j^2-1).

Their numerical degree and coefficient heights are charged; polynomial m
gives polynomial construction and contraction. This product-grid identity
does not discard a proper joint image or a different original metric.

## Complete small-support spans have an exact evaluation bound

Let H_s be the R- or C-linear span of ALL functions depending on at most
s coordinates of Q at a time, with arbitrary coefficients and arbitrary
local numerical degree. Put

    K_s=sum_(j=0..s) binom(N,j)2^j,    0<=s<=N.

For uniform measure on a three-point coordinate, the full function-space
evaluation kernel has diagonal three. Its constant part contributes one;
the full nonconstant part therefore contributes two at every point.
Tensoring orthonormal bases and retaining supports of size at most s gives
constant kernel diagonal K_s. Cauchy--Schwarz proves, for every h in H_s,

    |h(y)|^2 <= K_s T/3^N,    T=sum_(z in Q)|h(z)|^2.       (1)

If h is nonzero and K_s<3^N, zero exclusion and (1) imply

    sum_(E=1)|h|^2 / sum_(Q without 0)|h|^2
       <= 2N K_s/(3^N-K_s).                              (2)

For s=o(N), log K_s=O(s log(2+N/s))=o(N). Thus (2) is exp(-Omega(N)),
including for polylogarithmic s. Summing (2) also handles any number of
squared H_s amplitudes. High local degree on a fixed small subset is
already allowed. A dense ridge can depend on every coordinate and need
not belong to H_s.

## The positive signed selector requires linear order on this grid

At candidate energy one its score is

    J_1(h)=sum_(Q without 0)[1-(E-1)^2]|h|^2.

Let L_j be the squared mass on E=j, including L_0. Weights are one at
E=1, zero at E=2, and at most -3 at E>=3. Consequently

    J_1(h) <= -3T+3L_0+4L_1+3L_2
           <= [(6N^2+2N+3)K_s/3^N-3]T.                   (3)

The last step uses layer sizes 1, 2N and 4*binom(N,2), respectively,
and (1). For s=o(N) the bracket is negative for large N, so this
strict positive-score selector needs s=Omega(N). In particular s<=N/4
fails for sufficiently large N. Sums of squared amplitudes also obey (3).

Because F=0 on Q, every polynomial h(F,E) of total moment order t
reduces to h(0,E), which lies in H_t. A product of t functions supported
on at most p coordinates lies in H_(pt), as do arbitrary sums of these
products. These are the low-order and bounded-union interfaces ruled out.
The successful two-state product has N leaves and lies outside that span;
it has first-shell mass one and J_1(H)=2N.

This order bound does NOT defeat the older packed-graph moment supplier:
[PACKED_GRAPH_STATE.md](../../PACKED_GRAPH_STATE.md) has cost polynomial in
NUMERICAL requested order, so order Theta(N) is affordable there. The
bound diagnoses the polylog-order regime of the generic N^O(t) grid
contraction and bounded-union support search. It is not a lower bound
against every polynomial-moment algorithm.

## The missing operation is input-only acquisition of acceptance

A low-width train for the residual F does not supply one of comparable
width for the acceptance predicate F=0. In the general dual chart retain
the actual image Lambda_D=D Z^N and energy H=D^-T G D^-1. An acceptance
a(y) adequate for SVP must satisfy:

1. Every a(y)!=0 lifts to an original nonzero word in the protected domain.
2. At least one original minimum is accepted.

Exact membership is sufficient but stronger than needed. Accepting only
the independent root grid does not enforce the actual image; testing
membership after a minimization cannot justify discarded valid candidates.

For additive energy, acquired affordable weighted-automaton cores and
local transition access permit the existing
[greedy-basis readout](../../BITLIFT_SPECTRAL_WINDOWS.md): retain
minimum-cost independent prefix row states. A discarded state is a
linear combination of no-costlier ones, so an accepting common suffix
accepts some retained state. This uses nonzero acceptance, not positivity
of all coefficients. Bit heights, local digit access and failed acquisition
work remain charged.

Dense H is not automatically additive in these coordinates. A valid
extension must acquire a compatible energy decomposition/cost state, or
use the [coefficient graph reduction](../../DYADIC_GRAPH_LIFT.md) with
its exact original membership and lift. The
[short-frame gluing compiler](SHORT_FULL_DUAL_FRAME_GLUING.md) already
tests one sufficient joint image-and-energy decomposition.

Existence of a narrow acceptance is insufficient: the point mass at an
already known minimum has bond one. The missing theorem must bound
INPUT-ONLY acquisition from explicit priced operations, or all intermediate
sizes of a specified canonical contraction, together with sound energy
readout. The positive counter above meets this standard on its easy
family: its cores come directly from the input, not an unknown optimum.

The comparison leaves full-support products of sparse leaves, joint
arithmetic correction, conditioning and original-fiber methods available.
It separates their acquisition problem from the already affordable
construction of a residual and its low-order unfiltered moments.

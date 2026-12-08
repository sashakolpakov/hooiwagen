# Audited extension to A >= 3|B|

This supplement records an independently checked extension of
`UNKNOWN_HEIGHT_TRINOMIAL_TOWER.md`. It is a research audit, not a release
change. The proof was checked before the four extension replays. The frozen
protocol and results in this directory separately record those experiments.

## Statement and scope

Take the same marked rank-one input, unknown tower model, arbitrary fractional
base ideal and positive base metric as in that note. At every outer level let
the primitive filter be

    f = A + B (zeta^a + zeta^(-a)),

where a is odd, B is nonzero, A is positive, and A >= 3|B|. Only the Gram and
scalar action are supplied; coefficients, windings and chart are unknown.
There is a deterministic classical complete-shortest-shell algorithm in

    2^{O(d)} poly(n, input bit length),

where d bounds the base degree. Degrees through eight may be absorbed into
the base. Thus d = O(log n) gives polynomial time and d = O(log^2 n) gives
quasipolynomial time. Coefficient heights are charged in bits.

This is still a structural tower theorem, not a solver for arbitrary marked
rank-one metrics or general fixed-rank modules.

## Rational reconstruction still has its original height bound

Use the value-ideal quotient, its integral numerator P and its real contraction
from the original proof. On a true level of degree m >= 16,

    P = (f) p^(-e),    e in {0,2},
    D = positive generator of P intersect Z = N_real(f)/2^(e/2).

The quotient is cyclic because B is invertible in it and theta_a = -A/B.
These facts use coprimality and are unchanged by the new dominance bound.

Opposite conjugates pair A+B theta with A-B theta. Since |theta| < 2,

    GM(f) >= (sqrt(5)/3) A > A/2.

Consequently the same H = floor(2(2D)^(2/m)) bounds A and |B|. Even A=3
at m=16 gives D >= 625/2, hence D >= 313. For this range,

    2 H^2 <= 8 (2D)^(1/4) < D.

The continued-fraction reconstruction and final exact ideal checks therefore
remain valid without scanning coefficient heights.

## Uniqueness across windings, already in degree sixteen

For t=B/A, choose real s with

    t = s/(1+s^2),    q=|s| <= q0=(3-sqrt(5))/2.

After a Galois reindexing the filter is

    f = A/(1+q^2) |1+s zeta|^2.

For the m roots z^m=-1, the finite Poisson identity is

    av[z^j / |1+s z|^2]
      = [(-s)^j - (-s)^(m-j)] / [(1-q^2)(1+q^m)]

for 0 <= j < m. The j=0 term is at most 1/(1-q^2).
For 1 <= j < m the numerator has absolute value at most q; this applies
in particular to every odd winding. Also

    GM(f) = A/(1+q^2) (1+q^m)^(2/m).

If two filters pass the same ideal test, orient their quotient gamma=f'/f
to be integral. Its norm is 1 or 4 and all embeddings are positive.
Combining the preceding identities, with q' for the second filter, gives

    av(gamma)
      <= 4^(1/m) (1+q0^m)^(2/m)
         (1+3q0^2)/(1-q0^2)
      <= 1.835631619 < 2,   m >= 16.

No floating-point assertion is needed for the strict inequality: q0^2<73/500,
4^(1/m)<11/10 and (1+q0^m)^(2/m)<1000001/1000000 bound the expression by
719*11*1000001/(427*10*1000000), which is less than 2.

The normalized trace of an algebraic integer in this dyadic power basis is
its integer constant coefficient. Thus av(gamma)=1. AM-GM and N(gamma)>=1
force gamma=1. There is at most one distinct passing filter at each level.
The original polynomial-bit ideal bounds and deterministic prescribed-generator
base recovery are therefore unchanged.

## Mixed boundary ties are fully enumerable

Write a=2h+1, Y=zeta^2 and a word as x=u+zeta v in the two child blocks.
The two child isometries U=Y^(h+1) and V=Y^(-h) are distinct. Let q denote
the child squared metric, mu its minimum and epsilon=sign(B). Then

    q_f(x) = (A-2|B|)(q(u)+q(v))
             + |B|[q(u+epsilon Uv)+q(u+epsilon Vv)].

If both blocks are nonzero, q(u)+q(v)>=2mu. At least one bracketed word
is nonzero, because (U-V)v cannot vanish. Hence

    q_f(x) >= (2A-3|B|)mu >= A mu.

Pure child minima have energy A mu. For A>3|B| they are the entire shell.
At equality, a mixed minimum must have q(u)=q(v)=mu and either

    u = -epsilon Uv   or   u = -epsilon Vv.

For every child minimum test these two partners in the exact physical metric.
Together with the two pure positions this yields at most four outputs per
child minimum. Over log2(n/d) levels the overhead is at most (n/d)^2.
The base Voronoi algorithm and the original descent supply the claimed bound.

The boundary cannot be ignored. Take the degree-eight child ideal
(1-Y)O_8 with coefficient metric, whose minimum is 2. At degree sixteen,
the filter 3+X+X^(-1) has minimum 6 and 256 signed minimizers: 112 in each
pure position and 32 mixed. The mixed word (X-1)(1+X^2) has energy
4A-6B for a general positive B. It ties the pure value 2A at A=3B and
beats it for 2B<A<3B. This limits the pure-block rule, not all algorithms
below that threshold.

## Evidence and prior work

The four frozen recognition cases in this directory all recovered the correct
field element, including a negative coefficient and two cases with 128-bit B
and A=3B+1. They used 48 winding trials, eight bounded rational lifts and four
final acceptances. These are coefficient-recognition tests, not executions of
the general prescribed-generator algorithm.

The boundary shell above was independently replicated by direct physical
enumeration and PARI. The complete signed sets agreed.

The earlier quantum near-isometry argument already covered the A>=4|B|
metric family at arbitrary height. The fixed-(4,1) tower and the hidden-band
method also supply important prior ingredients. The present contributions are
the height-independent classical coefficient recovery along an unknown tower,
uniqueness preventing branch accumulation, and this weaker dominance condition
with complete treatment of its mixed ties. The remaining prescribed-generator
and base-enumeration steps are reused, not claimed as new.

For the constant (3,1) tower the normalized minimum grows, up to fixed
base-dependent factors, with exponent

    log2(6/(3+sqrt(5))) = 0.19647867346...

in n/d. This is an unbounded normalized-minimum family, not a uniform
worst-case guarantee at that determinant ratio.

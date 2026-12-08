# Cheap half-word completion does not give local descent

Let `n=2L>=4` be dyadic, `t>=2`, `Q=t^n+1`, and `g=(1,t,...,t^(L-1))`, with `S=||g||^2=(Q-2)/(t^2-1)`. Consider the ordinary two-track coefficient lattice

\[
 \Lambda=\{(x,y):a x(t)+b y(t)=0\pmod Q\},
 \quad \gcd(a,b)=1,\quad \gamma Q\le M=a^2+b^2\le Q,
\]

for fixed `0<gamma<=1`. A supplied primitive row makes the check surjective by Bézout, even when neither entry is a unit modulo \(Q\). If the input is normalized as \(x(t)+h y(t)=0\bmod Q\), one can seek an equivalent row with \(b\equiv ha\bmod Q\) by planar Gauss reduction at a fixed relative track rotation. For such a primitive row \(a\) is invertible modulo \(Q\). If a primitive row of squared length \(M<Q\) exists, every shortest vector of the determinant-\(Q\) row lattice is that row up to sign. At \(M=Q\), any independent vector of no greater length must be perpendicular with the same length by the area bound, so it too is primitive. Include equality in this acquisition test and verify the balanced interval on the returned row. [Planar row acquisition](../../../HOMOGENEOUS_INTEGER_CYCLE.md)

## Exact completion with a supplied complementary half

Fix the last `L` digits of both tracks. Through a total norm cap `B`, the missing halves must satisfy one known congruence `a<g,x_low>+b<g,y_low>=c_0 mod Q`. Every affordable lift has

\[
 |a\langle g,x_{\rm low}\rangle+b\langle g,y_{\rm low}\rangle|
       \le\sqrt{MSB}.
\]

There are at most `1+2 sqrt(MSB)/Q` integer right-hand sides in this interval with the required residue. For each one the [balanced block algorithm](BALANCED_BLOCK_PRICING.md) finds the best missing halves, with all targets zero, in `O_gamma(n^(3/2))` arithmetic work on polynomial-bit operands. Add the fixed-half cost and compare with `B`. Thus exact completion takes

\[
 O_\gamma\bigl(n^{3/2}(1+\sqrt B/t)\bigr)
\]

arithmetic operations, up to uniform constant factors for `t>=2`. The chosen half can be moved by a simultaneous signed rotation of both streams. Erasure decoding receives the complementary coefficients as input.

If the entire complementary half is zero and a nonzero completion is required, only the literal zero right-hand side needs extra care. Its two integral totals are \(k(b,-a)\). At \(k=0\) the cheapest nonzero physical pair costs \(t^2+1\) by the equality-kernel argument below. For \(k\ne0\), keep every integer with \(k^2 M/S\le t^2+1\) and price both prescribed scalar totals. There are \(O_\gamma(1)\) such \(k\), since \((t^2+1)S/M\le(t^2+1)/[\gamma(t^2-1)]\). Every pair at a nonzero total is nonzero. Comparing with the cap gives the cheapest eligible nonzero completion or certifies its absence, at the same running time.

## A gap for every half-supported difference

The planar lattice of integer totals `v=(<g,x>,<g,y>)` satisfying `a v_1+b v_2=0 mod Q` has determinant `Q` and contains the primitive vector `(b,-a)` of squared length `M`. Any independent vector has length at least `Q/sqrt(M)>=sqrt(M)`, by the determinant bound. A collinear integer vector is an integer multiple of the primitive vector. Its squared minimum is therefore `M`.

For a nonzero feasible word supported in the chosen half of both tracks, nonzero totals imply squared digit energy at least `M/S`. If both totals are zero, a nonzero stream lies in the scalar equality kernel. Its first nonzero digit is divisible by `t`, and another nonzero digit is needed to cancel it. This costs at least `t^2+1`, attained by `t-X`. Consequently every such word has squared norm at least

\[
 \Delta=\min(t^2+1,M/S)>\gamma(t^2-1).
\]

Let `B_0=2n(t+1)`. A box-pigeonhole argument ensures `mu(Lambda)<=B_0`: the `(floor(sqrt(t))+1)^(2n)>Q` digit words collide under the one check, and their nonzero difference has energy at most `2nt`.

If `gamma(t-1)>8n`, then `Delta>4B_0`. Two words in the `B_0` ball agreeing on the complementary half would have a nonzero half-supported difference of squared norm at most `4B_0`, a contradiction. **Every complementary half has at most one completion in the entire guaranteed-minimum-containing ball.** In this range the exact half completion above is polynomial-time, but changing one half while keeping the other fixed cannot improve any already feasible low-energy word. This holds at every common cyclic placement of the half windows.

## The obstruction can occur on an easy instance

Take `h=t^(n/2)-1`, row `(a,b)=(1,h)`, and `n>=8`. Then `Q/4<=M<Q`. At `t` sufficiently large compared with `n`, the gap applies. The vector `v=(1-X^(n/2),1)` is feasible of squared norm three. For a word wholly in the second stream the effective modulus is \(Q/\gcd(h,Q)\), with \(\gcd(h,Q)=\gcd(t^L-1,2)\). The base \(t\) has order \(2n\) modulo this effective modulus as well as modulo \(Q\). Both moduli exceed two, \(t^n\equiv-1\) there, and \(n\) is dyadic. No nonzero word of energy one or two in a single stream can therefore pass the check. A mixed norm-two word would require \(h\equiv\pm t^j\bmod Q\), \(0\le j<n\). The positive numbers \(h\) and \(t^j\) are distinct since \(h>1\) is coprime to \(t\). Also \(h+t^j<Q\). Thus `mu=3`.

The word \((1+X+X^2)v\) has squared norm nine because the length-three supports offset by \(L\ge4\) are disjoint. Its second track is a global cyclotomic unit: \(1+X+X^2=(1-X^3)/(1-X)\), and the numerator is a Galois conjugate of the denominator. Thus its two entries generate the unit ideal, and its second track is a unit at \(1-X\). This nonminimum word is fixed by every feasible single half-window improvement inside the \(B_0\) ball. Multiplying by the inverse cyclotomic unit reaches the explicit minimum, illustrating the scope of the local obstruction.

On this family, one extra site in the window suffices to remove the obstruction. The minimum vector \(v\) is supported on the common interval \([0,L]\) of length \(L+1\). Thus zero and \(v\) already agree outside that interval. Starting from the norm-nine word, subtract \(X^2v\) and then \(Xv\). Each move changes only \(L+1\) consecutive sites in the two streams, and the successive squared norms are \(9,6,3\). For these examples the half-window uniqueness guarantee is sharp in its window length.

This is why an exact inner solver does not supply a convergence argument for a block-descent method. The remaining target is an input-generated choice of both halves, or another arithmetic operation that can move between these isolated completions while preserving a bounded total search cost.

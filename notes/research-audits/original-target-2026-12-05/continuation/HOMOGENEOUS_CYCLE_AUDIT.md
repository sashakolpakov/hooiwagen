# Independent check of the homogeneous integer cycle

The [cycle reduction](../../../HOMOGENEOUS_INTEGER_CYCLE.md) passes the mathematical check below. It is an unconditional simplification of the full marked fixed-rank problem: the degree stays unchanged, the local rule is identical at every site, and prime selection disappears. It does not yet give a fast optimizer. The governing target and bit-complexity requirement remain in [TARGET_AND_NEXT_STEP.md](TARGET_AND_NEXT_STEP.md).

## Why the composite replacement is sufficient

Let the existing coefficient-module and rounded-graph reductions supply a denominator `d`, a bound `V` on the coefficient norm of the packed integral residual, and a feasible cutoff. Choose an integer `t` divisible by `d`, at least four and larger than `V`, and put `Q=t^n+1`. Evaluation at `t` gives

\[
 R/(t-\zeta)R\simeq\mathbb Z/Q\mathbb Z.
\]

Every nonzero residual in this principal ideal has absolute field norm at least `Q`, since it is `(t-zeta)` times an algebraic integer. Its coefficient bound gives absolute norm at most `V^n<Q`. It must vanish. The old separated-digit argument then makes every component residual zero. Finally `gcd(Q,d)=1` suffices to deduce integrality of the original rational check from integrality after multiplication by both `Q` and `d`. Neither primality nor a field quotient was needed for these steps.

The target still has one unit coefficient in its check, so its index is exactly `Q`, even when `Q` is composite. All parameters and the basis have polynomial bit size. Full-ball transport at the stated cutoff, the ordering of original integer energy grades, and the decoding map are inherited from the earlier proof. An arbitrary small perturbation of a metric would not give these guarantees; this one uses explicit separation bounds.

Choose separated integer lifts of the track weights, with first weight one. Summing the tracks produces a bijection on the whole affordable ball, including multiplicities, with the weighted ball in `(t-zeta)R`. This is the stronger separation needed for the [orbit-bit formulation](../../../ONE_PLACE_ORBIT_PARITY.md). For each native coefficient, minimizing its lifts is a fixed-dimensional CVP, so this local step has polynomial bit cost at fixed track count. Division by `t-zeta` is a unique rational linear operation and is integral on that ideal. Writing the quotient as `u` yields exactly

\[
 F(u)=\sum_{j=0}^{n-1}\phi_w(tu_j-u_{j-1}),
 \qquad u_{-1}=-u_{n-1}.
\]

The negative seam is necessary. Replacing it by an ordinary periodic boundary changes the ideal and can change the answer.

## What the existing optimizers do not yet price

For two tracks, with `w=(1,h)` and `M=1+h^2`,

\[
 F(u)=\min_{y\in\mathbb Z^n}
       \bigl(\|(t-J)u-hy\|^2+\|y\|^2\bigr),
 \qquad
 \|u\|\le\frac{\sqrt{MB}}{t-1}\quad(F(u)\le B).
\]

The norm inequality follows from the smallest singular value of `t-J`, which is at least `t-1`, and the pointwise lower bound `phi_h(v)>=v^2/M`. The bound on the integer states can be enormous. It is a finite bound, not a quasipolynomial count.

There is nevertheless a useful, fully priced parameter range. The peer subsequently proved a state bound `O_s(1+M/t)` for the zero-target optimum from an explicit incumbent, and a matching window around the real center for arbitrary-target CVP with a primitive two-coordinate row. The latter does not rely on convexity of the local integer cost. Its excess over the real projected quadratic is between zero and `M/4` per site. A move by `s=ceil(M/(t+1))` in one integer coordinate changes only two such errors. Writing `G=(tI-J)^T(tI-J)` and `r` for displacement from the exact real center gives

\[
 |(Gr)_i|\le s(t^2+1)/2+M^2/(4s).
\]

At a coordinate of largest absolute displacement the left side is at least `(t-1)^2 ||r||_infinity`. This proves the stated window. The CVP argument compares both signs of each move; for nonzero SVP a move landing at zero is inadmissible, so the separate incumbent bound or an explicit exception argument is necessary. Literal state enumeration within the resulting window has a paid cost. The balanced case `M` comparable to `Q=t^n+1` still has an enormous window. See the evolving [cycle proof](../../../HOMOGENEOUS_INTEGER_CYCLE.md) for its precise scope and primitive-row acquisition.

The [power-gadget decoder](https://github.com/sashakolpakov/hooiwagen/blob/fd21bd4d8becc184331d0fffb01c8f15d99cb305/manuscripts/power-gadgets/main.tex) does not directly solve this two-track problem. Its tensor theorem puts the entire digit vector in one residue class modulo `qD`. Here only the combination of the two track residues is constrained. If `D(r)` is the ordinary squared distance of the scalar gadget coset with residue `r` modulo `Q`, the unqualified two-track value still requires minimizing `D(r)+D(-hr)` over residues, with the zero word treated separately. Efficient evaluation at one residue does not price that minimization.

Nor is the literal transition a convex Monge array in its integer states. At `t=3,h=10`, rows `a=2,3` and columns `b=2,3` of `phi_h(tb-a)` have diagonal sum `phi_h(4)+phi_h(6)=33` and crossed sum `phi_h(7)+phi_h(3)=19`. Thus the usual Monge inequality fails. This excludes a direct appeal to the convex distance transform on these states; arithmetic reparametrization remains possible.

Known quasipolynomial algorithms for parametric shortest paths could help only after constructing a small state graph with the required polynomial edge functions. They do not make an exponentially large integer-state graph small. In particular, centers that change by floor functions must be represented and charged. [Chakraborty, Fischer, Lachish and Yuster, STACS 2010](https://doi.org/10.4230/LIPIcs.STACS.2010.2452).

There is also a precise limitation on preserving the entire formal transfer matrix. Put `K[a,b]=Z^phi_w(tb-a)`. Select columns `b=0,...,L-1` and rows `a=tb` within the chosen state window. The constant coefficient of this submatrix is the identity because the local price is zero exactly at zero. Its determinant has constant coefficient one. Thus it has rank `L` over the rational-function field, and is invertible even over a truncated power-series ring. A linear factorization preserving all of these boundary values needs at least `L` intermediate coordinates. This does **not** lower-bound the work for the single scalar return or minimum requested by the reduction.

For a warning against interpreting large labels as hardness, set `h=t^n`. The two-track congruence is `x-y=0` modulo `Q`. Its minimum is two, with `x=y` a signed coordinate unit. The corresponding minimizing cycles are signed rotations of

\[
 (t^{n-1},t^{n-2},\ldots,1),
 \qquad (t-\zeta)\sum_jt^{n-1-j}\zeta^j=Q.
\]

All cycle coordinates are occupied and the largest label is huge, but the complete answer has this immediate formula. For `t>=2,n>=2`, the signed residues of distinct coordinate columns are distinct up to the two matching tracks, so there is no norm-one word and these are exactly the norm-two words. A useful obstruction must concern an algorithm or representation, not just coordinate magnitudes.

## Exact checks

The peer's [GP replay](../../../../code/experiments/homogeneous_integer_cycle.gp) was run independently and all five cases passed. Two comparisons exhaust complete source and target balls: rank one at degree four with a 98-bit composite modulus, and rank two at degree two with a 112-bit composite modulus. They contain respectively 25 and nine words including zero. The largest encountered cycle states have 73 and 67 bits. Both source minima are five, recovered from the ordered target grades.

Three direct small-state cycle comparisons agree with independent physical Gram enumeration, including local ties. With `(n,t,h)=(2,3,1)` the correct minimum is six while the unsigned seam gives four; with `(4,3,10)` the values are three and two. These are finite classical checks. They validate the reduction and expose implementation mistakes; they do not provide a fast algorithm for the large-state instances.

The next proof obligation is to optimize the homogeneous cycle, or compute its needed orbit bit, with a bound polynomial in `log(t)`, the local weight bit lengths and the binary cutoff, and quasipolynomial in `n`. No extra spectral, metric or small-modulus hypothesis is allowed for that claim.

The subsequent [support audit](HOMOGENEOUS_CYCLE_SUPPORT.md) sharpens this distinction on a centered-weight family: the exact oriented physical-word predicate has exponential boundary rank, but its requested scalar orbit count is computable in polynomial time by identifying the ball with an ordinary cubic ball. Thus the full-predicate contraction obstruction does not justify abandoning scalar arithmetic. That note also gives a precise counterexample to reducing carries modulo a small arbitrary period while preserving the full physical ball.

In fact the scalar in that family has a direct formula. Write the ordinary one-dimensional theta series as `theta=1+2A`, with `A(Z)=sum_{j>=1} Z^(j*j)`. For dyadic `n>=2`,

\[
 \frac{\theta^n-1}{2n}\equiv A+A^2\pmod2.
\]

For the term of degree `l` in the binomial expansion, the 2-adic valuation of its integer prefactor is `l-1-v_2(l)`, because `v_2(binomial(n,l))=log_2(n)-v_2(l)`. It is zero only for `l=1,2`. Consequently the parity of the number of signed scalar orbits in a cubic ball of squared radius `B` is

\[
 \left(\lfloor\sqrt B\rfloor+
       \lfloor\sqrt{\lfloor B/2\rfloor}\rfloor\right)\bmod2.
\]

On the support audit's cycle family and throughout its proved range, substitute `B=floor(cycle_cap/2)`. Only integer square roots are required. This elementary theta congruence demonstrates how much cheaper a scalar answer can be than a full feasible-word representation. The general position-dependent native product is not the same ordinary power, so the formula does not extend merely by ignoring its syndrome labels.

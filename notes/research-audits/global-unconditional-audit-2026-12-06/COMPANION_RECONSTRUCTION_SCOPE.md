# Principal reconstruction and an exact certificate for arbitrary saturated lines

This note audits the public reconstruction and near-template certificate in
[companion graph optimization](../dyadic-single-row/COMPANION_GRAPH_OPTIMIZATION.md).
The stated certificate is sound. It does not cover nonprincipal source outputs
of the universal unary compiler. An implementation can instead combine the
existing [rational-line recovery theorem](../../DYADIC_GRAPH_RATIONAL_LINE.md)
with the general marked exact enumerator. That composition supports arbitrary
ideal classes, but its remaining unary optimization has no uniform
quasipolynomial bound.

## Why the inverse-row certificate cannot cover nonprincipal source outputs

Write `R=Z[X]/(X^n+1)` and `Gamma={ (x,y): y=Hx mod QR }`. In the companion
procedure, the public inverse gives an integral `g'` that is a unit at the prime
above two, and `f'=(1+2X)g'-4X`. Thus

\[
(g',f')=(g',4X)=R.
\]

If an integral pair lies on the field line of `(g',f')`, it is `t(g',f')` with
`t in R`: a Bezout combination of the two coordinates recovers `t`. Graph
membership imposes the scalar annihilator ideal

\[
J=(QR:Hg'-f')=\pi^vR,\qquad\pi=1-X.
\]

This ideal is principal because only the prime above two divides `Q`. Hence the
**saturated** line in the graph is `J(g',f')`, a free rank-one module. The
specified `B_v` is an explicit generator of `J`, and `(c,d')=B_v(g',f')` is a
basis of that saturated module, not merely a vector spanning a finite-index
submodule.

The earlier universal unary compiler embeds its coefficient ideal `I` as the
saturation of a field line containing every graph minimum. Its projection is
`x in R` with `Ux in R`, exactly the source coefficient ideal. The initial
coefficient reduction and this graph map multiply by field scalars or give
module isomorphisms, so the ordinary ideal class is preserved; this includes
nonprincipal source modules. See the unrestricted-input section of
[rational-line recovery](../../DYADIC_GRAPH_RATIONAL_LINE.md#unrestricted-inputs-and-a-generator-obstruction).

If the companion test `E=||c||²+||d'||²<Q` passed on such an output, every graph
word through `E` would lie on its reconstructed line. At least one global
minimum is through `E`, so the reconstructed line and the compiler's winning
line would share a nonzero word and must coincide as field lines. Their
saturations would then coincide too. A nonprincipal source class rules this
out. Therefore **the `E<Q` test necessarily fails on every such compiler
output from a nonprincipal source**, whenever the earlier inverse steps are
defined. This is a scope exclusion for this particular certificate, not a
hardness theorem for those inputs.

## The near-template estimate is valid

The coefficient one-norms in the stated test bound the operator norm of the
error in the pair of convolution operators by `|k|/sqrt(128)`. The reference
map `t -> k(t,(1+2X)t)` has squared norm

\[
k^2\bigl(2\|t\|^2+2\|(1+X)t\|^2\bigr)\ge2k^2\|t\|^2.
\]

Thus its relative length error is at most `1/16`. On integral `t`, the
reference energy is six on signed monomials and at least eight otherwise:
`(1+X)t` is nonzero and has even coefficient sum, so its squared norm is at
least two. The comparison `6(17/16)^2<8(15/16)^2` separates the full physical
shortest orbit. It crucially uses a free coefficient parameter `t in R`.
Substituting an arbitrary fractional ideal for that parameter does not
preserve this discrete shell argument.

## Class-agnostic saturation and metric transport

For **any** candidate slope `rho in K`, put `U=(H-rho)/Q`. Its exact saturated
line is parametrized by

\[
I=\{x\in R:Ux\in R\},\qquad x\longmapsto(x,\rho x).
\]

There is no principality requirement. For a rational coefficient multiplication
matrix `A=M_U`, the integer lattice is

\[
I=(\mathbb Z^n+A^T\mathbb Z^n)^\#.
\]

Consequently, let `W` be the column HNF of `[dI_n,dA^T]`, for a common
denominator `d`. Then `W/d` is a rational basis of the dual sum and
`P=d W^{-T}` is an integral basis of `I`. Verify all integrality and membership
identities exactly.
The physical basis and its Gram are

\[
B=\begin{pmatrix}P\\M_\rho P\end{pmatrix},\qquad
G_C=B^TB=P^T(I_n+M_\rho^TM_\rho)P.
\]

`B` is integral, even if `rho` is fractional. If `J` is the signed shift on
`R`, the marked action in the supplied basis is `J_C=P^{-1}JP`; it is integral
because `I` is an ideal. Check `BJ_C=diag(J,J)B`, `J_C^n=-I` and
`J_C^TG_CJ_C=G_C`. This gives precisely a rank-one marked instance for the
existing exact enumerator, including nonfree modules. In field notation its
metric is

\[
q_\rho(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}
 ((1+\rho\bar\rho)x\bar x).
\]

All these constructions have polynomial written-bit cost. They impose no
condition-number bound. Their validity does not imply that the subsequent
exact unary enumeration is inexpensive.

## Integer-only certificate for the global minimum

Suppose the unary solver **completes** and finds squared minimum `mu` on `C`,
with `Delta=det(G_C)>0`. The exact global-witness test is

\[
\boxed{\mu^n\Delta\le Q^{2n}.}
\]

For any graph word `w` outside the field line, its `n` scalar rotations are
independent and span a lattice `Rw` on a complementary field line. Since
`C + Rw` is a full-rank sublattice of `Gamma`, direct-sum covolume comparison
and Hadamard give

\[
Q^n\le\operatorname{covol}(C+Rw)
 \le\operatorname{covol}(C)\operatorname{covol}(Rw)
 \le\sqrt\Delta\,q(w)^{n/2}.
\]

Thus `q(w)^n Delta>=Q^(2n)`. The boxed test proves that the returned unary
minimum is a global shortest witness. **Strict inequality** proves that every
global minimizer lies on `C`, so a complete unary shell supplies the complete
graph shell. At equality, an outside line may tie; do not label the recovered
shell complete. Integer powers evaluate the test in polynomial bit time,
without numerical root comparisons.

This certificate works for any candidate `rho`, even when the hypotheses of
the public rational-reconstruction theorem are absent. Those hypotheses
ensure a useful line is proposed; they are not needed for the correctness of
a passing saturation-and-optimization certificate. A failed test or an inner
budget stop supplies no global optimality conclusion. An inner incumbent
alone does not exclude shorter words on its own line.

The determinant criterion and rational-line reduction are already proved in
the cited earlier note. The new practical step is composing their explicit
input interface with the general marked enumerator and checking the
nonprincipal case. This does not establish the missing quasipolynomial unary
optimizer. Also, graph compilers can split ties among original source
minimizers: a complete graph shell need not decode to the complete original
source shell.

## Independent certificate endpoint checks

[The separate checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/check_line_certificate.py) builds its own dual-HNF
saturation, Gram and transported action for 54 degree-two graph/candidate pairs
at moduli two, four and eight. Candidate slopes include wrong lines and
fractional coefficients. It compares every passing certificate against complete
physical residue enumeration, independently of the public-line implementation.
All checks passed: six certificates pass, two strictly and four at equality.
[Exact results](../../../code/research-audits/global-unconditional-audit-2026-12-06/line_certificate_checks.json).

The equality warning is concrete: at `Q=2,H=1,rho=1`, the line has squared
minimum two and Gram determinant four. Thus `mu^n Delta=16=Q^(2n)`. Its four
signed minima omit the four minima on the antidiagonal line of the same graph.
The witness is globally shortest; its line shell is not the full graph shell.

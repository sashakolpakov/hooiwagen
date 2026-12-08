# Deterministic compact corrections for orbit-norm certificates

The shared middle tensor block limits the proposed fixed-Gram norm
portfolio. It does not limit a polynomially equivalent Gram. Exact Gaussian
identities remove that restriction. A balanced AM–GM construction extends
the correction to every marked rank-one input, in deterministic polynomial
bit cost, using a compact proof over its known totally real field. An
explicit rational matrix-SOS descent retains products without expanding
square lists.

This is a constructive result about certificate acquisition and
verification. It recovers the existing determinant lower bound; it does not
improve that bound or solve unrestricted SVP. This is a mathematical design
record, not a new execution result. The root stopped the proposed norm-orbit
benchmark before execution. The root, critical peer and proof auditor
checked these constructions in discussion. The
[norm-kernel note](GLOBAL_NORM_TENSOR_KERNEL.md) supplies the input-derived
orbit polynomial, and the [compact Gram note](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md)
supplies the signed low-rank PSD test.

## Constant-size correction of the shared middle block

Take the Gaussian marking, `q=x²+y²`, and `P0=q`. The primitive coset is
`x+y` odd. Put `D=P0*t²`. At `t=1`, `D` is odd. For `Q=q+t²`, the inherited
degree-four dual norm is `1/3`, so the fixed-Gram weight ceiling is three.
In contrast,

\[
Q^4-16D^2=[(q-t^2)(q+t^2)]^2
 +[2xt(q-t^2)]^2+[2yt(q-t^2)]^2.                    \tag{1}
\]

This exact rational same-variable SOS permits weight sixteen and reaches
the known bound `q>=1`. Its square roots also have norm-circuit expressions.
For the public kernel shifts `2e_x,2e_y`,
`P_(2e_x)-P0-4t²=4xt`, and similarly for `y`. The three square roots are
`P0²-t⁴` and `(P_(2e_i)-P0-4t²)(P0-t²)/2`. Thus the correction uses products
and differences of the norm circuits themselves. It uses more Gram freedom
than a single rank-three null block.

One null block already gives a strict gain. Set `lambda=1/2` and use columns
`A=q², B=t⁴, C=qt²`. Their dual Gram is `K=diag(8/3,16,4/3)`. The null
relation is `AB-C²=0`. Set `Z_AB=Z_BA=-3/20`, `Z_CC=3/10`, other entries
zero, and subtract weight `w=21/20` on `C²`. The small PSD test is

\[
K^{-1}+Z-w e_Ce_C^T=
\begin{pmatrix}3/8&-3/20&0\\-3/20&1/16&0\\0&0&0\end{pmatrix}
\succeq0.                                           \tag{2}
\]

Its nonzero block has determinant `3/3200` (normalized determinant `1/25`).
Since `w>1=(1/2+lambda)^4`, this excludes `q<=1/2` on the primitive coset.
The fixed shared-block certificate optimized over `lambda` only reaches
`sqrt(3)/4<1/2`. This gain uses just a rational three-column correction.

The single `AB-C²` pencil is still weaker than (1). At `lambda=1`, its
general entries `Z_AB=z`, `Z_CC=-2z` must satisfy `z²<=3/8` and
`w<=3-2z`, so its exact maximum is `3+sqrt(3/2)`. Thus weight sixteen is
not attributed to this one pencil; it uses the broader Gram correction
displayed by the three square roots in (1).

## A translated-norm combination

For the public kernel shift `u=(1,1)`, put

\[
P_u=q+2t(x+y)+2t^2,\qquad
F=P_0(P_u-P_0-t^2)=qt[2(x+y)+t].
\]

At `t=1`, `F` is odd on the primitive coset. Its inherited dual norm for
`Q=q+t²` is three: its `t`-degree-one and two parts contribute `8/3` and
`1/3`. The fixed weight ceiling is therefore `1/3`. A distinct exact
correction permits `1/2`:

\[
\begin{aligned}
Q^4-\tfrac12F^2={}&[q(q-2t^2)]^2+(qt^2)^2
 +(2xt^3)^2+(2yt^3)^2+(t^4)^2\\
 &+[2qt(x-y)]^2+\tfrac12[qt(2(x+y)-t)]^2.             \tag{3}
\end{aligned}
\]

The proof auditor independently expanded (1) and (3) and checked their
normalizations and parity claims. These controls show genuine Gram
corrections on norm polynomials; they do not establish new hard-input
coverage.

## Constructive correction theorem

**Theorem.** Let the ring degree `n>=2` be dyadic. Given a positive integral
Gram `G` of dimension `n` and an integral marking `J` with `J^n=-I` and
`J^T G J=G`, put `q=x^T G x`, `d=det G`, and

\[
P_0(x)=\det[x,Jx,\ldots,J^{n-1}x].
\]

One can construct in deterministic polynomial bit time a weighted SOS
proof circuit over the known totally real cyclotomic field for

\[
q^n-dP_0^2.                                         \tag{4}
\]

In fact the construction first gives the stronger half-degree form
`q^(n/2)-beta*P0`, where the signed rational constant `beta` is acquired
from the orbit chart and satisfies `beta²=d` and `beta*P0>=0` pointwise.

For every supplied positive rational `lambda`, the same holds for

\[
(q+\lambda t^2)^{2n}
 -4^n\lambda^n d\,P_0^2t^{2n}.                      \tag{5}
\]

The proof has polynomial gate count and polynomial-bit rational-basis
constants. Degrees are `2n` and `4n`. There is also a polynomial-size rational
matrix-SOS proof using sum, Kronecker-product and constant-congruence gates,
with the same rational scalar output. A polynomial-size expanded square
list or scalar-only circuit in an unspecified proof language is not
asserted.

### Exact energy forms

The public orbit chart from the norm-kernel note gives
`q=av(alpha*y*bar(y))` in `K=Q(zeta_(2n))`, with `alpha` totally positive in
its real subfield `F` of degree `m=n/2`. For one embedding from each
conjugate pair put

\[
h_i=\sigma_i(\alpha)\sigma_i(y)\overline{\sigma_i(y)}.
\]

These quadratic forms over `F` are positive semidefinite at every real
embedding. They satisfy

\[
q=\frac1m\sum_i h_i,\qquad
dP_0^2=\left(\prod_i h_i\right)^2.                  \tag{6}
\]

The actual anchor index is retained; no principal-ideal assumption is made.
If `d0` is its signed determinant, then
`beta=Norm_F/Q(alpha)/d0` and `prod h_i=beta*P0`. Thus `beta` is explicitly
rational, `beta²=d`, and its sign is known; no square-root oracle is needed.
The marking, metric, orbit chart, field multiplication, conjugations, traces
and determinant constants have polynomial-size exact validation.

### Deterministic weighted field squares from a trace form

Let `b∈F` be totally positive, and let `e=(e_1,...,e_m)^T` be a rational
field basis. Define the rational positive definite matrix

\[
(T_b)_{ij}=\operatorname{Tr}_{F/\mathbb Q}(b^{-1}e_i e_j).
\]

Then

\[
b=e^T T_b^{-1}e.                                    \tag{7}
\]

If `E` is the matrix of basis embeddings, then
`T_b=E^T diag(sigma(b)^(-1))E`; evaluating (7) at any embedding gives
`sigma(b)`, with no factor of `m`. Rational LDL of `T_b^-1` gives
`b=sum_j d_j f_j²`, with positive rational `d_j` and `f_j∈F`. There are `m`
weighted field squares, with polynomial coefficient bit length. This is not
a four-square or integral-square assertion. No random search,
factorization, or prescribed-generator algorithm is used.

For example, for `F=Q(sqrt(2))`, basis `(1,sqrt(2))`, and `b=3+sqrt(2)`,
`T_b^-1=[[3/2,1/2],[1/2,3/4]]`; its basis quadratic is exactly `b`.
The root and proof auditor independently checked (7) and its normalization.

Since `K=F(i)`, every `sigma_i(y)` has real and imaginary linear forms over
`F`. Apply (7) to `alpha`, conjugate the resulting squares, and multiply by
the sum of the real/imaginary squares. Every `h_i` becomes a
positive-rational weighted SOS over `F`, in deterministic polynomial bit
cost. Exact positivity is checked by the rational LDL matrices. The
existing four-field-squares theorem can shorten these leaf lists but is not
needed here.

### Balanced dyadic AM–GM as a proof circuit

For a balanced subset of size `2s`, let `a,b` be its half-means and `U,V`
its half-products. Put `A=(a+b)/2`. The recursive identity is

\[
\begin{aligned}
A^{2s}-UV={}&\frac{(a-b)^2}{4}
 \sum_{j=0}^{s-1} A^{2(s-1-j)}(ab)^j\\
 &+b^s(a^s-U)+U(b^s-V).                              \tag{8}
\end{aligned}
\]

The one-leaf difference is zero. Every right-hand term is SOS using the
previous differences and energy leaves. SOS products remain product gates;
their square lists are not expanded. Positive doubling circuits implement
the geometric sums, and balanced means and products are shared. Gate count
is polynomial. This gives `q^m-prod h_i` as a weighted field SOS.
Multiplication by the SOS `q^m+prod h_i` and (6) prove (4). For `m=1`, the
AM–GM difference is simply zero.
The initial difference itself is the rational polynomial `q^m-beta*P0`,
of degree `n`, so the same matrix descent below also applies to it directly.

For `Q=q+lambda*t²`, use

\[
Q^{2n}-(4\lambda q t^2)^n
=(q-\lambda t^2)^2\sum_{j=0}^{n-1}
 Q^{2(n-1-j)}(4\lambda q t^2)^j
\]

and add `4^n*lambda^n*t^(2n)` times (4) to obtain (5). All multipliers
have explicit SOS derivations. Degree is at most `4n`. Rational linear
algebra bounds the field and Gram constant heights; powers have exponent
`O(n)`. Shared gates avoid expansion of multivariate coefficients. This
prices the written degree, field dimension, constants and proof gates.

Verification uses the rational matrix identities for (7), the known field
multiplication table, the validated orbit chart and local derivation rules
(8). It does not invoke a generic identity test on unrelated circuits.
Field-valued outputs can be converted to `m` rational-coordinate circuits
with polynomial gate overhead.

### Rational matrix-SOS descent retaining products

Tracing individual SOS leaves and multiplying their traces would be wrong.
Instead, retain all field-coordinate cross terms with these explicit rules:

* For `h=sum_i w_i f_i²`, represent its square coefficients by the rational
  polynomial matrix `A_h=sum_i w_i coord(f_i)coord(f_i)^T` of size `m`.
* Sums add these matrices. If `L` is the rational `m`-by-`m²` multiplication
  tensor of `F`, use `A_(hg)=L(A_h tensor A_g)L^T` for a product.
* Square leaves are polynomial vector outer products. Nonnegative rational
  weights, matrix sums, Kronecker products and constant rational congruences
  preserve PSD. These are local exact proof rules.
* Put `T_ij=Tr(e_i e_j)`. The final scalar is
  `Tr(T A_h)/m=Tr_F/Q(h)/m`. For the rational polynomials (4) and (5), it
  equals `h`. Rational positive LDL of `T` verifies this contraction as a
  positive weighted sum of quadratic contractions of `A_h`.

Polynomial matrix entries remain shared rational arithmetic circuits. Each
product temporarily uses size `m²`, then contracts back to `m`. Explicit
matrix arithmetic has polynomial overhead in `m` per proof gate. No general
implicit polynomial-matrix PSD test is used: the proof records positive
leaves and preserving operations. The proof auditor independently checked
this descent and normalization.

This is a rational **matrix** proof with declared Kronecker and congruence
gates. It neither identifies trace of products with products of traces nor
asserts equal-size conversion to scalar-only square lists.

### The norm itself also has a rational two-square circuit

The root observed a further simplification specific to these CM fields.
Since `Q(i)` is a subfield of `K`, write

\[
\operatorname{Norm}_{K/\mathbb Q(i)}(y)=A(y)+iB(y).
\]

A relative multiplication determinant computes the two rational polynomial
circuits `A,B` in polynomial gate size. Norm transitivity gives

\[
\operatorname{Norm}_{K/\mathbb Q}(y)=A(y)^2+B(y)^2.   \tag{9}
\]

The orbit polynomial is the known signed anchor factor times this norm.
The factor `prod h_i=Norm_F/Q(alpha)*Norm_K/Q(y)` in the AM–GM proof is
therefore already a rational weighted two-square circuit. This can simplify
the final `q^m+prod h_i` factor without descending it from `F`. It does not
alone rationalize all intermediate AM–GM corrections; the matrix construction
above handles those cross terms.

For a concrete nonconstant-metric quartic control, take `n=4`,
`F=Q(sqrt(2))`, `alpha=3+sqrt(2)`, and write
`alpha*y*bar(y)=h0+h1*sqrt(2)`. Then `q=h0` and

\[
q^2-7\operatorname{Norm}_{K/\mathbb Q}(y)=2h_1^2.    \tag{10}
\]

Here `Norm_F/Q(alpha)=7` and
`Norm_F/Q(y*bar(y))=Norm_K/Q(y)`. Equation (10) is an exact rational
quartic identity. It illustrates the correction with an input metric
different from the Gaussian scalar metric; no new timing run is asserted.

Explicitly, with `y=x0+x1*zeta+x2*zeta²+x3*zeta³`, put

\[
\begin{aligned}
S&=x_0^2+x_1^2+x_2^2+x_3^2,\\
C&=x_0x_1-x_0x_3+x_1x_2+x_2x_3,\\
A&=x_0^2-x_2^2+2x_1x_3,\\
B&=2x_0x_2-x_1^2+x_3^2.
\end{aligned}
\]

Then `P0=S²-2C²=A²+B²`, `q=3S+2C`, `h1=S+3C`, and the integral marked
Gram has diagonal entries three, neighboring off-diagonal entries one, and
the `(0,3)` off-diagonal entries minus one. Its determinant is 49.
The full determinant correction also has the three-square rational circuit

\[
q^4-49P_0^2=2[(S+3C)q]^2
 +14[(S+3C)A]^2+14[(S+3C)B]^2.                      \tag{11}
\]

## Quantitative removal of the fixed middle-block loss

For `D=P0*t^n` at degree `2n`, the exact inherited dual norm is

\[
\langle D,D\rangle_*
=\frac{n^n n!}{(2n)!\,d\lambda^n}.
\]

Thus the fixed-Gram weight ceiling is
`(2n)!*d*lambda^n/(n^n*n!)`, whereas (5) constructs the corrected weight
`4^n*d*lambda^n`. The gain in the allowable coefficient is
`4^n*n^n*n!/(2n)!`. Optimizing the fixed-Gram threshold only reaches

\[
d^{1/n}
\left(\frac{(2n)!}{4^n n^n n!}\right)^{1/n}
 <\tfrac12 d^{1/n}\qquad(n\ge2).
\]

Indeed `(2n)!/(n! n^n)` is the product of the `n` numbers
`(n+1)/n,...,2`, all at most two and not all two. The correction removes
this loss by a deterministic compact construction rather than a weight
search. The corrected coefficient is pointwise sharp for this one
polynomial: in real embedding coordinates choose equal positive energies
and `q=lambda*t²`, making both AM–GM steps equalities. No larger coefficient
on `D²` can dominate on all real inputs.

## Consequence and remaining boundary

On the primitive coset at `t=1`, `P0` is odd. Set `lambda=B>0` in (5).
The strict rational test `B^n<d` excludes energy at most `B`; optimizing the
correction thus recovers the determinant floor `d^(1/n)`. This removes the
fixed middle-block loss through an explicitly priced, unconditional
construction. It does not supply a stronger arithmetical lower bound.
The same determinant floor holds for every nonzero integral vector: its
orbit determinant is a nonzero integer by irreducibility, so `P0²>=1`
without the primitive-coset restriction.

No implementation of the general trace-form leaves, AM–GM proof compiler or
matrix descent is asserted here. Equations (1)–(3) are independently checked
algebraic controls, not benchmark results. Stronger norm or class information
that improves the determinant floor remains a separate unresolved task for
the global SVP objective.

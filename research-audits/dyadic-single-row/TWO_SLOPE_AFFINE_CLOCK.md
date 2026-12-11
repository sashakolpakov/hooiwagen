# Exact minimization of dyadic affine scores with two odd slopes

Alexander Kolpakov

Write \(d_P(z)=\min_{k\in\mathbb Z}|z-kP|\). Given a binary power of two \(Q=2^J\), integer offsets \(b_i\), positive rational weights \(w_i\), dyadic divisors \(P_i\mid Q\), an odd integer \(C\), and a rational threshold \(H\), consider
\[
 \min_{t\in\mathbb Z/Q}\ \sum_i w_i d_{P_i}(c_i t+b_i)^2\ \le H,
 \qquad c_i\in\{1,C\}.
\]
This decision problem is NP-complete under deterministic polynomial-time many-one reductions. Multipliers and weights have binary encodings. Both multipliers are units at every period. The conclusion also holds with positive integer weights and with the promise that every minimizer is odd. Evaluating the score from a \(J\)-bit label proves membership in NP.

## Reading a prescribed bit with positive weights

Let \(P=2^{j+1}\), \(D_P(z)=d_P(z)^2-d_P(z-1)^2\). At integer \(z\), the \(j\)-th bit of its least nonnegative residue is
\[
 \operatorname{bit}_j(z)=
 \frac{P-D_P(z+1)+D_P(z+1-P/2)}{2P}.                       \tag{1}
\]
Indeed \(D_P(t)=2r-1\), where \(r\equiv t\bmod P\) and \(-P/2<r\le P/2\). The difference of the two first differences in (1) is \(P\) on \(0\le z\bmod P<P/2\) and \(-P\) on the other half. Thus either wrong-bit indicator is a constant plus four signed squared distances.

Negative coefficients can be eliminated with a linear number of terms per bit. For real \(v\) and even \(P\),
\[
 -d_P(v)^2=d_P(v-P/2)^2-2d_{P/2}(v-P/4)^2-P^2/8.          \tag{2}
\]
This follows by completing the two squares on either half-period. Apply (2) to each negative term until its period is one, keeping the constants. A period-one term with an integer slope is constant on integer labels, including when its offset is half-integral. Every retained positive term has an integral offset. This uses at most \(J\) replacements along any initial term and preserves its slope. Consequently the total number of violated bit requirements equals \(K+F(t)\), where \(K\) is explicit and \(F\) has the positive form above. Use threshold \(-K\). Any violation increases the original score by at least one.

## Packing the subset sum

Use positive binary integers \(a_0,\dots,a_{s-1}\) and target \(0<T\le\sum a_i\). Choose \(B=2^L>1+\sum_i a_i\) as small as possible and set
\[
 Q=B^{s+1},\qquad C=1+\sum_{i=0}^{s-1}a_i B^{s-i}.
\]
The positive-target restriction retains NP-hardness. [SUBSET SUM and its binary complexity](https://doi.org/10.1145/3450524)

Pin all bits of the \(J=(s+1)L\)-bit label \(t\) to zero except the bits at positions \(0,L,\ldots,(s-1)L\). This gives \(t=\sum_i e_iB^i\) with independent \(e_i\in\{0,1\}\). Pin the \(L\) bits in block \(s\) of \(Ct\bmod Q\) to the binary digits of \(T\). Before base-\(B\) carrying, each product coefficient is at most \(1+\sum_i a_i<B\). The contribution of \(1\cdot t\) at block \(s\) is zero, and the remaining terms in that block have coefficient exactly \(\sum_i a_ie_i\). Reduction modulo \(Q\) discards only higher blocks. The bit requirements therefore hold together exactly for subset-sum witnesses. Equations (1) and (2) implement all the requirements using only the two stated slopes.

There are \(O(J)\) bit tests and \(O(J^2)\) terms after conversion. Weights increase by at most \(2^J\) in (2). All denominators are powers of two of \(O(J)\) bits, including the accumulated constant, and clearing them preserves the decision. The input and output lengths are polynomial in the binary SUBSET SUM input. A direct scan over all \(Q\) labels has pseudopolynomial dependence on the numerical period.

## Common modulus and domain

For a single written modulus \(Q\), replace each clock of period \(P\) by
\[
 w\,d_P(ct+b)^2=w(P/Q)^2\,d_Q\big((Q/P)c\,t+(Q/P)b\big)^2 .
\]
The common-modulus list thus has steps from \(2^a\{1,C\}\) and positive rational weights. Dividing each row by its power of two recovers its original odd step. The common-modulus steps at shorter periods are even. The two literal odd slopes belong to the original divisors-of-\(Q\) presentation.

The positive target already excludes \(t=0\) from all satisfying assignments. To force every global minimizer to be odd on YES and NO instances alike, pass to \(u\bmod 2Q\). Replace \(w d_P(ct+b)^2\) by \((w/4)d_{2P}(cu+2b-c)^2\). At \(u=2t+1\) this equals the original term. Add \(A d_2(u-1)^2\) with \(A>1+\sum_i w_i P_i^2/4\). This vanishes on odd labels and prices every even label above the maximum possible score of the original list. It supplies the same reduction for a unit-label domain or a nonzero-label domain. The affine offsets are part of the input. A reduction to a homogeneous first lattice minimum would also have to account for the words outside the encoded affine label family.

An exact arithmetic check used \((a_0,a_1)=(2,5)\), \(B=16\), \(Q=4096\), \(C=593\). For each of the 4096 labels, the compiled score plus its constant equaled the number of failed bit tests, and the common-modulus rescaling preserved every summand. Target \(5\) had the unique satisfying label \(16\). Target \(4\) had minimum violation count one.

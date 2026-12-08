# Uniform planted block floors up to the golden-ratio prime exponent

Alexander Kolpakov

A planted syndrome with a large protected floor can encode an unknown maximum independent set through a random binary matrix. The matrix acts on one bit of every block position, with its outputs interpreted as ordinary integers. The cost of each graph edge is then a quadratic function of those bits, which the cyclotomic metric reads from signed coefficient lags. The reduction samples its anchor, its bit depth and its matrix from the written input size. It needs no site-pair advice.

**Theorem.** Fix \(0<\epsilon<1/10\), put \(\varphi=(1+\sqrt5)/2\), and let \(d\) be the least power of two at least \(C_\epsilon(s+2)^4\), where \(s\) is the number of vertices. Assume that for every sufficiently large \(s\) there is a dyadic \(n\) and a prime \(p\) with
\[
 d^{K_\epsilon}\le n\le s^{O_\epsilon(1)},\qquad
 p\equiv\pm1\pmod{2n},\qquad p\le n^{\varphi-\epsilon}.                 \tag{1}
\]
There is a uniform randomized polynomial-time reduction from Independent Set using a constant number of nonadaptive exact squared-minimum queries on ordinary Euclidean scalar graphs
\[
 \{(x,y)\in R_N^2:y=H_{\rm graph}x\bmod N R_N\},\qquad
 R_N=\mathbb Z[X]/(X^N+1),\quad H_{\rm graph}\equiv1\bmod 2R_N.
\]
The reduction has bounded error. A bounded-error quantum quasipolynomial solver on these inputs would therefore put NP in bounded-error quantum quasipolynomial time. The same conclusion holds with quasipolynomial preprocessing if the upper bound on \(n\) is quasipolynomial in \(s\). The every-size prime hypothesis of the advised fixed-margin theorem, stated there with linear \(d\), implies (1) by applying it at a polynomially padded size and increasing fixed constants. The prime hypothesis remains open. [Advised planted floor](SHATTERED_PLANTED_BLOCK_FLOOR.md) · [Earlier uniform bound at \(\sqrt2\)](TWO_SIDED_BLOCK_FLOOR.md) · [Prime-supply audit](QUASIPOLYNOMIAL_PRIME_WINDOW.md)

## What the planted floor supplies

Use the \(d\) classes \(0\le c_i<Q\) with distinct nonzero directed differences modulo the dyadic \(Q=O(d^2)\mid n\). Put \(H=n/Q=2^L\). Choose independent uniform signs \(\sigma_i\) and indices \(0\le k_i<H\), set
\[
 x_* =\sum_{i=1}^d\sigma_iX^{c_i+Qk_i},\qquad b=S(x_*).
\]
Here \(S\) is the split or reciprocal odd-moment map. Impose the existing parity and syndrome equations on \((x,y)\), with base score \(Q_0=q_0(x)+a q_0(y)\), where \(q_0\) is squared coefficient norm and \(h=d+a\). Call \(b\) protected if every nonzero integral word through \(h\) has a signed monomial tag \(y\), grade exactly \(h\), and normalized first coordinate \(x/y\) in the signed floor fiber \(\mathcal F_b\). For this definition and choice of the price \(a\), the established estimates give
\[
 \Pr[b\text{ unprotected}]=o_\epsilon(1),\qquad
 \Pr[|\mathcal F_b|\ge n^{\alpha_\epsilon d}]\ge\tfrac12
                                                                    \tag{2}
\]
for some fixed \(0<\alpha_\epsilon<1\). The syndrome is drawn with its actual planted law. Given \(b\), \(x_*\) is uniform on \(\mathcal F_b\). The price can be chosen uniformly from the fixed rational grid by the explicit inequalities for \(\log_n p\), allowing slack in \(\epsilon\). The two statements in (2) require no independence. [Planted probability, price interval and tag classification](SHATTERED_PLANTED_BLOCK_FLOOR.md#a-large-fiber-with-no-competing-tag)

## A bit slice with entropy

Choose \(j\) uniformly in \(\{0,\ldots,L-2\}\), independently of the plant. Record the planted signs, the highest bit of every \(k_i\), and the residues \(r_i=k_i\bmod 2^j\). These form the public context. On this slice put \(u_i=\lfloor k_i/2^j\rfloor\bmod2\), and denote the planted vector by \(u_*\). The higher unchecked bits are free.

Fix a fiber satisfying the size event in (2). Entropies in this paragraph use base two. The entire signs and highest bits use at most \(2d\) bits. By the chain rule in increasing order of the remaining bit depths, the conditional law \(\pi\) of the selected \(u_*\) has
\[
 \mathbb E_{j,\,\mathrm{context}} H(\pi)
 \ \ge\frac{\log_2|\mathcal F_b|-2d}{L-1}
 \ \ge\tfrac12\alpha_\epsilon d
\]
for large \(n\), since \(L\le\log_2 n\). As \(H(\pi)\le d\), the event \(H(\pi)\ge\eta d\), with \(\eta=\alpha_\epsilon/4\), has probability at least \(\eta\). In such a law let \(m\) be the mass of atoms of weight at most \(2^{-\eta d/2}\). There are at most \(2^{\eta d/2}\) heavier atoms, so \(H(\pi)\le1+(1-m)\eta d/2+md\). Consequently \(m\ge\eta/3\) for large \(d\). Conditional on landing among the light atoms, the plant has law \(\pi'\) with \(\max\pi'\le2^{-\kappa d}\), for example \(\kappa=\eta/3\) for large \(d\). Every member of its support has a physical completion on the recorded slice in the same fiber. The reduction reads the context and \(u_*\) from its sampled word. The entropy and light-atom conditions enter only the success analysis.

## Integer smoothing with a binary matrix

Let any law \(\nu\) on \(\{0,1\}^d\) have largest atom at most \(2^{-\kappa d}\). Draw a matrix \(A\in\{0,1\}^{s\times d}\) of independent unbiased bits, put \(P_A=\mathcal L(Au\mid A)\) for \(u\sim\nu\), and take the products over the integers. For every fixed \(z\in\{0,1\}^s\),
\[
 \mathbb E_A d_{\rm TV}(P_A,P_A(\cdot-z))
 \le s\left[(d+1)^{s-1}2^{-\kappa d/2}
       +C_\kappa d^{-1/4}\right].                                   \tag{3}
\]
In particular the right side is at most \(1/10\) for \(d\ge C_\kappa'(s+2)^4\), after increasing the constant.

To prove (3), fix one row index \(v\) and the other matrix rows. Condition on \(y=A_{-v}u\). There are at most \((d+1)^{s-1}\) values. Values of probability below \(2^{-\kappa d/2}\) carry in total at most the first term inside the brackets. Every other conditional law on \(u\) has largest atom at most \(2^{-\kappa d/2}\). The remaining row \(a\) is independent of that law. Let \(q_a\) be the distribution of its integer output \(a\cdot u\). For independent conditional \(u,u'\), the probability of Hamming distance below \(\rho d\) is at most \(2^{-\kappa d/4}\) when \(0<\rho<1/2\) has binary entropy \(H_2(\rho)<\kappa/4\). This follows by bounding each Hamming ball by \(2^{H_2(\rho)d}\). Independence of the bits of \(a\) now yields, for \(t\in[-1/2,1/2]\),
\[
 \mathbb E_a|\widehat q_a(t)|^2
 \le 2^{-\kappa d/4}+|\cos(\pi t)|^{\rho d}.
\]
Indeed a differing input bit contributes a complex factor of absolute value \(|\cos(\pi t)|\), with either sign of the bit difference. Parseval on the integer line gives
\[
 \mathbb E_a\|q_a-q_a(\cdot-1)\|_2^2
 \le 4\,2^{-\kappa d/4}+C(\rho d)^{-3/2}.
\]
For the integral use \(|1-e^{2\pi it}|^2\le4\pi^2 t^2\) and \(|\cos(\pi t)|\le e^{-2t^2}\) on this interval. The union of the two output supports has at most \(d+2\) integers. Cauchy–Schwarz and Jensen therefore bound expected total variation by \(C_\kappa d^{-1/4}\). The law of \(y\) is identical under translation in the \(v\)th coordinate. Average the conditional bound over \(y\) and sum over the at most \(s\) unit translations in \(z\), using translation invariance and the triangle inequality. This proves (3).

For an independent \(u_*\sim\nu\), the probability that \(Au_*+z\notin\operatorname{supp}P_A\) is bounded by (3). Apply this statement with the actual conditional law \(\nu=\pi'\). A fixed unknown independent set of maximum size has indicator \(z\) determined by the input graph alone. With conditional probability at least \(9/10\), some completed word on the recorded slice satisfies \(Au-Au_*=z\). This argument needs coverage of that one fixed set. No queries to the syndrome fiber are made to obtain \(A\) or the shift.

## Reading an integer quadratic score from the ring

Work first with normalized words \(x'=x/y\) on a root-tag floor. Let \(A_0\) be the sum of every signed monomial allowed by the context, across all classes. Then \(\langle x,A_0 y\rangle\le d\) on every floor and equality holds exactly on the recorded slice. Set \(s_i=(-1)^{u_i}\). A table \(U_i\) with coefficient \(\sigma_i(-1)^{\lfloor k/2^j\rfloor}\) at each permitted \(c_i+Qk\), zero elsewhere, gives \(\langle x,U_i y\rangle=s_i\) on that slice.

For each \(i<l\), form a lag table \(V_{il}\). The allowed \(k_i,k_l\) lie in known intervals of \(H/2\) consecutive integers, so their difference \(t\) lies in an interval of width \(H-2\). In the residue class \(c_i-c_l\bmod Q\) reduction modulo \(n=QH\) therefore identifies the literal lag \(e=c_i-c_l+Qt\) uniquely when it exists. Set the table coefficient at \(e\bmod n\) to
\[
 (-1)^{\lfloor e/n\rfloor}\sigma_i\sigma_l
 (-1)^{(t-r_i+r_l)/2^j}                                               \tag{4}
\]
when \(t\equiv r_i-r_l\bmod2^j\) is in this interval, and zero elsewhere. The first sign accounts for \(X^n=-1\). All ordered Sidon differences are distinct and nonzero, so in \(\langle x\bar x,V_{il}\rangle\) only the pair \(i,l\) contributes. On the slice the result is \(s_i s_l\), because subtraction and addition have the same parity. For a signed monomial tag \(y\bar y=1\), so the reading also holds before normalization. These tables have zero constant term. Individual and pair readings are simultaneously invariant under rotating both tracks.

For the graph \(G=(V,\mathcal E)\), write \(v=Au-Au_*\). Each \(v_i\) is an integer in \([-d,d]\) on the slice. Take
\[
 C_1=sd+2|\mathcal E|d^2,\qquad P=C_1+s+1,qquad
 f(u)=P\sum_i v_i(v_i-1)-\sum_i v_i+2\sum_{il\in\mathcal E}v_i v_l .
\]
For an invalid binary assignment some \(v_i(v_i-1)\ge2\), and all the other penalties are nonnegative. Thus \(f>0\) at every invalid assignment. At a valid binary \(v\), \(f=2|\mathcal E(\operatorname{supp}v)|-|\operatorname{supp}v|\). Deleting an endpoint of an occupied edge decreases this objective, so every valid assignment costs at least \(-\alpha(G)\). A represented maximum independent set attains that value. The plant realizes \(v=0\).

Multilinearize on \(u_i^2=u_i\), substitute \(u_i=(1-s_i)/2\), and expand
\[
 f=C_*+\sum_i l_i s_i+\sum_{i<l} l_{il}s_i s_l .
\]
The constant \(C_*\) is known, and all coefficients lie in \(\tfrac14\mathbb Z\). Their coefficient one-norm is polynomial in \(s,d\). Each original affine form in the signs has one-norm at most \(2d\), and coefficient one-norms multiply submultiplicatively. Let \(C_2=\sum_i |l_i|+\sum_{i<l}|l_{il}|\) and take the integer \(W>2(C_2+|C_*|+s+1)\). Use the physical first-order score
\[
 \mathcal D=-W\langle x,A_0 y\rangle+
 \sum_i l_i\langle x,U_i y\rangle+
 \sum_{i<l}l_{il}\langle x\bar x,V_{il}\rangle .                     \tag{5}
\]
The last two sums have absolute value at most \(C_2\) on every root floor. Each pair still contributes at most one signed coefficient there, even with wrong signs or unpermitted sites. Hence any off-slice floor is more expensive than any on-slice floor. On the slice (5) is \(-Wd-C_*+f\). For threshold \(k_0\in[1,s]\), compare against \(-Wd-C_*-k_0+1/2\). Every protected NO draw has all its floors above this boundary, and a protected YES draw representing a maximum has a floor below it. Each gap is at least \(1/2\).

## From the score to a first-minimum query

In (5) put \(2E=\sum_{i<l}l_{il}V_{il}\) and \(F=W A_0-\sum_i l_i U_i\). Then \(\mathcal D=2\langle x,E x-Fy/2\rangle\). This follows from \(\langle x\bar x,V\rangle=\langle x,Vx\rangle\) for the coefficient dot product. The convolution coefficients of \(E,F\) have fixed denominators dividing eight, and their total one-norm is polynomial in \(n\). The tables have entries in \(\{-1,0,1\}\) and length \(n\). Every signed monomial \(y\) satisfies \(\langle y,Ey\rangle=0\) because \(E\) has zero constant term.

Use the free two-track realization of the equations, then the determinant-one three-shear score with size parameter \(1+\|E\|_1+\|F\|_1\). Increase \(K_\epsilon\) so \(n>32(Q+l\lceil\log_2p\rceil)\), where \(p^l\) is the syndrome group size. The fractional tag guard gives \(a q_0(y)>h+1\) for every added fractional tag. Let \(D_*=-Wd-C_*-k_0+1/2\). Choose the positive perturbation scale \(\theta\) as small as required by the compiler, also imposing \(\theta(|D_*|+1)<1/4\). Its reciprocal remains polynomial in \(n\). In pre-scaling units the root-floor score has absolute error below \(\theta/16\) from \(h+\theta\mathcal D\). Every base word at grade at least \(h+1\) has energy at least \(h+3/4\), including all added fractional tags. The boundary \(h+\theta D_*\) therefore retains a gap at least \(\theta/4\) on the successful draws. Rounding a constant number of elementary factors to an \(O_\epsilon(\log n)\)-bit dyadic grid preserves that gap, giving a scalar graph of polynomial numerical modulus. Increasing the precision to make the modulus at least \(n\), then extending by the standard orthogonal degree padding, makes the modulus equal to the degree \(N\). The construction and all written coefficients take polynomial time in \(n\). [Free two-track basis and denominator guard](FREE_CANONICAL_BLOCK_FLOOR.md) · [Determinant-one score, rounding and padding](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md)

For a YES instance, (2), the conditional entropy calculation and (3) give success at least \((1/2-o_\epsilon(1))\eta(\eta/3)(9/10)\). Every NO instance has per-trial false-positive probability at most \(\Pr[b\text{ unprotected}]=o_\epsilon(1)\). Take a sufficiently large fixed number of independent trials (depending only on \(\epsilon\)), and accept if any answers YES. On large inputs the YES and NO errors can both be made below \(1/6\). Amplify any bounded-error target oracle to keep the sum of its errors below \(1/6\). All queries are generated before seeing an oracle answer. The theorem only uses this constant-query reduction.

To locate usable parameters, double through the dyadic degrees above the required lower bound, scanning polynomially many candidate primes per degree. A fixed rational exponent strictly between \(\varphi-\epsilon\) and \(\varphi-\epsilon/2\) makes the size test an integer comparison, with the estimates above run at the weaker margin. Trial division, construction of the degree-at-most-two finite field, and finding a primitive \(2n\)-th root by direct search all cost polynomial time in \(n\) in this window. Fixed-grid price inequalities can equally be tested with rational slack. Generating a uniform depth can use rejection sampling with a polynomial time limit and negligible abort probability. Signed positions and matrix entries require ordinary random bits. Finitely many exceptional graph sizes can be decided directly, or one may run exhaustive solution of the source in parallel with the parameter search. With quasipolynomial degree, the same accounting costs quasipolynomial time and the target time composes within the quasipolynomial class.

The one-row conditioning in the smoothing proof and the use of a fixed optimal shift arose in discussion with the other project contributors. Both the integer smoothing estimate and the signed-lag construction were independently checked in that discussion.

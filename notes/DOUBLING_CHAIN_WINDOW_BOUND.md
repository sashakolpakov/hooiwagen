# A sparse mixed difference bounds the dimension of the full score fiber

Suppose the complete binary transcript of a lattice input has integer score
\(s_0+\sum_i d_i x_i\), where the \(x_i\) are independent bits before the
score is tested. The affordable occupied scores record exactly the physical
energies, with one transcript per original word. This can be achieved with
the untagged score of the [full-input construction](FULL_INPUT_ROOT_READOUT.md).

Flip bits with negative increments and adjust the offset. Write \(w_i=|d_i|\)
for the \(m\) positive increments and \(W=\sum_i w_i\). The generating
polynomial after translation and removal of zero increments is
\[
                   F(X)=\prod_{i=1}^m(1+X^{w_i}).
\]
A zero increment contributes a separate free bit. Its constant multiplicity
does not change any support below.

Let \(a_v\) be the multiplicity of the positive integer \(v\) among the
weights, taking \(a_{v/2}=0\) for odd \(v\). In polynomial input bit time
compute
\[
                     d=\sum_{v\ge1}(a_v-a_{v/2})_+ .
\]
This is the least number of chains of the form \(a,2a,\ldots,2^{l-1}a\)
partitioning the individual bit positions. Between consecutive levels \(v/2,v\)
match as many distinct occurrences as possible. Exactly the surplus occurrences
at \(v\) start new chains. Each occurrence has at most one predecessor and one
successor, so all these local maxima are realized at once.

**Theorem.** Choose an auxiliary prime \(P>4(4r)^r(W+1)\) for \(r\ge1\).
Suppose some \(r\) nonzero steps \(h_j\in\mathbb F_P\) give at most \(K\)
nonzero **integer** coefficients in
\[
                 F(X)\prod_{j=1}^r(1-X^{h_j})\pmod{X^P-1}.
\]
There is an absolute \(C\) such that
\[
            d\le r+C K^2\log^2(2+2m+r).                         \tag{1}
\]
For \(r=0\) use \(P>W+1\). The algorithm uses the chain decomposition of
the written weights. Neither the steps, their numerator, the ground energy,
nor any ground transcript is needed. In particular, polylogarithmic \(r,K\)
at this precision imply quasipolynomial deterministic preparation of the
uniform physical ground state to the requested synthesis accuracy. The
direct sufficient condition is a small measured \(d\), even if no sparse
mixed difference has been found.

## Rectifying all the cyclic steps at once

Take \(Q=(4r)^r\). Partition the unit \(r\)-cube into \(Q\) half-open boxes of
side \(1/(4r)\). Two of the \(Q+1\) points
\((\{j h_1/P\},\ldots,\{j h_r/P\})\), \(0\le j\le Q\), occupy one box.
Their difference yields \(1\le t\le Q<P\) with centered representatives
\(H_j\) of \(t h_j\bmod P\) satisfying \(0<|H_j|<P/(4r)\).

Multiplication of the score indices by \(t\) permutes the bins. Reversing a
negative exponent in a difference factor contributes only a sign and a
monomial translation. The resulting ordinary integer polynomial is
\[
       N(X)=\prod_{j=1}^r(1-X^{|H_j|})\prod_{i=1}^m(1+X^{tw_i}).
\]
Its degree is at most \(tW+\sum_j|H_j|<P/2\). Hence its ordinary support is
exactly its cyclic support, of size at most \(K\). For \(r=0\) take \(N=F\).
This proof uses \(P\) at the stated precision. Success at a smaller
auxiliary prime alone does not imply sparsity after changing the prime.
The required bit length is \(O(\log(W+2)+r\log(2r))\).

## The logarithm of a sparse cyclotomic product

Let \(g(x)=\log|N(e^{ix})|\) and normalize measure on \([0,2\pi]\) to one.
Every binomial factor above has mean log modulus zero, so \(\int g=0\).
Put \(Z(x)=\log(\|N\|_\infty/|N(e^{ix})|)\).
The measurable Turán–Nazarov inequality for exponential polynomials with
pure imaginary exponents gives, for \(K\ge2\),
\[
                 \Pr[Z\ge u]\le \min(1,C_0e^{-u/(K-1)}).
\]
Indeed, use as the measurable subset the points where the modulus is at
most \(e^{-u}\|N\|_\infty\). The zero set has measure zero. Integrating
the tail yields \(\int Z^2=O(K^2)\). Since \(g\) is centered,
\(\int g^2=\operatorname{Var}(Z)=O(K^2)\). For \(K=1\), the modulus is
constant and \(g=0\). These estimates are independent of the frequencies
and heights of the coefficients. [Friedland and Yomdin, Theorem 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/89801)

Let \(m_a\) count the scaled weights \(tw_i=a\) and \(u_a\) the magnitudes
\(|H_j|=a\). The identity \(1+X^a=(1-X^{2a})/(1-X^a)\) gives
\[
           N(X)=\prod_{a\ge1}(1-X^a)^{b_a},\qquad
           b_a=u_a+m_{a/2}-m_a .
\]
There are \(s\le 2m+r\) nonzero integer \(b_a\). Scaling all weights by the
same \(t\) preserves the chain count, including the case of even \(t\).
Therefore
\[
       d=\sum_a (m_a-m_{a/2})_+
         =\sum_a(u_a-b_a)_+\le r+\sum_a|b_a|.                 \tag{2}
\]
The \(L^2\) Fourier expansion
\(\log|1-e^{iax}|=-\sum_{k\ge1}\cos(kax)/k\) shows that
\[
             \int g^2=\frac{\pi^2}{12}
                    \sum_{a,c}b_a b_c\frac{\gcd(a,c)^2}{ac}.  \tag{3}
\]
For example, obtain the series first with a radial factor \(\rho^k\),
then pass to the \(L^2\) limit. In a pair of series the equal frequencies
are the multiples of \(\operatorname{lcm}(a,c)\).

For any \(s\) distinct positive integers, the matrix
\(G_{ac}=\gcd(a,c)^2/(ac)\) has least eigenvalue at least
\(c_0/\log^2(2+s)\). To see this, factor each integer into its part
supported on primes \(p\le 2s\) and its complementary part. At a small
prime the local matrix on valuations is \(p^{-|i-j|}\), the Fourier
coefficient matrix of the Poisson kernel with parameter \(1/p\). Its
quadratic form on any finite exponent range has lower bound
\((1-1/p)/(1+1/p)\) times the Euclidean norm squared. Tensor over the small
primes and restrict to the distinct small parts. The least eigenvalue stays
at least \(\prod_{p\le2s}(1-1/p)^2\gg1/\log^2(2+s)\) by Mertens'
product theorem. On the distinct complementary parts, every off-diagonal
entry is at most \(1/(2s)\), since two parts differ in at least one prime
exponent. The diagonal is one, so the least eigenvalue there is at least
one half. The original \(G\) is a principal submatrix of the tensor product
of these two finite matrices. This proves the claimed lower bound.
[Mertens' product estimate](https://shoup.net/ntb/ntb-b8.pdf#page=99)

For \(s>0\), (3) and the variance estimate now imply
\(\sum b_a^2=O(K^2\log^2(2+s))\). Integrality gives
\(\sum |b_a|\le\sum b_a^2\), which proves (1) by (2). When \(s=0\),
(2) directly gives \(d\le r\).

## Counting and preparing the actual ground fiber

A chain starting at \(v_j\) with length \(l_j\) is exactly one integer
variable \(0\le z_j<2^{l_j}\); its contribution is \(v_jz_j\). The digits
of \(z_j\) give the individual transcript bits bijectively. Greedy matching
can break equal-weight ties by original bit index. A score-interval query
now consists of one box and
\[
                   A\le s_0+\sum_{j=1}^d v_j z_j\le B .
\]
All coordinates, endpoints and the affine offset have polynomial bit length.
A box-constrained integer linear feasibility test gives a witness in
\(2^{\mathrm{poly}(d)}\mathrm{poly}(S)\) bit time, where \(S\) is the
input bit length including its compilation. When an incumbent supplies an
affordable upper endpoint and the lower endpoint excludes zero, bisection
on the upper endpoint finds the optimal score without an energy oracle.
[Integer programming in fixed dimension](https://link.springer.com/article/10.1007/s10107-024-02084-1)

Uniform preparation also permits exponentially many words at the winning
score. A prefix fixing the most significant bits of the \(z_j\) in a fixed
coordinate order only shrinks their individual integer intervals. Translate
each lower endpoint to zero. The count below an upper score is an
inclusion–exclusion over the \(2^d\) upper-bound violations, using counts of
the simplexes
\[
             y\in\mathbb Z^d_{\ge0},\qquad \sum_j v_j y_j\le t .
\]
The shift for a violated upper bound \(U_j\) is exactly \(v_j(U_j+1)\).
Use differences of two upper counts for an interval. For \(t<0\) the
simplex is empty and for \(t=0\) it has one point. Otherwise it has \(d+1\)
vertices and the maximal absolute full minor of its constraint matrix is
at most \(\max(1,\max_j v_j)\). The dimension-explicit Barvinok bound
for these simplexes gives a total bit bound
\(2^{\mathrm{poly}(d)}(S+2)^{O(1+d\log(2+d))}\), including
inclusion–exclusion. In particular no power of the numeric upper score
enters this bound. The final counts have at most \(m+1\) bits before
restoring the free bits. [Gribanov, Shumilov and Malyshev, §1.4, equation (1)](https://arxiv.org/pdf/2110.01732)

Binary search the energy range, count the optimal fiber and reversibly
unrank a uniform integer below that count. Compute the rank from the
decoded digits to erase the index. Append free zero-increment bits in
uniform superposition, undo the sign flips, and erase the deterministic
transcript using the physical word. The result has uniform amplitudes on
the canonical physical minima. The finite-register uniform state can be
synthesized to prescribed trace distance \(\epsilon\) with polynomial
overhead in \(\log(1/\epsilon)\). A noncanonical transcript instead gives
the distribution weighted by its representation multiplicities.

All algorithmic tests above use \(d\) from the original written increments.
They apply to every score and every prefix of this encoding. The open
coverage issue is whether each native input has an affordable encoding or
cut with small \(d\), or another equally cheap preparation when \(d\) is
large. The mixed-window hypothesis proves this consequence for the full
unmarked histogram at the stated modulus without positing sparse child
histograms. [Single-step valuation criterion](VALUATION_WINDOW_READOUT.md)

The two-step replay has 484 signed binary positions, with seven zero increments and four mixed-difference sites. The input gives two nonzero chains of lengths 246 and 231. At the chosen target the exact count exceeds \(2^{196}\). Independent counting and 69 rank/unrank probes agree. The small exhaustive comparison checked 4,250 words over 65 signed cubes. These tests verify the preparation arithmetic. The large instance is a structured binary score. [Executable replay](../code/experiments/doubling_chain_readout.py)

# One short radix reading in a same-rank compact frame

Every fixed-rank marked input admits a single cyclic reading of \(O_r(n\log(2n))\) bits with a **classical polynomial-bit inverse on the entire original incumbent ball**. The modulus of the raw reading has the input-independent form \(Q=2^{sn}+1\), with \(s\) a dyadic integer of order \(O_r(\log(2n))\); the attained group has an explicitly computed order \(m\mid Q\). One may then acquire a nearly cubic presentation of the original retained prefix at the same native rank, with the attained reading as a full coprime primary part of its label, and with polynomial physical scale. The remaining label factor is unnecessary for decoding a cap word in this presentation. No first's digits are supplied to the construction.

We use the marked prefix \(M\) and incumbent length \(C\) from the [compact frame theorem](NEARLY_ISOMETRIC_CYCLIC_CUBE_FRAMES_AT_FIXED_NATIVE_RANK.md). Write \(d\le r\) for its native rank, \(N=nd\), \(N_0=nr\). The prefix contains the entire original ball of radius \(C\), and \(C\le16N_0s_{\min}(M)\) in length-slope units. The positional idea has predecessors in the [binary radix endpoint](UNRESTRICTED_BINARY_RADIX_ENDPOINT.md), [large split-prime kernel](PRIME_CANONICAL_FIRST_MINIMUM.md), and [bounded integral reading arrays](SATURATED_HALF_DEGREE_READINGS.md). Here the raw primary modulus is compact independently of original coefficient heights; the digit model retains the transported original metric and can be prescribed inside a same-rank flat frame.

## Reading and inversion

On \(M^\vee\), acquire \(N\) independent ordinary integral readings by B(b) with dual length at most \(16N_0/s_{\min}(M)\), using duality of slopes. Let \(B=(16N_0)^2\). For such a reading form the field row
\[
               W_\ell(x)=\sum_{i=0}^{n-1}\ell(J^{-i}x)\zeta^i .
\]
It takes \(M\) into \(R=\mathbb Z[\zeta]\), and \(W_\ell(Jx)=\zeta W_\ell(x)\) by \(J^n=-1\). The constant term of this row recovers \(\ell\); the aggregate rows have no rational kernel by independence of the readings. Select \(d\) of the rows, \(W_0,\ldots,W_{d-1}\), that are independent over \(K=\mathbb Q(\zeta)\). Their square field matrix in a rational native basis is invertible. Its rational inverse and the original membership test are retained. On \(\|x\|\le C\) every ordinary coefficient of each row has absolute value at most \(B\).

Put \(h=2B+1\) and \(Y(x)=\sum_{j=0}^{d-1}h^j W_j(x)\). All \(n\) coefficients of \(Y(x)\) have absolute value at most \(L=(h^d-1)/2\) on the cap. At a fixed desired accuracy exponent \(a\), choose a dyadic \(s\) between \(A\log(2N_0)\) and \(2A\log(2N_0)+2\) with sufficiently large fixed \(A=A(r,a)\). Choose it using \(r\), so the raw modulus is independent of both \(d\) and the input Gram. With \(b=2^s>2L+2\) (uniformly using \(d\le r\)), set
\[
           Q=b^n+1,\qquad z(x)=Y(x)\big|_{\zeta=b}\pmod Q .
\]
This evaluation is a ring map \(R\to\mathbb Z/Q\). It respects the mark. Compute \(g=\gcd(Q,z(e_1),\dots,z(e_N))\) on an actual basis. The map \(\chi(x)=z(x)/g\bmod m\), \(m=Q/g\), is well-defined, onto and has scalar action \(b\bmod m\).

Given just one proposed value \(v\bmod m\), take the centered representative \(u\) of \(gv\bmod Q\). At every cap word, before reduction its integer evaluation satisfies
\[
       |Y(x)(b)|\le L(b^n-1)/(b-1)<Q/2 .
\]
Thus the proposed \(u\) at a true value is the exact signed integer evaluation. Repeated centered division by \(b\) recovers the \(n\) coefficients of \(Y(x)\); reject any out-of-bound digit, ambiguous half-base digit or nonzero remainder after \(n\) steps. Divide each recovered coefficient into \(d\) balanced base-\(h\) digits in \([-B,B]\). These are the original coefficients of the \(W_j(x)\), uniquely. Invert the field matrix, then test original lattice membership, reading and cap. These operations prove injectivity on the cap and give a polynomial-bit inverse, including rejection on false values. In particular \(m>1\) since the cap contains zero and a nonzero incumbent. All quantum work for this standalone reading is in the prefix and short-dual acquisition. The remaining extraction from a supplied value uses no lattice oracle.

## Keeping the original polynomial physical scale

Apply the kernel construction of [the programmable quotient](COMPACT_FRAMES_WITH_ANY_PRESCRIBED_CYCLIC_QUOTIENT.md) to \(T=\ker\chi\), now with polynomial boxes as in the ordinary compact frame. It suffices to show that the extra local constraints at all primes of \(m\) fit the original constant success margin, without factoring \(Q\). Since \(s,n\) are powers of two, every odd prime \(p\mid Q\) has \(\operatorname{ord}_p(2)=2sn\); divisibility of \(2^{sn}+1\) excludes every proper divisor of this dyadic order. In increasing order the distinct prime factors satisfy \(p_i\ge2sn\,i+1\). Their count is at most \(sn+1\) by the binary size of \(Q\). Consequently
\[
              n\sum_{p\mid m}1/p \le
                      \frac{1+\log(sn+1)}{2s}.
\]
For all sufficiently large \(n\), the right-hand side can be made smaller than any fixed positive constant by increasing the fixed \(A\). This uses only the integer \(s\), independently of unknown factors and original heights.

At designated small primes \(p\mid m\), the failure in the uniform model for invertibility at all \(n\) sites of \(T\), together with dense inverse image of the exceptional site line, is at most \((n+d)/(p-1)\). Indeed each site has singularity probability at most \(1/(p-1)\), and for a uniform nonzero vector at the exceptional site each of the \(d\) coordinates has zero probability at most \(1/p\). The aggregate true-box errors at all small primes still cost \(o_r(1)\). At designated large primes \(p>(2N_0)^5\), the nonzero determinant and the \(d\) exceptional-site determinant polynomials give total loss \(O_r(n(N+d^2)((2N_0)^{-5}+H^{-1}))=o_r(1)\) for polynomial box size \(H=N_0^{16}\); here the count of such primes is \(O_r(n)\) from \(\log m=O_r(n\log n)\). For the other primes apply the ordinary pencil's bounds in \(T\). The polynomial lengths of a true basis of \(T\) in original determinant units follow from the index and slope bound proved in the programmable-quotient construction. The coefficient and resultant bit estimates therefore remain \(O_{r,a}(N\log n)\) and \(O_{r,a}(N^2\log n)\). The original positive constant lower bound for success exceeds the designated losses for large enough \(A\). Check the group structures, coprimality and track amplitudes by Smith and gcd operations on each trial. The finite range of bounded degrees uses the earlier bounded-degree CRT fallback, where \(Q\) is bounded as a function of \(r,a,n\). Thus constant expected trials suffice and \(D=n^{O_{r,a}(1)}\) in original determinant units.

The flat-frame generator determines a known unit multiplying its label modulo \(m\) to give \(\chi(x)\). This lets any method that predicts the primary symbol ignore the complementary factor even when it is numerically large. The digit representation allows \(n\) independently positioned bounded integers; its mere existence gives no quasipolynomial list of symbols containing a minimum. A single approximate absolute norm at a specified larger shift also recovers every bounded digit of this same field reading. Its proof gives the required modulus and error tolerance. [Large-shift norm inversion](../../SHIFTED_NORM_TOWER_READOUT.md#recovering-the-word-from-one-large-shift)

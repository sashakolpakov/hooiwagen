# Transporting one actual odd-orbit bit to binary-large grades

Let \(L\) be an integral unimodular lattice of dimension \(D=rn\), with a dyadic cyclotomic mark of order \(2n\). For each positive odd \(g\), let \(b_g\) be its grade-\(g\) coefficient divided by \(2n\), reduced modulo two. There is an explicit power of two \(P=O(\sqrt{D+1})\), depending only on \(D\), such that
\[
                          b_{g m^{P}}=b_g                             \tag{1}
\]
for **all** odd positive integers \(g,m\), including shared prime factors. Knowing one bit at \(g\) thus supplies infinitely many individual coefficients at arbitrary binary heights. Computing one of these transported bits from \(g,m\) needs no factorization, no remaining theta coefficients and no analytic hypothesis. A proposed quotient can also be tested for being a perfect \(P\)-th power by exact integer root extraction.

The class-dependent input to this consequence is the integral-unimodular odd-orbit formula. In \(\mathbb F_2[[q]]\), the odd normalized series is a sum of odd powers of \(\delta=\sum_{s>0,\ s\ {\rm odd}}q^{s^2}\) of degree at most \(d=\max(1,\lfloor D/12\rfloor)\). The division by \(2n\) takes place on the integral theta coefficients before reduction. The bound \(D/12\) uses scalar orbit divisibility on both the lattice and its shadow. [Unimodular orbit bits and the shadow bound](HECKE_ARITHMETIC_OF_UNIMODULAR_ODD_ORBIT_BITS.md) · [Nicolas and Serre on Hecke nilpotence](https://arxiv.org/abs/1204.1036)

## The exponent and a test on factored input

On the space of odd powers up to \(d\) take the uniform nilpotence bound
\[
 t=1+\max_{j\le d,\ j\ \mathrm{odd}}\big(n_3(j)+n_5(j)\big),
 \qquad P=2^{1+\lceil\log_2 t\rceil}.
\]
Here \(n_3\) reads binary positions \(1,3,5,\ldots\), with the least read bit given weight one. The function \(n_5\) reads positions \(2,4,6,\ldots\) in the same way. Nicolas and Serre give \(T_p^t=0\) for each odd prime \(p\), and \(t=O(\sqrt{d+1})\). All these operators preserve the space.

Fix \(p\) and write \(T=T_p\). The prime-power Hecke operators here are \(T_{p^v}=P_v(T)\), where \(P_{-1}=0,\ P_0=1,\ P_{v+1}=T P_v+P_{v-1}\) in characteristic two. This is valid across the space because the odd-prime weight multiplier is one modulo two. Put
\[
 M=\begin{pmatrix}T&1\\1&0\end{pmatrix}.
\]
We have \(M^2=1+TM\) and hence \(M^{2^{j+1}}=1+T^{2^j}M^{2^j}\). It follows that \(M^P=1\). Thus the entire recurrence is periodic modulo \(P\) in the exponent \(v\), also for negative \(v\) by invertibility. Running it backwards gives \(P_{-2-v}=P_v\). The coefficient at \(g\) is \([q]T_g F\) for the given odd series \(F\); operators at distinct prime factors multiply. Replacing the exponent of each prime by itself plus any multiple of \(P\) proves (1).

On a factored odd grade one may first reduce every exponent modulo \(P\). A residue \(P-1\) gives the zero operator, and residues \(v,P-2-v\) have identical actions. In particular exponents congruent to \(0\) or \(-2\) can be erased. This can reduce a large grade directly to a known scalar coefficient, even when the primes themselves are large. If one does need the exact period of the companion operator for a given prime on this space, replace \(t\) by the nilpotence index of \(T_p\). The same identity and the invertibility of \(M\) give that exact order. An individual coefficient sequence may have a smaller period.

## Computable seeds and checks

The grade-one bit is available on every integral unimodular marked lattice in bounded-error quantum quasipolynomial time. A norm-one word \(v\) splits off its integral orthogonal line by the projector \(x\mapsto\langle x,v\rangle v\). Conversely any one-dimensional factor of norm one gives its two signed words. Compute the finest ordinary orthogonal decomposition and count such factors, or use the integral lattice radius-one decoder at the origin. The number of norm-one factors divided by \(n\) is \(b_1\) modulo two. This prices \(b_{m^P}\) directly for every odd \(m\). [Ordinary orthogonal decomposition, Theorem 31.1](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L298)

In degree 64 the canonical split-prime neighbors with \((p,a)=(257,9)\) and \((641,243)\) have grade-five bits zero and one respectively. For ring rank one here \(d=5,t=2,P=4\). Consequently the same two inputs give opposite answers at every grade \(5m^4\) for odd \(m\). In degree 128 the neighbor at \((257,3)\) gives the polynomial \(\delta^5+\delta^7+\delta^9\), on which \(t=3\) suffices. It has a positive bit at every \(5m^8\) for odd \(m\). [Exact low-grade counts and the Jacobi product](HECKE_ARITHMETIC_OF_UNIMODULAR_ODD_ORBIT_BITS.md)

There are also certified one and zero inputs at a grade \(g\) comparable to the growing minimum in the protected split-prime window construction. Equation (1) transports each of those outcomes to \(g m^P\) while keeping the lattice and the mark fixed. Computing a low nonzero coefficient in that construction uses its global ideal orientation. The identity leaves the unrestricted low-coefficient computation and the cumulative odd-count oracle of the general SVP reduction open. [A nonzero native coefficient near the minimum](A_NONZERO_ODD_ORBIT_COEFFICIENT_NEAR_THE_CANONICAL_MINIMUM.md) · [General search reduction](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)

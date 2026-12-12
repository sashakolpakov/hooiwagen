# Recovering a shortest module vector from exact minimum values

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\), \(R=O_K\), and let \(L\) be a full \(R\)-lattice of ring rank \(r\), presented by an integral positive Gram matrix \(G\) and its isometric scalar action. A value oracle returns the exact **squared** minimum. A threshold oracle decides whether the squared minimum is at most a specified integer. There are two reductions for recovering one shortest vector.

* A deterministic reduction uses at most \(\log_2 n\) value queries, over \(K\) and its standard dyadic subfields. Their ring ranks are at most \(\max(r,2)\), and their integer dimensions never increase. For \(r=1\) the first query can be omitted, giving at most \(\log_2 n-1\) calls.
* A reduction keeping \(K\) uses one value query of ring rank \(r\), then polynomially many rank-one threshold queries on a single \(K\)-line. Its additional computation is bounded-error quantum polynomial time, with the quantum step used for integer factorization. The threshold queries can all be padded to ring rank \(r\).

The auxiliary bit lengths and work outside the value or threshold calls are polynomial in the original input length. The reductions allow nonfree modules. Thus a uniform \(n^{O(\log n)}\operatorname{poly}(\ell)\) exact value algorithm on the respective query classes gives the same time bound for exact search. For an integral query Gram, binary search between one and the first basis-vector energy supplies the exact minimum in polynomially many threshold calls. An exact shortest word immediately answers the reverse threshold question. For bounded-error quantum decision, repeat each call and take a majority so that the sum of all call error probabilities is at most one third. This preserves the quasipolynomial time bound. For ordinary lattices, Hu and Pan obtained a rank-preserving one-call search-to-value reduction using positional perturbations. Here the perturbed metric must preserve the scalar isometry. [Hu–Pan, *A New Reduction from Search SVP to Optimization SVP*](https://arxiv.org/abs/1204.2040)

## One value determines a Hermitian matrix and a line

Put \(D=rn\) and \(B=G_{11}\). Rational linear algebra constructs \(L\otimes\mathbb Q\simeq K^r\) by adjoining independent \(K\)-directions from the written basis and taking the first \(n\) scalar powers of each. In this chart write \(x=x(v)\) for \(v\in\mathbb Z^D\). The power-basis coordinates of all entries of \(xx^*\), with \(*\) conjugate transpose, are rational quadratic forms in \(v\). A common positive integer multiplier, including a factor two if needed for the polarizations, supplies integral symmetric matrices \(H_0,\ldots,H_{m-1}\), \(m=nr^2\), and \(h_j(v)=v^{\mathsf T}H_jv\). Each is invariant since \((\zeta x)(\zeta x)^*=xx^*\). Record the multiplier. These constructions have polynomial bit cost.

Compute an integer \(C\ge1\) with \(|h_j(v)|\le Cq(v)\) for every real \(v\), \(q(v)=v^{\mathsf T}Gv\). For example take the ceiling of \(D\max_{j,a,b}|(H_j)_{ab}|\operatorname{tr}(G^{-1})\), raised to one if needed. Set
\[
 b=4BC+1,\quad W=\sum_{j=0}^{m-1} b^jH_j,\quad
 U=C\sum_{j=0}^{m-1}b^j,\quad T=(8B+4)U+1.
\]
Present \(G'=TG+W\) with the original scalar action. The bound
\[
             (T-U)q(v)\le q'(v)\le(T+U)q(v)
\]
proves positivity and globally excludes \(q(v)>2B\) from minimizing \(q'\), by comparison with the first basis vector. Through \(2B\), a gap of at least one in original integral energy contributes at least \(T\), whereas two perturbations differ by at most \(4BU<T\). Hence every \(q'\)-minimizer is an original minimizer. All powers \(b^j\) have polynomial bit length.

Call the value oracle and let \(E=\min_{v\ne0}q'(v)\). The original squared minimum \(\mu\) is the nearest integer to \(E/T\), since a minimizing word has perturbation of magnitude at most \(UB<T/2\). Read \(E-T\mu\) in balanced base \(b\) by taking centered residues and dividing after subtraction. Each digit of a minimizing word has magnitude at most \(CB\), strictly within the digit range. Divide out the common multiplier to obtain the same matrix \(A=xx^*\ne0\) for **every** perturbed minimizer.

Choose \(i\) with \(A_{ii}\ne0\). Set \(a=A_{*,i}/A_{ii}\) and \(h=A_{ii}\). Every realizing vector has the form \(az\) with \(z\bar z=h\), and \(A=haa^*\). Conversely any lattice vector realizing \(A\) has energy \(E\) in \(G'\). Its scalar ratio to a realizing minimizer has \(s\bar s=1\). Invariance gives \(\zeta^*=\bar\zeta\), and rational linearity gives \(s^*=\bar s\) for all field scalars, so this ratio preserves the original metric. The perturbation agrees entry by entry. Saturate \(L\cap Ka\) by integer kernels in the rational chart.

## Deterministic recovery down the conductor tower

After the first query, restrict the **original** metric to \(L\cap Ka\). This rank-one lattice contains an original minimizing vector, so its minimum is still \(\mu\). For an original rank-one input, start with \(L\) directly. While the current field has degree \(d>2\), restrict scalars to its standard subfield of degree \(d/2\). The same lattice now has ring rank two. Apply the preceding value query in that field, saturate the resulting field line, and retain the original metric again. Every retained line contains an original minimizer. When the degree is two, exact binary lattice reduction returns a shortest vector in the inherited metric.

For the bit bound, keep every retained lattice in the first input's integer coordinates and LLL-reduce its basis there using the original Gram. A shortest vector of such a line and its first \(d\) current scalar rotations are rationally independent and all have squared length \(\mu\). Therefore its last successive minimum equals \(\sqrt\mu\). Each LLL basis vector has original squared length at most \(2^{O(d)}\mu\). Its ordinary coordinate squared length is at most this times \(\operatorname{tr}(G^{-1})\) for the original \(G\). Thus all refreshed bases have bit length polynomial in the initial input size. Each next action is obtained from a power, of exponent at most \(n\), of the initial action. Integer kernels, change of field coordinates and Gram computations at each step consequently start from polynomial-bit data; the refresh prevents iterative growth of bit heights. There are only \(\log_2 n-1\) halvings.

## Recovery in the original field

Set \(J=\{z\in K:az\in L\}\), a fractional ideal computed from the saturated line, and \(C_0=(h)/(J\bar J)\). The ideal \(J\) is invertible since \(R\) is maximal. A solution exists, and its integral ideal \(D_z=(z)J^{-1}\) satisfies \(D_z\bar D_z=C_0\). In particular \(C_0\) is integral, \(v_P(D_z)\le v_P(C_0)\), and \(h\) is totally positive. At \(r=1\) one has \(a=1,\ h=x\bar x,\ J=L\) in the field chart.

Factor \(C_0\). Its norm has polynomial bit length by the HNF description. Quantum integer factorization finds the rational primes involved in polynomial time. At odd primes the cyclotomic polynomial is squarefree and finite-field factorization and ideal arithmetic give the prime ideals and valuations. Above two there is one known ramified prime. Verify the product against \(C_0\). The sum of exponents is at most \(\log_2 N(C_0)\). [Shor's integer factorization algorithm](https://arxiv.org/abs/quant-ph/9508027)

Start with the viable ideal \(J'=J\). For each prime \(P\mid C_0\), try successively replacing \(J'\) by \(J'P\), at most \(v_P(C_0)\) times. Test whether \(aJ'P\) with the restricted **perturbed** metric contains a nonzero word through \(E\). Its basis in \(L\) is integral, so its Gram is integral. Every tested word belongs to \(L\), hence success detects equality to \(E\) and its Hermitian matrix must be \(A\). On success keep the replacement. On failure retain \(J'\) and go to the next prime. The accepted ideals are nested; a rejected probe and the next probe at a different prime can be incomparable.

At termination let \(z\) be any surviving solution. At every prime the imposed exponent \(v_P(J'J^{-1})\) equals \(v_P(D_z)\): either the known upper bound was reached, or one extra factor was already impossible for a superset of the terminal solutions. Thus \((z)=J'\) and \(J'\bar J'=(h)\). Apply the deterministic polynomial-time prescribed-generator algorithm of Lenstra and Silverberg to \(J',h\). It returns \(z'\) generating \(J'\) with \(z'\bar z'=h\). Return \(az'\) in the original basis and verify its energy. All generators of this ideal with that absolute square differ by a root of unity by Kronecker's theorem. Other allocations or other Hermitian matrices can give further original minimizers. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

Each trial relative index divides \(N(C_0)\), so all HNF and restricted Gram bit lengths are polynomial. To have ring rank exactly \(r\) in the threshold tests, append \(r-1\) orthogonal copies of the standard coefficient lattice with squared weight \(E+1\). Their nonzero vectors exceed the threshold.

## Exact finite replay

Take \(n=32\), \(P=\ker(f\mapsto f(125)\bmod193)\), and the rank-two chart \((t_1+t_2,t_1+\zeta t_2)\), \(t_1,t_2\in P\), with energy \(\|t_1\|_c^2+\|t_2\|_c^2\). There are 384 original minimizers at energy three. A 722-bit minimum of the explicitly constructed invariant integral Gram recovers the line \(a=(1,\zeta)\) and retains 64 tied phases. The selected allocation has norm 257. One positive and one negative equality query determine the principal solution ideal. Its 64 norm-prescribed generators are precisely the root rotations of one witness.

On the deterministic branch, discarding the first perturbation restores 192 original minimizers on that line. Four subsequent rank-two value queries in field degrees 16, 8, 4 and 2 retain lines of the respective degrees. The final binary lattice has four shortest vectors, which the replay verifies in the original lattice at energy three. The replay simulates the numerical oracles by exact sphere enumeration and checks a prescribed generator by enumerating the terminal ideal. [PARI/GP replay](../code/experiments/invariant_search_to_value.gp)

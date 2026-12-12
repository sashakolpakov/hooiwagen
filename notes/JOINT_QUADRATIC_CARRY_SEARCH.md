# Counting several carry checks on one physical trial

Consider a binary physical trial with a polynomial-size exact verifier. Use Gaussian elimination for its affine constraints. An AND gate has the form \(L_iM_i=E_i\) for three affine readings of the remaining physical and transcript bits. A deterministic circuit has a unique full transcript for each input. Fix its accepting output before counting. If a different encoding admits repeated physical records, account for their multiplicities separately.

For an integral positive definite Gram matrix, the least squared length of a written basis vector bounds the minimum. Cauchy–Schwarz in the inverse Gram metric bounds each lattice coefficient. Encode these ranges in binary and include the digit bounds, nonzero test and true energy threshold in the verifier. Its bit size is polynomial even at large numerical thresholds. A tower arm, an affine hash window or prescribed target must be included if its predicate is needed. For an integer coefficient vector \(z\) and threshold \(B\), the explicit bound is \(|z_i|^2\le B(G^{-1})_{ii}\).

## Discovering a space shared by the quadratic parts

On \(m\) free bits the polar \(A_i(x,y)=Q_i(x+y)+Q_i(x)+Q_i(y)+Q_i(0)\) of each quadratic equation \(Q_i=0\) is alternating. For an integer-linear congruence modulo four, solve the ordinary binary parity first. The next bit of the sum is the sum of pairwise products of the low bits plus the individual second bits, in the binary field. This works for signed coefficients, a constant target and subsequent affine substitutions.

Suppose an unknown subspace \(U\) of codimension at most \(k\) makes the span of the restricted polars have dimension at most \(r\). On a current space \(W\), stop if the restricted span has dimension at most \(r\). Otherwise take \(r+1\) independent current forms and try the radicals in \(W\) of all nonzero sums whose rank is at most twice the remaining depth budget. Recurse with one unit less depth, starting with \(k\).

Write \(k_W=\dim W-\dim(W\cap U)\). One chosen sum \(A\) vanishes on the square of \(W\cap U\) and is nonzero on \(W\). Its rank is at most \(2k_W\) by the matrix in a basis starting with this isotropic subspace. On its radical \(W'\), \(k_{W'}<k_W\). Equality would imply \(W=W'+(W\cap U)\), forcing \(A=0\) on \(W\). A good branch therefore costs at most \(k(k+1)\) dimensions in total and reaches an admissible space within \(k\) steps. The entire search takes \(2^{O((r+1)(k+1))}\) linear-algebra operations up to polynomial factors. Failure excludes the supplied sufficient parameters.

Use every coset of the returned space. Translation preserves the polars. Row-reduce their degree-two parts and impose all resulting affine equations at once. There remain \(s\le r\) quadratics on \(d\) free bits. Their exact simultaneous zero count is
\[
 2^{-s}\sum_{\lambda\in\mathbb F_2^s}\sum_{z\in\mathbb F_2^d}(-1)^{\lambda\cdot Q(z)} .
\]
The inner binary quadratic Gauss sum is polynomial-time computable. Summing a coupled pair in \(uv+uL+vM\) contributes twice the phase of \(LM\). A nonconstant affine phase sums to zero. A physical prefix imposes more affine pins and cannot enlarge the polar span. Discovery plus one count costs \(2^{O(k(k+1)+(r+1)(k+1))}\operatorname{poly}(S)\) in the written input size \(S\). Exact count ratios give a witness or uniform sampling on admitted words. They also prescribe the amplitudes for coherent prefix preparation to charged precision.

On the signed Boolean chart of the degree-eight negacyclic graph for multiplication by \(X+\cdots+X^7\) modulo four, the affine dimension is 8 and the original polar-span dimension is 7. With \((k,r)=(1,1)\) the search visited two spaces and used all four cosets of a codimension-two subspace. It counted all 32 chart records. Physical enumeration verified that count. On a Gaussian module graph, four checks per site have one common carry quadratic after a parity pin. There are eight words of squared length four in the signed chart and 40 unrestricted minima of that length. [Hidden directions](../code/experiments/polar_subspace_search.py) · [Graph and Gauss checks](../code/experiments/quadratic_carry_readout.py)

## Reading a target from the number of gate equations

Consider \(t\) equations \(L_iM_i=E_i\) on \(m\) free bits, with the affine restrictions substituted. Let \(Z\) count satisfying assignments. For each gate its integer indicator times four is
\[
 2+\sum_{a,b\in\mathbb F_2}(-1)^{ab+E_i+aL_i+bM_i}.
\]
This follows by summing in \(b\) first. Expanding all gates gives
\[
 2^{\,2t-m}Z=\sum_{S\subseteq[t]}2^{|S|}G(S).
\]
Gates in \(S\) contributed the constant 2. For every other gate introduce two binary choices \(a_i,b_i\). Impose that the linear part in the physical bits of \(\sum_{i\notin S}(E_i+a_iL_i+b_iM_i)\) vanishes. Summing the physical bits gave zero away from this affine space of choices and \(2^m\) on it. Now \(G(S)\) is the sum of the signs given by the constant part of that expression plus \(\sum_{i\notin S}a_i b_i\). It is one ordinary quadratic Gauss sum, zero on an inconsistent system.

At positive precision \(a\), if \(D=2t-m+a\le0\), the answer is zero modulo \(2^a\). Otherwise compute the right side modulo \(2^D\). Only \(|S|<D\) contributes. Shift by \(m-2t\), using exact division if the shift is negative, to recover \(Z\bmod 2^a\). The cost is
\[
 \operatorname{poly}(S,a)\sum_{j=0}^{\min(t,D-1)}\binom tj .
\]
When \(m>2t\), the same sum directly computes \(Z/2^{m-2t}\) to any requested binary precision by truncating at that precision. At \(m=2t\), one Gauss sum gives parity irrespective of the polar span.

A nonzero absolute count residue yields a witness at the original budget. Try a live gate's first input pinned to each value. Its equation becomes affine. A consistent branch loses at most two dimensions and at least one product. Each additional gate simplified to an affine equation costs at most one dimension and one gate. Thus \(2t-m\) never increases. The two child counts add, so a nonzero parent residue supplies a nonzero child at the same precision. At zero gates solve the affine system. A zero residue alone leaves existence undecided. If a named fiber contains at most \(M\) transcripts, \(2^a>M\) gives its exact count including an exact empty-fiber decision. Charge the number of arms or hash probes and the cost of their acceptance circuits. [Private gate elimination](PRIVATE_GATE_ELIMINATION.md)

For \(n=8,p=17,\omega=6\), an integer-score branch compiled into five live gates on seven free bits had odd count. Twenty-six of the 32 possible subsets sufficed for parity. Two further Gauss sums recovered support \(\{2,5,6\}\). Its squared length three is an unrestricted minimum, since the 16 signed unit residues are distinct and nonzero. Encoding the energy condition explicitly on the same branch required all 512 subsets. [Native transcript replay](../code/experiments/gate_parity_readout.py)

Both criteria can be tried on the actual verifier at every threshold. The bounds still depend on the input polar parameters, gated transcript surplus or count valuation. [Deterministic search at even multiplicity](FRESH_GATE_SEARCH.md)

# Exact shortest-vector search with binary carries on the source Smith equations

Alexander Kolpakov

Let \(C\subset\mathbb Z^D\) be a full lattice with an integral basis, coefficient squared norm \(q(x)=\sum_i x_i^2\), and first nonzero grade \(\mu\). For a specified signed-binary layout of its Smith equations, exact shortest-word search costs
\[
 \operatorname{poly}(S)(4\lceil\sqrt{2D\mu}\rceil+1)^{\rho+2},
 \tag{1}
\]
where \(S\) is the written input length and \(\rho\) is a computable cut rank. This applies directly to fixed-rank dyadic coefficient modules. For arbitrary marked Gram matrices first converted to coefficient form, (1) uses the numerical minimum of the resulting coefficient instance. For \(D=rn\) and fixed \(r\), the strict target \(\exp(O_r(\log^2 n))\operatorname{poly}(S)\) follows when \((\rho+2)\log(2+D\mu)=O_r(\log^2 n+\log S)\), including inputs of arbitrary binary height. [Coefficient reduction](../../COEFFICIENT_REDUCTION.md) · [Joint syndrome search](../../JOINT_SYNDROME_SEARCH.md) · [Sparse syndrome search](SPARSE_SYNDROME_FIRST_MINIMUM.md)

## The simultaneous equalities

Smith normal form gives exact membership as a list of equalities with unknown integer quotients,
\[
            \sum_{i=1}^D a_{ji}x_i=d_j z_j,\qquad 1\le j\le t .
            \tag{2}
\]
Drop invariant factors of one and center each coefficient so that \(|a_{ji}|\le d_j/2\). The matrices and moduli have polynomial binary descriptions. At squared cap \(U\ge1\), put \(K=\lceil\sqrt{DU}\rceil\). Every affordable physical word satisfies
\[
   |x_i|\le\lfloor\sqrt U\rfloor,\qquad |z_j|\le\|x\|_1/2\le K/2 .
\]
Permit \(|z_j|\le K\), charge it zero energy, and set the nonzero flag from physical coordinates alone. A satisfying word uniquely determines all its quotients.

Expand the coefficients of each equality \(a_jx-d_j z_j=0\) in signed binary. Using the ordinary bits of each absolute value with its sign always suffices. Let \(A\) be the stacked digit matrix with physical and quotient columns. Write \(t_h\) for the scalar product of bit row \(h\) in one equation with the full variable tuple. Require \(t_h+c_{h-1}=2c_h\), with incoming carry zero at the first bit and outgoing carry zero at the last. Summing with weights \(2^h\) proves (2). Conversely divisibility by successive powers of two gives unique integral carries for every satisfying tuple. Read the equations consecutively so that only one carry is active. Any partial reading of an original bit row sees at most one quotient and has absolute value at most \(2K\) through the cap. The same bound on carries follows by induction. The number of rows depends on coefficient bit lengths, including the moduli.

## The state and its price

Read bits least significant first within each equation. Before closing a row, introduce in a fixed order the variables whose first nonzero digit occurs there. A free physical column supplies an axis of squared norm one and can also be processed independently for counting. At each event let \(P\) be the introduced columns and \(R'\) the remaining rows, including the current row until it is closed. Define
\[
          \rho=\max_{\rm events}\operatorname{rank}_{\mathbb Q} A[R',P].
\]
Choose an independent spanning set of original rows in each restricted matrix by exact elimination. Store the integer readings on these rows and the current carry. For each such raw state and nonzero flag retain its least partial physical cost and a backpointer.

At a column introduction, reconstruct the old contribution on each next basis row by its precomputed rational linear combination of current basis rows. Add the signed digit times the proposed variable value. Try all values in its allowed interval and charge the physical square once. At a row close, reconstruct its full reading, check parity, advance the carry, and restrict to the remaining rows. Require the last carry of each equality to vanish. Reject if cost, carry or any selected reading exceeds its allowed range. Signed-binary minor bounds give polynomial bit lengths for the rational basis changes. The bound on stored integers uses original rows.

Two prefixes with equal raw state and flag allow the same future assignments at the same incremental cost. Retaining their cheaper representative therefore preserves the exact minimum. At termination read the least cost with nonzero flag and recover a word by backtracking. A complete negative result excludes all positive grades through \(U\). For counting, keep the number of prefixes at each state, flag and grade up to \(U\), at one further polynomial factor in \(U+1\). The number of bits per count is polynomial since there are at most \((2K+1)^{D+t}\) partial assignments.

There are at most \(2(4K+1)^{\rho+1}\) states and flags, and at most \(2K+1\) proposed values per introduction. All events, including failed choices and duplicate updates, cost \(\operatorname{poly}(S)(4K+1)^{\rho+2}\). The layout is independent of \(U\). Doubling from one ends with \(U<2\mu\); completing that minimization returns the true minimum. The number of failed calls is bounded by the bit length of a basis-word norm. This proves (1). Arbitrary Smith moduli require neither factorization nor a common radix. [Primal binary-radix digits](BINARY_RADIX_PRIMAL_DIGITS.md) · [Finite Smith carry check](../../../code/research-audits/dyadic-single-row/check_smith_bit_cut.py)

## Many occupied states at the last empty grade

Fix \(0<\delta<1\) and \(0<\varepsilon<1/10\). For every sufficiently large dyadic \(n\) there is a split-prime unary ideal
\[
 I=\{x\in\mathbb Z[X]/(X^n+1):x(\omega)=0\bmod p\},\qquad
 k=\lfloor n^\delta\rfloor,\qquad
 (1-o(1))k\le\mu(I)\le(2+o(1))k
\]
of polynomial written bit length. For every primitive root \(\omega\) of order \(2n\) modulo this prime and every fixed layout of the above kind on its original physical coordinates, a balanced cut has \(n^{\Omega_{\delta,\varepsilon}(k)}\) distinct **occupied** raw states at \(U=\mu-1\). The layout and choice of equivalent Smith row can depend on the input. The claim covers exhaustive state updates with least-cost dominance and the numerical bounds above. It also covers checks of unrestricted integer extendibility and the independent real suffix-energy tests specified below. [Prime construction and earlier matched-completion theorem](../../LIVE_SPLIT_PRIME_TRELLIS.md)

Put \(Q=(n/k)^k\) and use the cited construction of a prime \(p\equiv1\bmod 2n\) in \([Q,2Q]\). For any specified nonzero difference of binary words of squared length \(O(k)\), the probability of a collision at any primitive root is at most \(n^{O_\delta(1)}/Q\), by resultant divisibility and the prime count in that interval. Apply this estimate at both weights
\[
 h_L=\lfloor(1/2-\varepsilon)k\rfloor,\qquad
 h_R=\lfloor(1/2+2\varepsilon)k\rfloor .
\]
The expected global pair-collision counts over all \(n\) sites are at most \(Q^{-2\varepsilon+o(1)}\) and \(Q^{4\varepsilon+o(1)}\), respectively. Choose \(4\varepsilon<c<1/2-\varepsilon\). With probability tending to one both counts are at most \(Q^c\), and the cited minimum bounds hold at every primitive root. Fix such a prime. The following argument then holds simultaneously over cuts and layouts.

Stop just after introducing a balanced prefix of physical coordinates. The layout determines the physical introduction order, even when bit events and quotient choices intervene. Both parts \(L,R\) have at least \(n/3\) physical sites. The weight-\(h_L\) binary words on \(L\) and weight-\(h_R\) words on \(R\) yield at least \(Q^{1/2-\varepsilon-o(1)}\) and \(Q^{1/2+2\varepsilon-o(1)}\) different syndromes by the binomial counts and the global collision bound. Discarding an \(o(1)\) fraction of either population before taking its syndromes preserves these estimates. Some residue has at least \(Q^{\varepsilon-o(1)}\) representations as a sum of one syndrome from each part. For these pairs choose binary representatives \((x_i,y_i)\) with all left syndromes distinct and all right syndromes distinct. Fix one reference \((x_0,y_0)\). Each \((x_i-x_0,y_i-y_0)\) satisfies the congruence. Replacing its right half by \(y_j-y_0\) violates it for \(i\ne j\). The left squared costs are at most \(2h_L<U\). The full squared costs are at most \(2(h_L+h_R)\) and may exceed \(U\).

Follow the prefix of each full word using its actual integer quotients. Every earlier physical cost is at most \(2h_L\). The full word is ternary with \(\ell_1\) norm at most \(2(h_L+h_R)=O(k)\). Each centered quotient has absolute value at most half this norm. Every partial signed-digit reading and carry along this path has magnitude \(O(k)=o(\sqrt{nU})\). Thus all prefix data satisfy the last-empty-grade numerical bounds. The full word witnesses integer extendibility.

No two such paths have the same raw state at the cut. Otherwise append the second full continuation to the first prefix with the energy check removed. Their equal future readings and carry would make the mismatched word satisfy all integer equalities, contradicting its syndrome. If an earlier least-cost update discarded a prefix, its retained representative with the same state and flag can follow the same continuation of the prefix to the next state at no greater cost. Induction gives every claimed occupied raw state at the balanced cut. Since \(K=\lceil\sqrt{nU}\rceil\) is polynomial, the upper bound on the number of states also implies \(\rho=\Omega_{\delta,\varepsilon}(n^\delta)\) for every such layout.

The same lower bound holds for the [whole-equation residual algorithm](SPARSE_SYNDROME_FIRST_MINIMUM.md#whole-equation-residuals-with-bounded-auxiliary-variables), with any fixed introduction order of physical variables and bounded quotients. At the balanced physical cut, store the exact integer vector obtained by summing the introduced columns times their values. Every matched prefix is live since its genuine full suffix certifies membership of the opposite residual in the unread integer column span. If two prefixes had the same residual, the second suffix would satisfy the equations with the first prefix as well, producing the forbidden mismatched syndrome. Thus the occupied residuals themselves are distinct, independently of any bit representation. The same least-cost argument preserves a representative for each. Interval union and HNF can avoid rejected transitions while still paying for these emitted states.

**Independent real suffix-energy screening.** On the right sites let \(E\) be the real span of the restrictions of the unexpanded physical rows in (2). The prime-index Smith presentation has one nontrivial row. More generally the following proof applies for \(\dim E=o(n)\). For a uniform weight-\(h=h_R\) binary donor on \(m=|R|\) sites, the diagonal second moment is \(h/m\) and the off-diagonal second moment is \(h(h-1)/(m(m-1))\). Consequently
\[
 \mathbb E\|\operatorname{proj}_E y\|^2
    \le h\dim E/m+h^2/m=o(k).
\]
Before taking right syndromes retain only donors with projected squared norm at most \(\varepsilon k/8\). Markov's inequality deletes an \(o(1)\) fraction. Every retained right difference then has projected squared norm at most \(\varepsilon k/2\).

Keep the matched left difference and all the genuine integer quotients, and replace the right difference by \(\operatorname{proj}_E(y_i-y_0)\). Every equality (2) still holds over the reals. All bit rows already closed at the balanced cut had zero physical coefficients on the unintroduced right variables. Their carries remain valid. The subsequent bit equations admit their unique real carries, with final carries zero by (2). The physical squared cost is at most \(2h_L+\varepsilon k/2<U\). The same point extends every earlier prefix within the real cap. Its readings and carries obey the numerical bounds since the energy is through \(U\) and the retained quotients are \(O(k)\).

Thus both the real suffix-energy screen and the separate integer extendibility test pass. Their feasible continuations can differ. A test that minimizes the **integral** suffix energy imposes a stronger joint condition; the lower bound leaves its computational cost open. It also leaves open algorithms that change the physical coordinates or avoid these states entirely.

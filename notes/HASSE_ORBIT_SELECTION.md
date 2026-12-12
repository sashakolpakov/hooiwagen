# One representative of every shortest signed-rotation orbit

Let \(n\ge2\) be a power of two, \(K=\mathbb Q[X]/(X^n+1)\), and \(L\) a full additive lattice in \(K^r\) stable under \(Jx=Xx\). Let \(q\) be a positive definite quadratic form for which \(J\) is an isometry. The construction selects exactly one vector from every signed-rotation orbit on the first positive shell. It uses an additive basis and the integral matrix \(J\), including when \(L\) is nonfree over \(\mathbb Z[X]/(X^n+1)\).

For the native coefficient lattice with one odd split-prime check, the same predicate admits a polynomial-cost transfer for ordinary shell counts, scores, local digit marks and character evaluations. Extracting the native zero coefficient from these evaluations is a separate pricing problem.

## Nilpotent coordinates in an arbitrary additive basis

Put \(N=1+J\) on \(L/2L\). Then \(N^n=0\). The integral identity
\[
  2I=(I+J)(I-J+J^2-\cdots-J^{n-1})
\]
and \(\det(I+J)=2^r\) show that \(L/(I+J)L\) is an \(\mathbb F_2\)-space of dimension \(r\). The determinant follows from the characteristic polynomial \((X^n+1)^r\). Hence \(N\) has \(r\) nilpotent Jordan blocks on the \(nr\)-dimensional binary space. Each has length at most \(n\), so all have length \(n\).

Choose \(e_1,\ldots,e_r\) lifting a basis modulo the image of \(N\). The \(N^a e_j\), \(0\le a<n\), form a basis. Indeed if the span of those chains is \(W\), the choice of generators gives \(L/2L=W+N(L/2L)\). Iterating gives \(L/2L=W\), and there are exactly \(nr\) vectors. All of this is binary Gaussian elimination. Write the class of a vector \(x\) as rows
\[
   b_j(T)=\sum_{a=0}^{n-1} b_{j,a} T^a
       \quad\text{in }\mathbb F_2[T]/T^n.
\]
Here \(J\) multiplies every row by \(1+T\). Each \(b_{j,a}\) is an explicitly computed linear functional of the additive coordinates of \(x\bmod2L\).

Let \(v\) be the least exponent with a nonzero coefficient in any row, or \(n\) for the zero class. For \(v<n\), let \(j_*\) be the first row having \(b_{j_*,v}=1\). Both \(v\) and \(j_*\) are invariant under signed rotation. Choose any fixed integral lift \(\ell_{j,v}\) of each coefficient functional. For instance, use its binary input-basis row as a row of zeros and ones over the integers.

## The canonical predicate

Accept \(x\) when \(v<n/2\) and its pivot row satisfies
\[
        b_{j_*,\,v+2^i}=0\quad(0\le i<\log_2 n),
        \qquad \ell_{j_*,v}(x)\equiv 1\pmod4 .
\]
The largest exponent tested is \(v+n/2<n\).

To see why every minimum is covered, suppose a shortest nonzero \(x\) and \(J^k x\) agree modulo \(2L\) for \(0<k<n\). Then both \((x+J^k x)/2\) and \((x-J^k x)/2\) belong to \(L\). Both are nonzero because \(X^k\ne\pm1\) in \(K\). Their squared lengths sum to \(q(x)\) by the parallelogram identity, contradicting minimality. In particular \(v\ge n/2\) is impossible, since \((1+T)^{n/2}=1+T^{n/2}\) would fix all the rows modulo \(T^n\).

On any orbit with \(v<n/2\), rotation by \(J^{2^i}\) toggles the bit at \(v+2^i\) in the pivot row and preserves every smaller bit. This follows by multiplying \(b_{j_*}\) by \(1+T^{2^i}\). Choose or omit these rotations in order of increasing \(i\). At each step exactly one choice makes the next bit zero. This gives exactly one exponent modulo \(n\). The two remaining lifts of that exponent modulo \(2n\) give opposite vectors, since \(J^n=-I\). The pivot lift has odd value on either vector, so exactly one value is \(1\bmod4\). This proves uniqueness. The test applies to every vector with \(v<n/2\), regardless of its energy.

## Ordinary coefficient transfers on the native input

Take \(P=\{x\in\mathbb Z^n:\sum_i x_i\omega^i=0\bmod p\}\), where \(p\) is odd and \(\omega\) has order \(2n\). The inclusion identifies \(P/2P\) with \(\mathbb Z^n/2\mathbb Z^n\) because the index \(p\) is odd. Use the single row \(b(T)=\sum_i (x_i\bmod2)(1+T)^i\). Its Hasse coefficient at \(a\) is \(\sum_i\binom ia x_i\bmod2\); here and below \(\binom ia=0\) for \(i<a\). An integral lift of the pivot is \(\ell_v(x)=\sum_i\binom iv x_i\).

For each \(0\le v<n/2\), impose \((1+X)^v\mid\sum (x_i\bmod2)X^i\) in the binary coefficient ring. Keep the \(\log_2 n\) phase bits as an additive mask and \(\ell_v\bmod4\) as one additional residue. A zero mask and pivot residue one distinguish the exact valuation and canonical sign. These registers have \(4n\) joint values. The repeated-root constraint itself does not require \(2^v\) states.

For completeness, at a node of length \(2h\) write its binary polynomial as \(a+X^h b=(a+b)+(1+X)^h b\), with both halves of degree \(<h\). If the required cutoff \(u<h\), combine each paired bit by XOR and keep cutoff \(u\) on the child of length \(h\). If \(u\ge h\), require paired bits equal, retain either common bit, and use cutoff \(u-h\). Sum the weights of all compatible local splits. Every complete digit choice contributes once. This proves the counting recurrence in any commutative semiring, including characteristic two.

Digit weights may track bounded energy, a possibly asymmetric score, local bit marks and a multiplicative evaluation of an additive integer lift. For example a digit \(c\) at site \(i\) contributes energy \(c^2\), score \(w_i c\), the relevant Hasse and pivot residues, and weight \(\alpha^{a_i c}\) for a unit \(\alpha\) in the evaluation ring. At a merge add energies and scores, combine residues in their groups, and multiply ring weights. A fixed Boolean monomial mark on an encoded word can be imposed by restricting the digits at its specified sites. Truncated additive moments can use polynomial-valued weights, with their degree charged. The degree and modulus of the evaluation arithmetic are also charged.

If the energy cap is \(B\), the entire score register has at most \(H\) values across all partial sums, and a mark uses \(m\) states, each local table has \(O(n(B+1)Hm)\) states, including its current binary bit. Direct pairwise merging for the \(O(n)\) nodes and \(n/2\) possible valuations takes \(O(n^2[n(B+1)Hm]^2)\) ring operations, in addition to initializing the digit tables. Integer counts have \(O(n\log(2+B))\) bits. No register indexed by the numerical native prime is needed for these evaluations. In arbitrary invariant metrics the additive-basis predicate still has polynomial bit cost. The local coefficient transfer here assumes the native separable metric and marks.

## Exact replay

Run the [replay](../code/experiments/hasse_orbit_selection.py) from the repository root with `python3 experiments/hasse_orbit_selection.py --nonfree-data experiments`. It uses only the Python standard library.

The native replay compares the count and one integer-lift character evaluation on **every** nonempty ordinary slice, indexed by valuation, energy, a coordinate-dependent signed score and a local binary mark. Its independent enumerator shifts the entire integer polynomial to \(1+T\) by Horner's rule, tests the native congruence directly and partitions the full first shell by actual signed rotations.

| \(n\) | \(p\) | \(\omega\) | Words through cap | Nonempty slices checked | Minimum | Minimum words | Selected |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 17 | 2 | 137 | 12 | 5 | 8 | 1 |
| 8 | 17 | 3 | 577 | 24 | 3 | 32 | 2 |
| 8 | 337 | 191 | 6,865 | 164 | 6 | 16 | 1 |
| 16 | 257 | 136 | 4,993 | 41 | 3 | 32 | 1 |

For the degree-32 nonfree rank-one case, the optional replay reads the published additive-basis action, Gram matrix and previously certified list of 1,024 shortest vectors. It constructs the nilpotent basis over \(\mathbb F_2\), verifies energy three on all 1,024 words, and partitions them using the integral action. Exactly 16 representatives pass the test; all have valuation zero. Completeness of this particular input list comes from its existing minimum certificate. Canonicalization controls orbit multiplicity, while full worst-case shortest-vector search still requires a minimum-sensitive selection operation.

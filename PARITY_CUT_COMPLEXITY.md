# Charging successive parity cuts at arbitrary metric height

The [native parity readout](ISOLATED_SHELL_READOUT.md) gives two input-computable tests at a score. A small affine space can be enumerated, and a circuit with sufficient Walsh correlation can be measured to obtain a word. This note gives the corresponding bit-cost accounting for arbitrary integral lattice metrics. It also describes how to enforce all previously obtained affine cuts without multiplying their branching factors.

## Encoding a threshold query

Give the lattice by a $\mathbb Z$-basis and its integral positive definite Gram matrix $G$ of dimension $N$. This includes a nonfree cyclotomic module given in an additive basis. Rational metrics can be cleared by a common positive denominator of polynomial bit length. Set $U=\min_i G_{ii}$. A lattice basis vector attains that upper bound. For every word of energy at most $U$ its coefficient vector satisfies

$$
                |x_i|\le \sqrt{U(G^{-1})_{ii}} .
$$

This follows by applying Cauchy–Schwarz to the $i$-th coordinate functional in the $G$ metric. Compute integer upper bounds by exact rational arithmetic and encode the range of each coordinate injectively using shifted binary digits. Determinant bounds give polynomial written bit length for the inverse, the coordinate bounds, and the total number $D$ of bits. For a threshold $E\le U$, a polynomial-size Boolean circuit tests digit ranges, $x\ne0$ and $x^\mathsf T Gx\le E$. This calculation uses $\log U$ in its bit complexity. Given a nonempty feasible set of encodings, independent integer weights from a power-of-two interval of size at least $4D$ and less than $8D$ isolate a unique least-score word with probability at least $3/4$: at most one value of a coordinate weight ties minimum lines of binary slopes zero and one. All scores are between zero and $8D^2$.

## A product with the original integer compatibility

Use bounded fan-in gates with deterministic output wires, and require the final output to be one. For every wire make a binary choice of its value. For every gate separately choose one locally valid tuple of input and output bits. For each occurrence of a wire in a gate, create one discrepancy $d_i$ equal to the chosen wire value minus the value at that gate pin. Handle fixed bits by restricting their choices. Include all wire occurrences, including fan-out and repeated inputs. If there are $m$ occurrences, form the integer

$$
                      V=\sum_{i=0}^{m-1}3^i d_i .
$$

Each discrepancy lies in $\{-1,0,1\}$. The sign of the largest nonzero term cannot be canceled by the smaller ones, so $V=0$ exactly when every pin agrees with its wire. Deterministic gate evaluation then gives one consistent record per accepting witness. In particular, no free auxiliary multiplicity can cancel a witness in characteristic two.

Each local choice contributes additively to $V$. Multiply the sums of monomials for the wire and gate factors. A wire factor has at most two terms, and a two-input Boolean gate has at most four locally valid tuples. Score and mask marks apply only to the actual witness bits. The score range is polynomial; one parity bit suffices for a given mask. At any field point the transferred product costs polynomial time in the circuit size, score range and field degree, since $\log(1+|V|)=O(m)$. The construction covers the whole Cartesian product of local choices in this evaluation.

Let $H=(3^m-1)/2$. Apply the integer-lift readout directly with target zero and an auxiliary odd group order exceeding $2H$, or acquire the full affine space from a random field evaluation of degree $O(m+D+\log(1/\delta))$. This gives polynomial preprocessing per score and polynomial per-mask circuit cost in the chosen rank budget even when $U$ is numerically exponential. Neither cost includes enumeration of the local records. The number of odd reciprocal pairs of inconsistent records and the rank of their binary encoding vectors are separate quantities. Circuit factorization gives no small bound on either.

## Enforcing cuts without multiplying list sizes

Fix the score at which the actual winner is isolated. The original encoding of that word belongs to every affine cut computed for this same feasible set and score, on their joint correctness event. Intersect the cuts by binary elimination. If their intersection is empty at another score, that score can be skipped as a singleton search. For a nonempty affine space use an injective parametrization $z=z_0+Ty$ over $\mathbb F_2$. Its independent columns give one $y$ for each surviving encoding $z$.

At the next cut compile the original validity circuit **from the original input** with this affine substitution and the original score condition. Computing all resulting XORs takes $O(D^2)$ extra gates. Local records are again unique at the origin. Applying the affine readout with encodings $(1,y)$ yields a constraint on the remaining parameters of the same isolated witness. Intersect the leading-one section and compose the two affine parametrizations. Store just the updated affine basis and origin. Rebuilding each time bounds every circuit size by a polynomial in the original bit size. A strict reduction of the affine dimension can occur at most $D$ times. Distinct cuts at the same singleton do not create separate histories.

For a supplied quasipolynomial-time menu of presentations per step, try all its presentations. A verified word ends the search. Otherwise use any computed proper affine cut retaining the singleton. The remaining words can be checked exhaustively once the dimension is polylogarithmic in the input size. A fixed number of capped Walsh trials may also be used at every presentation. An inverse-quasipolynomial correlation at one tried presentation suffices with amplification. At a nonisolating score, no inference about an individual witness is needed; physical verification still applies.

This proves a total quasipolynomial cost under a precise progress hypothesis: with inverse-quasipolynomial probability over the scores, at a true singleton the resulting menu and cut rule must produce a word, an affordable final space, sufficient correlation, or a strict dimension drop at each visited stage. Choosing an arbitrary proper cut requires the hypothesis to cover the subsequent states of that rule. A bound applying only to a favorable, unknown sequence does not pay for finding that sequence.

For optimization at unrestricted metric height, binary-search integral thresholds between zero and $U$. Success must be established at every nonempty threshold queried, since isolating the first shell alone does not control a search over $\log U$ threshold decisions. Verification gives one-sided soundness. Amplify threshold success and the finite-field space acquisition across the polynomial number of levels and the capped number of presentations. The native coefficient case has the alternative numerical shell scan through $B=n$ when $p<2^n$.

The unpaid step in this formulation is the progress hypothesis. An affine space can retain its full dimension at a nonequivalent presentation, even when its origin is a singleton. General verification circuits justify the bit accounting. Any claim that the available tower presentations force progress still needs a property of those presentations on lattice inputs.

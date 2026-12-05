# Joining short conductor lanes with certified residue cuts

Let \(n\) be dyadic, let \(\omega\in\mathbb F_p\) have order \(2n\), and let \(P\) be the coefficient lattice of words satisfying \(f(\omega)=0\). We seek a nonzero word through a prescribed integral squared-energy cap \(B\). The construction below also permits written lane grades or digit restrictions when a named lift can be checked against them.

## Short lifts at named lane addresses

Choose a dyadic \(m\mid n\) with \((9B)^m\le p^2\). Set \(d=n/m\) and \(\rho=\omega^d\). Write
\[
 f(X)=\sum_{j=0}^{d-1} X^j f_j(X^d),\qquad
 r_j=\omega^j f_j(\rho),\qquad
 q(f)=\sum_j q(f_j).
\]
The original congruence is \(\sum_j r_j=0\). For each named address \((j,e,r)\), the degree-\(m\) ideal defined by evaluation at \(\rho\) has index \(p\). Its normalized determinant minimum is \(p^{1/m}\) by semistability under irreducible negacyclic rotation. The same value lower-bounds its shortest length by Hadamard applied to the \(m\) independent rotations of any nonzero element. Thus the named coset contains at most one word of length at most \(\sqrt B\), and Theorem B(a) finds it if present because \(3\sqrt B\le p^{1/m}\). Test its energy \(e\), lane constraints and original residue exactly. A returned word outside the required cap or a failed search constitutes a no-lift report at the decoder's charged error probability. Amplify the decoder for the complete planned probe budget. The decoder is used on one coset per probe. [Named subfield decoder and hypotheses](MIDPOINT_DISPLACEMENT_APERTURE.md)

When \(B\) is polynomial, \(p\ge 2^{n/4}\), and \(n\) is sufficiently large, the largest eligible dyadic \(m\) has \(d=O(1+\log B)\). The lane radius condition serves both the uniqueness and decoder calls. Outside that parameter range the costs below are explicit in \(d\).

## Cheap shadows and a small joint integer program

For each lane grade and each selected nonzero modular multiplier \(t\), write a union of at most \(K\) finite arithmetic progressions containing every attainable raw score in that lift. The raw score uses integer representatives of the coefficients of \(t r_j\). Shadows with one progression per attainable grade can always be computed in polynomial bit work in \(n,B,\log p\). At each typed prefix and grade keep the least and greatest score and the gcd of all score differences. For a union of translated child supports, the new gcd is the gcd of the child gcds and the differences between their translated least scores. The extrema and this gcd give the claimed progression. More detailed shadows, or exact attained support, can come from coefficient transfers. Every shadow must preserve all genuine words in its grade. [Weighted progression closure](NATIVE_WEIGHTED_PROGRESSION_CLOSURE.md)

Normalize a term \(a+h[0,L)\) in any gauge. When \(p\nmid h\), retain the first \(\min(L,p)\) indices, which have the same residue support and no local duplicates. When \(p\mid h\), there is just one residue. Local multiplicities are unnecessary for the join. Enumerate the grade splits through \(B\) and a term from each gauge for each lane. The unknowns are the shared lane residues \(0\le r_j<p\), the term indices \(u_{jt}\), and integer wrap variables. The constraints are
\[
 a_{jt}+h_{jt}u_{jt}=t r_j+p v_{jt},\qquad
 \sum_j r_j=pw,
\]
with the term's bounds on \(u_{jt}\) and the selected positive total energy. Singleton terms use the corresponding named scalar constraint. There are \(O(d(1+L_g))\) integer variables with \(L_g\) gauges per lane. Fixed-dimensional integer programming prices each term tuple in polynomial bit length with a dimension factor \(2^{\operatorname{poly}(d(1+L_g))}\). There are at most \((B+1)^d K^{dL_g}\) term tuples before cuts. The same join allows a prescribed original target in place of zero.

An empty join certifies absence. A joined tuple of named addresses is immediately tested by the original lane decoders. If all lifts exist, putting them into their original slots gives a genuine word with precisely that grade and original residue. This step never requires a table of all lane residues. It is distinct from guessing a promising shared key and postselecting on it.

## Charge the false rounds by an unknown fractional cover

When a joined tuple is false, test **every** lane and delete every certified bad address \((j,e,r)\) from its matching grade shadows. On a normalized term a deleted residue removes at most one index, found by a modular inverse or the singleton test. A term with \(u\) deleted indices becomes at most \(u+1\) terms. The joins can then be recomputed. A failed address is never tested twice and no genuine word is lost.

Consider the initial false tuples, after fixing the grades included in the search. A bad address is an address a named lift rules out. Give bad addresses hypothetical nonnegative weights so that the bad addresses of each false tuple have total weight at least one. If the entire weighting has mass \(H\), the algorithm makes at most \(\lfloor H\rfloor\) false rounds. The verified bad-address sets from different rounds are disjoint. Each must spend at least one unit of that hypothetical mass. In particular, any ordinary cover of size \(H\) suffices. Neither the weighting nor the cover is input to the algorithm. Conversely, a transcript of \(t\) false rounds is a packing certificate that any such cover has mass at least \(t\).

Through \(H\) false rounds, there are at most \(dH\) address deletions. The number of terms on a grade and gauge is at most \(K(1+dH)\). Charge one full rebuilt term scan per round and at most \(d\) decoder calls per returned tuple. For listing, enumerate distinct address tuples within each term combination by bounded lexicographic integer feasibility, cache repeated tuples across combinations, and charge repeated appearances by the number of term combinations. Each genuine address tuple specifies one physical word. The decision algorithm stops at its first genuine word, or certifies emptiness when every surviving integer program is infeasible. A declared resource limit can instead return the accumulated certified cuts. The theorem gives quasipolynomial total cost when \(B\) is polynomial, \(d(1+L_g)\) is polylogarithmic, and \(K,H\) are quasipolynomial. No all-input bound on \(H\) is known.

## Prepare the genuine sublevel from the same cuts

The same cover bound holds after adding any constraint depending on the address tuple. Such constraints can only remove initial false tuples. In particular, pack \(u=\sum_j p^j r_j\). The named-radius uniqueness makes this an injective key on genuine words through the cap. A binary prefix of this key is an integer interval. A further affine hash test \(a u+b\bmod Q\in[0,w)\), for an auxiliary prime \(Q>p^d\), adds just one integer wrap variable to the joint program. The coefficients have polynomial bit length. Each such query can therefore decide exact physical occupancy within the same false-round budget; a query beyond the budget reports overflow instead of treating it as empty.

For a prefix with \(N>0\) genuine keys, let \(a,b\) be independent uniform elements of \(\mathbb F_Q\), including \(a=0\). Distinct keys have pairwise independent uniform hash values. Set \(\theta=w/Q\). The probability \(P_w\) of a physically occupied hash window satisfies
\[
 N\theta-\tbinom N2\theta^2\le P_w\le N\theta .
\]
To obtain relative error \(\epsilon\), choose \(Q>100p^d/\epsilon\), scan dyadic widths, and estimate all occupancy probabilities to additive \(c\epsilon^2\) for a sufficiently small absolute \(c\). Take the first width with estimated occupancy at least \(\epsilon/16\). There is a dyadic width with \(N\theta\in[\epsilon/8,\epsilon/4]\), so the selected width is no larger than this one and has \(N\theta\ge\epsilon/32\). The occupancy estimate divided by \(\theta\) gives the desired relative estimate. An unwindowed occupancy query handles zero. This uses polynomially many interval queries in \(\log Q,1/\epsilon\) and the log inverse failure probability. No positive native mass for a raw proposal is required.

Fix a common sufficiently amplified hash tape over all binary prefixes of the packed key. A union bound uses the bit length of the key in the log failure factor. Use relative errors \(O(\delta/\log(p^d+1))\) and prepare the key by the corresponding successive conditional count rotations. This gives a normalized state within \(O(\delta)\) of uniform on genuine keys. Empty prefixes have exactly zero weight, except for the independently charged decoder error. The original word is recovered by the \(d\) named lifts and the key is erased by reevaluating its lane residues from that word. Amplify reversible decision calls for the aggregate circuit error. This argument prices the initial physical state under the same cover promise even when there are exponentially many admitted words. A least-shell state follows by first locating the smallest occupied cap. All lower-cap and prefix tests inherit the cover for a single upper cap if they use the same original shadows and keep just the selected grades.

## Exact physical replays

The finite replay uses complete attained lane terms, then also widens one degree-eight lane to a single gcd hull per grade. It uses a bounded bit-vector solver for that small join and exhausts only each named low-dimensional lane for the lift. An independent two-half enumeration verifies the complete native outputs through each input-derived cap. At \(n=8,p=337\), the tightened chart retains all 16 shortest words at grade 6. Its 975 initial false tuples reduce to 455 one-address exclusions. At \(n=16,p=47809\), a separate finite join visits 206,082 pairs of lane addresses and recovers all 32 shortest words at grade 8 from the strict improvement of the input LLL cap 9. That replay measures the finite pair join. The bounded-error quantum lift and the hash-based state preparation are proved above and have no circuit timing in these replays. [Replay](experiments/multilane_native_join.py)

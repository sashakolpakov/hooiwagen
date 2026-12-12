# Learning a shared label from the two graded children

The two children can constrain a common label through binary polynomial identities on its coordinates. The algorithm computes those identities from physical digits and grade splits. At a named parent it intersects the space furnished by the left child with the translated inverse space furnished by the right. A rank test can then return every possible shared label even when the intersection of the ordinary affine spans has high dimension. Recursive verification gives exact physical counts. [Executable replay](../code/experiments/joined_character_shell.py)

## A factor-free representation for integer scores

Let the additive score of a word be an integer in \([-H,H]\). Use distinct small odd primes \(q_j\) until their product \(Q\) exceeds \(2H\). In the product of binary algebras

\[
          \mathcal A=\prod_j \mathbb F_2[X_j]/(X_j^{q_j}-1)
\]

encode a score \(s\) by \(z(s)=(X_j^{s\bmod q_j})_j\). The bit coordinates in each block contain one nonzero entry. Multiplication adds scores and inversion negates them. To test a proposed bit string, require one nonzero entry in every block and read its score modulo \(Q\) by CRT. Two attainable full scores in the stated range agree exactly if their encodings agree. The small primes can be found by sieving or trial division.

The ambient bit dimension \(r=\sum q_j\) is \(O((1+\log(2+H))^2)\). For an elementary size bound, the central binomial coefficient \(\binom{2m}{m}\) divides \(\operatorname{lcm}(1,\ldots,2m)\). At each prime its valuation counts at most one carry per power of the prime up to \(2m\). This gives a base-two logarithm of at least \(2m-\log_2(2m+1)\) for the least common multiple. Removing the prime two and all powers beyond the first costs \(O(\sqrt{m}\log(2m))\) further bits, since each prime at most \(\sqrt{2m}\) accounts for at most \(\log_2(2m)\) such bits. Taking \(m=O(1+\log(2+H))\) therefore suffices.

For a prime check on centered native weights \(a_i\equiv\omega^i\pmod p\), through squared energy \(B\) use

\[
      H=\max_i|a_i|\min(B,\lfloor\sqrt{nB}\rfloor).
\]

Search the named parent scores \(kp\) in this range, optionally tightening \(H\) for each grade. There are \(O(1+\min(B,\sqrt{nB}))\) choices. No trial word at the tested grade can be counted at two of them. The same binary algebra handles a compiled exact bounded integer equality with a known target. Its operation counts below include the number of grades and the available digit choices. Large binary numerical bounds on grades need a separate price.

Another encoding is \(z(s)=\xi^s\) in a binary field containing a supplied element \(\xi\) of order \(p\). Here a single target suffices for the original prime check. Solve using field elements throughout. Products and inverses, followed by the physical leaf checks, require no discrete logarithms. Its cost includes the field dimension and construction. The integer CRT version applies without an order assumption on two modulo \(p\).

## Grade tables with actual representatives

Represent the encoding in \(r\) binary coordinates. Write \(\Phi_d(z)\) for the \(D=\sum_{j=0}^{\min(d,r)}\binom rj\) squarefree bit monomials of degrees at most \(d\), including the constant one. At each node and grade store bases of two homogeneous spans,

\[
    \operatorname{span}_{\mathbb F_2}\{\Phi_d(z(s))\},\qquad
    \operatorname{span}_{\mathbb F_2}\{\Phi_d(z(-s))\},
\]

over the actual words in that grade. Store one attained group element for every basis row. The positive and negative tables can be computed separately. This matters for an encoding in which inversion is nonlinear on its ambient bit space.

Every coordinate of the algebra product is bilinear in the coordinates of its operands. A degree-\(d\) bit monomial on a product therefore has degree at most \(d\) in *each* operand. Repeated variables reduce by \(x_i^2=x_i\). Consequently the vector \(\Phi_d(uv)\) is a bilinear function of the two feature vectors on the realizable set. To form the parent table, multiply actual representatives from both child bases at every compatible grade split, evaluate their features, and retain independent rows. Expanding in the child bases proves that the resulting span is exact. Each pair furnishing a new row comes from genuine physical child words. With \(N\) nodes this takes at most \(2N(B+1)^2D^2\) representative pairs and polynomial work in \(D,r\) per pair, in addition to pricing the leaves.

## A named target and an exhaustive local rank test

At a requested group element \(c\), fix a grade split. Form the common binary linear subspace \(W\) of the positive left features and the right features at \(c\,z(-s_R)\). Multiplication by fixed \(c\) is linear on algebra coordinates, so this second span is computed by translating the stored negative representatives. Every compatible left reading \(z\) has \(\Phi_d(z)\in W\). Keeping the constant monomial permits empty affine intersections to be recognized when all rows have constant coordinate zero.

Let \(\pi\) retain the coordinates of degree strictly below \(d\). Suppose \(\pi|_W\) is injective. For the bit \(z_i=b\), intersect the live subspace with the equations

\[
        w_{S\cup\{i\}}=b\,w_S,\qquad |S|<d .
\]

Discard a subspace on which \(w_\varnothing=1\) is impossible. The two sons before discarding intersect only in zero. Indeed their common vector has all the lower degree coordinates zero and belongs to \(W\). At every depth the sum of live ranks is therefore at most \(\dim W\). Trying the two bit values in turn enumerates all possible bit strings in \(O(r(1+\dim W))\) binary elimination calls. Once all bits are pinned, the equations and \(w_\varnothing=1\) force \(w=\Phi_d(z)\) by induction on the monomial degree.

An input-diagnosed number of additional bit splits suffices more generally. Start with \(K=\ker(\pi|_W)\). An assignment to bit \(i\) imposes the same equations \(w_{S\cup\{i\}}=0\) on \(K\) for either bit value. Choose the bit that removes the most dimensions of \(K\), update \(K\), and repeat until it vanishes. If \(K\ne0\), some nonzero top-degree coordinate supplies such a bit. The resulting \(b\) bits are chosen before any of their values. After trying their at most \(2^b\) assignments, the injective-projection bound applies to every surviving subspace. A preset limit on \(b\) reports an unresolved join if exceeded. This condition is sufficient, and the greedy bit choice need not minimize \(b\).

Decode each candidate into a valid group element \(z\), then recurse at \(z\) and \(cz^{-1}\) on the original left and right children. Include empty and failed subcalls. Each pair of actual words has one split and one left label. Summing the products of the recursive counts thus gives the exact count at the parent. The same recursion can rank and unrank by accumulating split and label counts, and taking the ordinary mixed radix of the two child indices. A uniform index, reversible unranking and inverse ranking give a normalized state on the occupied grade, with the usual precision cost of preparing a uniform integer register.

For tree depth \(h\) and maximum admitted preliminary bit count \(b\), a direct call-tree bound per named target is

\[
       [2(B+1)2^b\max(1,D)]^{O(1+h)}\operatorname{poly}(r,D,B).
\]

The factor two accounts for both child calls. Add the initial table construction, all requested grades and all root targets. Thus for a native polynomial grade bound, logarithmic depth and polylogarithmic \(d,b\), the checked guard gives a quasipolynomial algorithm. It can succeed at a node even when its first-degree left and right affine spaces coincide. No bound on these guards for every dense native prime is known.

### Acquiring an adaptive bit order

Let \(S_i^b\) be the pin equations above. In a live space \(U\), discard any son \(U\cap S_i^b\) with identically zero constant coordinate. Replace \(U\) by the sum of its remaining sons for bit \(i\), and sweep all unfixed bits until stable. Every actual feature vector survives each replacement. There are at most \(\dim U\) strict dimension drops. The resulting operation preserves inclusions: live sons of a smaller space belong to live sons of a larger space, and repeated full sweeps preserve that property.

At a split, apply the same reduction to each son, discarding empty ones. Call the split free if there is at most one live son or the two reduced sons intersect in zero. Their ranks then sum to at most the parent rank. This property persists under further pinning. Greedily use any free bit. When none is available, try every remaining bit as a paid choice, and both values. With a budget of \(b\) paid choices, the work per joined space is \((2r)^b\operatorname{poly}(r,D)\). At a frontier reached through free splits the sum of ranks is at most its initial value; a paid choice over all bits multiplies that bound by at most \(2r\). Deduplicate keys reached in different orders.

If a genuine key has even one order requiring at most \(b\) paid choices along its path, this search reaches it. Extra greedy pins only restrict the spaces in its original order. When forced to pay, try the earliest unprocessed bit in that order. After skipping already processed bits, the current space lies in the original one; any split free there would remain free here. For an exact count or an emptiness certificate, stop a paid node as complete when **one** bit choice has complete results for **both** values. A complete adaptive tree of budget \(b\), if one exists, remains complete under extra greedy restrictions by the same inclusion argument. If no such tree is certified, individually recovered keys may still give verified physical witnesses. An unresolved branch precludes an exact negative conclusion from that search alone.

The normalization test can change the budget by an unbounded amount. For degree two take actual binary point sets \(L=\{(x,0):x\in\mathbb F_2^k\}\) and \(R=\{0\}\cup\{(x,1):x\in\mathbb F_2^k\}\). Their common feature space has every linear coordinate zero: on the right the product of the last bit with each earlier bit equals that earlier bit, while on the left these products vanish. Every pure quadratic coordinate among the first \(k\) bits belongs to the common space by summing the four corners of a coordinate square in each parallel plane. The static top-degree kernel test needs at least \(k-1\) of the first bits. The adaptive normalization permits only zero at every bit and returns the sole shared point with no paid choice. This example concerns the local feature test; the native replay below uses the static rule.

### Acquiring unknown linear readings before branching

The same split permits arbitrary binary linear readings \(\ell(z)=\sum_i a_i z_i\). For value \(b\), impose \(\sum_i a_i w_{S\cup\{i\}}=b w_S\) for \(|S|<d\). On the top-degree kernel \(K=\ker(\pi|_W)\) the right side vanishes for either value; call the left-hand map \(C_a\). Suppose \(k\ge1\) unknown linear readings have joint kernel zero on \(K\). On every remaining kernel \(K'\subset K\) some one of these maps has rank at least \(\dim K'/k\). For uniform \(a\), \(C_{a+v}=C_a+C_v\), and \(a+v\) is also uniform. Subadditivity of rank therefore gives \(\mathbb E_a\operatorname{rank}(C_a|_{K'})\ge\dim K'/(2k)\). Draw readings and intersect their kernels before choosing any values. After \(t\) independent draws the expected remaining dimension is at most \(D\exp(-t/(2k))\). Thus \(t=\lceil2k\log(2D)\rceil\) succeeds with probability at least one half. Success is checked by exact elimination. On success enumerate the \(2^t=D^{O(k)}\) values and apply the injective projection test. At a written work cap an unsuccessful acquisition leaves a join unresolved. This prices a hidden small family of global parities without supplying its directions or a minimizing label.

## Native checks

For \(n=8,p=337,\omega=191\), both methods return counts \(0,0,0,0,0,16\) on grades one through six. The root carry is unknown on the raw integer run. The CRT uses \(3,5,7,11,13\), with product 15,015 and score bound 888. At most five raw root scores occur in a grade. The degree-two feature space has 781 coordinates in the CRT run and 232 in the field run. In neither run were preliminary bit assignments needed.

| Operation | Raw CRT | Native character in \(\mathbb F_{2^{21}}\) |
|---|---:|---:|
| Child basis pairs tested | 592 | 592 |
| Named target calls | 126 | 114 |
| Grade splits tested | 357 | 287 |
| Bit branches tested | 6,494 | 3,448 |
| Candidate left keys across all splits | 84 | 84 |
| Largest common quadratic rank | 4 | 8 |

At the raw zero target, grade split \(3+3\) has homogeneous first-degree intersection rank 24 and quadratic intersection rank zero. At the native zero target its first-degree intersection has full rank 22 and the quadratic intersection again has rank zero. The raw run returns \((0,2,-1,0,0,-1,0,0)\) at six. Both encodings rank and unrank every one of the 16 first-shell words. A separate original-prime residue DP audits the results *after* acquisition and does use explicit residues. With \((8,257,2)\) the integer CRT method also returns 16 words at energy five after excluding all smaller positive grades.

On the mixed degree-sixteen input \(p=1153,\omega=194\), the integer CRT run excludes grades one through three and ranks and unranks all 32 minima at four. The zero raw target at split \(2+2\) has first-degree rank 35, quadratic rank 20 and 20 candidates. Across the complete run it tests 4,134 basis pairs, 491 splits, 211 candidate keys and 16,062 bit branches, with no preliminary bits. On \((16,65537,2)\) it independently returns all 32 minima at five and excludes the lower grades, again using no preliminary bits.

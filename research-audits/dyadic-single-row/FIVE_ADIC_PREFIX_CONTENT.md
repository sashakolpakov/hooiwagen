# Gaussian divisibility along a fixed-five unitary path

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), \(i=\zeta_{2n}^{n/2}\), and \(\lambda_\pm=2\pm i\). Let \(L=\{(x,y)\in R^2:y=Hx\bmod QR\}\) for dyadic \(Q\), with its ordinary coefficient squared norm \(q\). The primes \(\lambda_+R,\lambda_-R\) above five have residue field size \(5^{n/2}\). Every shortest \(w\) of \(L\) is primitive at both primes. If a Gaussian prime above five divides both coordinates, division stays in \(L\), because that prime is a unit modulo \(Q\), and divides the squared norm by five.

Consider a written two-track path with prefixes \(V_j\in{\rm SU}_2(R[1/5])\), \(1\le j\le l\), each gate of denominator dividing five. Let \(h_j\) be the least nonnegative integer for which \(A_j=5^{h_j}V_j\) is integral. For a nonzero \(w\) primitive at both places let \(c_{j,\pm}\) be the minimum of the two coordinate valuations of \(A_jw\) at \(\lambda_\pm\). One can compute **all simultaneous tuples** \((c_{j,+},c_{j,-})_{j\le l}\) occurring on such vectors in \(L\). There are at most
\[
                         \left(1+\sum_{j=1}^l2h_j\right)^2
\]
tuples, and the list takes deterministic time polynomial in \(n,l\) and the written bit length. The guarantee includes an unknown shortest word. [Fixed-five transport and gate matrices](FIXED_FIVE_UNITARY_TRANSPORT.md)

## Acquiring all prefixes together

The entries of \(A_j\) have the form \(a,b,-\bar b,\bar a\). If they all vanished at one prime above five, they would vanish at the conjugate prime as well, contradicting minimality of \(h_j>0\). Since \(\det A_j=5^{2h_j}\), the two local Smith exponents are \(0,2h_j\). For \(h_j=0\) the matrix is invertible and both contents are zero.

Work at one of the two primes, denoted \(\lambda\). For \(1\le k\le2h_j\), the event \(c_j\ge k\) says that the primitive projective residue of \(w\) modulo \(\lambda^k\) is **one specified point** of \(\mathbb P^1(R/\lambda^kR)\). Indeed the kernel of \(A_j\bmod\lambda^k\) is a free direct-summand line. A unit entry yields a primitive generator by elimination. The Smith exponents also give \(c_j\le2h_j\) for every primitive \(w\).

As conditions on the full local projective direction, any two such residues are disjoint or one contains the other. The containment test reduces the deeper point to the shallower precision. Equivalently the determinant of two primitive representatives must vanish to that precision. Retain all distinct residues in a rooted tree, including every predecessor. Each direction has a unique deepest tree node containing it. That node determines every \(c_j\) by the greatest \(k\) attained for that prefix, with zero if none is attained. A node yields a possible tuple precisely when at least one of its immediate projective extensions is absent from the tree. At the root there are \(5^{n/2}+1\) such choices. At every other node there are \(5^{n/2}\), since an affine projective coordinate acquires one digit. This counts the nonempty regions without scanning the residue field. A witness for a missing extension can be found by trying at most one more symbol than the number of occupied children, in a power-basis ordering of the field. The root also has the point at infinity.

There are at most \(1+\sum_j2h_j\) nodes at each prime. Arbitrary local choices at the two primes occur together in \(L\), by CRT with the dyadic condition. This proves the product bound and its coverage. Ring arithmetic at precision \(k\) uses integer normal forms or arithmetic in \(R/\lambda^k R\), whose order has \(O(nk)\) bits. Here \(h_j\le j\), and the integral numerator matrices have polynomial bit length by unitarity. These costs include duplicate nodes and absent branches. A CRT witness supplies the specified contents without a bound on its physical length.

For a proposed tuple and prefix put \(s=\lambda_+^{c_{j,+}}\lambda_-^{c_{j,-}}\). Integer normal form computes the full lattice
\[
                    M_{j,s}=s^{-1}\big(A_jL\cap sR^2\big).
\]
The inverse map \(A_j^{-1}s\) sends it into \(L\), and the forward squared-norm multiplier is \(5^{2h_j-c_{j,+}-c_{j,-}}\). If the tuple belongs to a shortest word, *every* minimum of this lattice maps to an original minimum. Requiring divisibility at other prefixes in the same tuple amounts to more linear preimages and intersections in \(L\). These operations price the candidate lattice and the back-map. The cost of minimizing on it remains to be paid.

## When Gaussian division can shorten a word

Write \(F(w)=w_1\bar w_1+w_2\bar w_2\) and \(\nu=v_{\lambda_+}(F(w))=v_{\lambda_-}(F(w))\). For any prefix,
\[
 F(A_jw)=5^{2h_j}F(w),\qquad c_{j,+}+c_{j,-}\le2h_j+\nu .
\]
Indeed \(s\) divides both coordinates of \(A_jw\) and \(s\bar s=5^{c_{j,+}+c_{j,-}}\). The greatest possible squared-norm improvement factor at any prefix is therefore at most \(5^\nu\). A strict improvement requires \(5\mid F(w)\) in \(R\). This necessary condition holds for any exact unitary over \(R[1/5]\), including one chosen from the whole input.

If \(h_j>0\) and \(\nu=0\), at least one of \(c_{j,+},c_{j,-}\) is zero. To see this, identify the residue fields by conjugation and write \(B,C\) for the two reductions of \(A_j\). Both have rank one. From \(A_j A_j^*=5^{2h_j}I\) one gets \(BC^{\mathsf T}=0\), so \(\ker B=(\ker C)^\perp\) for the residue-field dot product. Simultaneous positive contents would put the two residues of \(w\) on these perpendicular lines and give \(F(w)=0\bmod\lambda_+\). Consequently equality in physical length at a positive-denominator prefix requires one content to reach the full \(2h_j\). The projective tree includes both possible local tests.

For an explicit unbounded-grade input take the ordinary integer slope \(a=1+5\cdot2^k\), \(k\ge1\), and any dyadic \(Q>1+a^2\). The graph splits into coefficient sites. At each site \((1,a)\) is primitive, and its determinant with any independent word is a nonzero multiple of \(Q\). Every such word therefore has length at least \(Q/\sqrt{1+a^2}>\sqrt{1+a^2}\). The full first shell consists of one occupied site with vector \(\pm(1,a)\). For every winner \(F(w)=1+a^2\equiv2\bmod5\). No choice of fixed-five unitary path and subsequent common Gaussian divisions strictly lowers its squared grade. This family has an elementary planar minimum. Equal-grade transports and optimizations using other features of the joint lattice remain possible.

## All fixed track ranks

Let \(m\) be fixed, \(V_j\in{\rm SU}_m(R[1/5])\), and \(A_j=5^{h_j}V_j\) as above. The source may be any full \(R\)-submodule of \(R^m\) of dyadic index, including the one-row systematic graph. A shortest word is primitive at both primes above five, by the same division argument. At either prime, a primitive word has \(c_j\le2h_j\), because the integral adjoint sends \(A_jw\) to \(5^{2h_j}w\). Set \(E=\max(1,2\max_j h_j)\), taking \(E=1\) for an empty path.

At one prime \(\lambda\), for every row \(r\) of \(A_j\) and every \(1\le k\le2h_j\) record the predicate \(r w\in\lambda^k R\). Add the \(m\) coordinate tests \(w_i\in\lambda R\). There are \(T=m(1+\sum_j2h_j)\) predicates. They all descend to the finite group \(G=(R/\lambda^ER)^m\). Every intersection equals the intersection of **at most \(m\)** of those predicates. To prove this, localize at \(\lambda\), with DVR \(O\). For a chosen subfamily form the row lattice
\[
                    D=O^m+\sum_{(r,k)}O\,\lambda^{-k}r .
\]
Its simultaneous tests on \(w\in O^m\) are exactly \(u w\in O\) for all \(u\in D\). The lattice \(D\) is free of rank \(m\). In \(D/\lambda D\) choose a basis from the given row generators, including the coordinate basis of \(O^m\). Nakayama's lemma makes these representatives generators of \(D\). Keeping the ambient coordinate basis for free leaves at most \(m\) selected predicates. Away from \(\lambda\) every row was integral, so the local equivalence also holds in \(G\).

Enumerate the row subsets of size at most \(m\) and deduplicate their intersections. This gives the whole family of distinct intersection subgroups \(W\) of \(G\), including \(G\). A point's exact truth pattern is determined by the smallest listed subgroup containing it. A test is true precisely when its subgroup contains that smallest subgroup. Compute the population of every such pattern in increasing order of subgroup size by subtracting from \(|W|\) the populations already assigned to strict subgroups of \(W\) in the list. Discard zero populations and patterns on which all coordinate tests are true. On each remaining pattern, \(c_j\) is the largest \(k\) for which all corresponding row tests pass, or zero if there is none. Pair the two lists by CRT and deduplicate the output tuples. This takes \((T+1)^{O(m)}\) operations of polynomial bit cost and counts every pattern before deciding which contents it yields.

For the bit bound, the extension at five is unramified. Each residue field has degree \(f=n/2\), \(5/\lambda\) is a local unit, and \(|G|=5^{fmE}\). For each intersection the integral preimage \(\widetilde W\subseteq R^m\) is obtained by integer normal form on the equations \(r w=\lambda^k z\). It contains \(\lambda^E R^m\), giving \(|W|=|G|/[R^m:\widetilde W]\). Normal forms also test equality and inclusion. The ambient integer dimension is \(mn\), with at most \(m\) additional ring variables per enumerated intersection. The powers of \(\lambda\) and entries of \(A_j\) have polynomial bit length since \(E\le\max(1,2l)\). Counts have at most \(O(fmE)\) bits.

If explicit residues are desired, compute Smith coordinates of \(G\). Its nontrivial cyclic factors have order \(5^E\) by unramifiedness. Fix the \(fmE\) base-five digits successively, starting with the low digit of each coordinate. At a digit prefix defining an affine congruence class \(C\), repeat the same subtraction with \(|W\cap C|\) in place of \(|W|\). Each initial count is an affine congruence count by integer normal form, and the partition by smallest *original* subgroup remains valid after intersection with \(C\). At least one of five extensions keeps the requested pattern populated. A final CRT lift meets the dyadic source condition by taking zero modulo an integer annihilating \(R^m/L\). This supplies a witness of unrestricted grade. The normalization and inverse map for a candidate lattice use the same scalar \(s\) and norm multiplier as in two tracks.

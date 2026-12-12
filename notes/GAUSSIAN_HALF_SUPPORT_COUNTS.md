# Two projected counts for an unshifted native half

Let \(n=2m\) be a power of two, let \(\omega\) have order \(2n\) at the original odd prime \(p\), and write \(\sigma(f)=f(\omega)\bmod p\). Use squared coefficient energy. Write \(Jf=Xf\bmod(X^n+1)\) and \(i_p=\omega^m\), so \(i_p^2=-1\). Every physical word is \(f=x+J^m y\) for unique words \(x,y\) on the first \(m\) positions. The halves are orthogonal, and their native test is
\[
                       \sigma(x)+i_p\sigma(y)=0.
\]
Thus the two halves come from copies of a single physical source, related by the fixed quarter turn on native labels.

## Count occupied orientations of a common quotient

At any written cap on the half source, let \(A\subset\mathbb F_p^\times\) be its set of attained nonzero labels. Assume the source is closed under sign. Group labels first as antipodal pairs \(C_2(r)=\{r,-r\}\), then as four-element orbits \(C_4(r)=\{r,-r,i_pr,-i_pr\}\). For every interval or bit prefix \(P\) of a fixed injective \(C_4\)-orbit tag, define
\[
\begin{aligned}
 u(P)&=\#\{\text{occupied }C_2\text{ labels whose }C_4\text{ tag lies in }P\},\\
 v(P)&=\#\{\text{occupied }C_4\text{ labels whose tag lies in }P\}.
\end{aligned}
\]
These are two distinct-output prices from the same physical half. In the first price each antipodal pair is counted once, including when many physical half words have that pair. In the second price each entire orbit is counted once. Each occupied orbit contributes one or two to \(u\) and one to \(v\). Hence
\[
 u(P)-v(P)=\#\{\text{occupied orbits in }P\text{ with both antipodal pairs occupied}\}. \tag{1}
\]
Any such orbit gives a genuine mixed pair. Choose labels \(r,i_p r\), take an attained lift of each and adjust both signs if needed. Then \(\sigma(x)+i_p\sigma(y)=0\).

When the two prices are affordable, one occupied double tag takes \(O(\log p)\) price calls by binary prefix descent. If there are \(D\) double tags, enumeration takes \(O((D+1)\log p)\) calls. Exact prefix differences also allow exact rank and unrank on all double tags and a uniform digital state over those tags. One can attach an original representative using any paid deterministic named-label decoder. If the same projected price is available after pinning ordinary physical digits, it also supplies a named lift. Fix the tag and its required orientation, then try the allowed values of each successive digit. The restricted first projected count is zero or one and retains its occupancy meaning after sign symmetry is broken by the pins. Align the returned half by a final signed rotation. A uniform state over all physical lifts requires their actual multiplicities.

The same idea works with two weighted projection fingerprints over a finite auxiliary field. Replace each term in each distinct count by \(z^{\operatorname{tag}}\), using the same \(C_4\) tag in both projections and applying the same prefix restriction. The difference is the polynomial consisting of the double tags, each with coefficient one in every characteristic. Use independent random \(z\) in an extension field of size larger than the largest tag times a sufficiently large polynomial in the query budget and inverse error. The univariate root bound yields a simultaneous high-probability zero test for all queries on any descent path. Finding one occupied key then needs no bound on \(D\) and no lower bound on the density of double tags in the original half. Every leaf is checked using both physical lifts and the original energy.

## Enforce the original joint budget before descent

Fix an integer total cap \(B\) and an integer height cap \(H\) on each coefficient. Let
\[
                              h=\left\lfloor\frac{B+H^2}{2}\right\rfloor .
\]
Any native word through these caps has a signed rotation whose two contiguous halves are both through \(h\). For a word of energy \(E\), its cyclic \(m\)-site window energies \(a_j\) satisfy \(a_{j+m}=E-a_j\). Consecutive window energies differ in absolute value by at most \(H^2\). Along a crossing of \(E/2\), one endpoint is at distance at most \(H^2/2\), giving the result. Signed rotation preserves both caps and native membership.

Assign the two \(C_2\) orientations of each \(C_4\) tag canonical bits 0 and 1. For each \(a\) in \([\max(0,B-h),\min(h,B)]\), filter the one half source by energy at most \(a\) on orientation 0 and at most \(\min(h,B-a)\) on orientation 1. The filter remains sign symmetric. Apply (1) to this filtered source. Every double tag now gives a genuine pair of total energy at most \(B\). Conversely a rotated minimum through \(B,H\) has a compatible grade split. A further rotation by \(J^m\) interchanges the two halves up to sign if the half in orientation 0 must come first. A zero-labeled nonzero half is handled by a separate named-key test with a nonzero physical flag. In a native word with one zero-labeled half, both labels vanish, so a nonzero half supplies a valid pure witness. This permits exact decision through \(B\) over the height menu \(1\le H\le\lfloor\sqrt B\rfloor\) whenever the single-half prices and the named lifts are paid. The menu cost is numerical in \(B\). The ungraded common-cap form remains available when one intends to enumerate a measured small set of tags and compare their true costs afterward.

## Use Gaussian coordinates for the tag

Compute a generator \(\pi=a+bi\) of the Gaussian ideal \((p,i-i_p)\) by Gaussian Euclidean gcd. Its norm is \(p\). For each residue \(r\), the pair
\[
                     w(r)=\bigl(\operatorname{ctr}_p(a r),
                                  \operatorname{ctr}_p(-b r)\bigr)
\]
is the pair of integer coordinates of \(p\) times the representative of \(r/\pi\) in the centered unit square. The centered representatives have no boundary ties since \(p\) is odd. Multiplication by \(i_p\) rotates this pair by a quarter turn. For nonzero \(r\), neither coordinate vanishes because \(a,b\) are nonzero modulo \(p\). Rotate the pair into the positive quadrant to choose the orbit tag. The two antipodal orientations are distinguished by the sign of the unrotated coordinate product. The order used for prefix descent can be ordinary packed integer order or interleaved binary digits of the two positive coordinates.

The Gaussian tag has one exact inverse in the positive quadrant. If its first coordinate is \(s\), that label is \(a^{-1}s\bmod p\). The other occupied antipodal orientation can be queried at \(i_p a^{-1}s\).

On a raw additive half-score graph, the change to Gaussian coordinates adds two integer wrap variables. A quadrant and prefix fix constant-dimensional linear restrictions on the two centered coordinates. This keeps the geometric part of the test small. Distinct support projection still has to be charged. For example, a small deterministic automaton recognizing the signed Gaussian output language through a given energy makes both prices explicit. Use interleaved absolute coordinate bits and two sign bits. Quarter turns permute the two coordinates and signs. Take the constant-size product of the rotated automata and impose the quadrant and bit prefix. Weighted path sums on this output automaton give the optional polynomial fingerprints. Many different physical half words can map to the same label. A small nondeterministic graph of physical words alone gives no exact count on that projected support.

## The folded count on a stable subfield

A similar fold uses the parity decomposition \(R=F\oplus XF\), \(F=\mathbb Z[X^2]\). If the half-source has a coefficient energy and digit-height cap, signs and multiplication by \(X^2\) preserve it. Its attained nonzero labels are therefore invariant under \(H=\langle\omega^2\rangle\), of order \(n\). The group \(G=\langle\omega\rangle\) has order \(2n\), and each \(G\)-coset splits into two \(H\)-cosets. Both must be occupied to obtain a mixed word \(u+Xv\) of native residue zero. The quotient tags are the entirely explicit field values \(r^n\) for an \(H\)-coset and \(r^{2n}\) for the \(G\)-coset. The two orientations over the latter are opposites in the former. The analogue of (1) is the difference of the distinct counts of \(r^n\) and \(r^{2n}\), with the same \(r^{2n}\) prefix restrictions and the same tag exponents in both fingerprints.

Here the two grade caps are \(a\) and \(B-a\), with all integer \(a\) tried. The contiguous balancing argument concerns a different physical layout. For the stable subfield, swapping slots by \(J\) interchanges their roles up to multiplication by \(X^2\) on one of them. Consequently an orientation convention can be fixed before processing all grade splits. A named double tag gives at most \(2n\) original label roots by factoring \(T^{2n}-\operatorname{tag}\) over \(\mathbb F_p\); a single lift from each occupied \(H\)-coset supplies the other lifts in that coset by signed rotations. Independent exact labels may also be probed directly.

The proof extends to any tower edge where the half source is stable under a finite residue subgroup \(H\) containing \(-1\), the two physical lanes are disjoint equal-metric copies, and the known multiplier \(\lambda\) between their native labels satisfies \(\lambda^2\in H\) and \(\lambda\notin H\). Then the fold from \(H\) to \(H\cup\lambda H\) has two orientations at every full tag. The required output-support pricing depends on the actual nonlinear tag map and the physical half source.

## What a nearly prime-independent payload cannot do

Consider a one-read proposal of a literal physical payload \(Z\) and its frame or pivot choice, with law \(Q_p\) depending on the actual input prime and root. Suppose each named \(z\) has at most \(K\) possible nonzero integral completions through energy \(B\). The allowed completion set for that fixed \(z\) is determined independently of the prime, though the decoder may use all input bits to select a completion. Examples are single scalar or Gaussian-coordinate pivots with bounded digits in a named frame. Put \(L=\sum_z \sup_p Q_p(z)\). If the input is chosen uniformly from \(M\) primes \(p\ge 2^{n/4}\) of the native hard interval, the average one-read success is at most
\[
                         \frac{2K\log_2(B)\,L}{M}.                       \tag{2}
\]
Indeed an affordable nonzero fixed word has nonzero cyclotomic norm at most \(B^{n/2}\) by Parseval and arithmetic-geometric mean. Its vanishing modulo an original split prime implies that prime divides the norm, uniformly over the chosen root. There are at most \(2\log_2 B\) such prime divisors. Thus each payload can have a successful bounded completion for at most \(2K\log_2 B\) primes. Sum first over each fixed payload and upper bound its occurrence probability at each of those primes by \(\sup_p Q_p(z)\).

If the two physical halves are sampled independently, \(L\) is at most the product of their two corresponding sums. Conditioning on a finite frame menu costs its size if no better domination bound is available. If the full physical proposal depends on at most \(d\) bits of the prime before completion, then \(L\le2^d\). The same bound applies to general p-dependent proposals with a common dominating probability law \(Q_p\le L_0Q_0\), taking \(L\le L_0\). In the hard interval \(M=2^{n/4-o(n)}\), polynomially many pivot completions and subexponential \(L\) leave exponentially small average mass. This limits exact completion of a weakly p-dependent physical payload. Correlated inputs may have large joint \(L\) even when the two marginal laws are each independent of the prime. The estimate concerns the probability of a diagonal test of the proposed physical payload.

## Exact native controls

The [companion replay](../code/experiments/gaussian_half_support.py) explicitly constructs half catalogues to check the oracle identity. All construction scans are reported.

| Input | Height | Half records | Ungraded \(C_2\) | Ungraded \(C_4\) | Ungraded doubles | Graded double tags | Projected count calls |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(n=16,p=47809,B=8\) | 1 | 1,697 | 848 | 845 | 3 | 3 | 350 |
| \(n=16,p=47809,B=8\) | 2 | 6,865 | 3,272 | 3,033 | 239 | 8 | 942 |
| \(n=128,p=6394600193,B=5\) | 1 | 341,505 | 170,472 | 170,462 | 10 | 10 | 2,500 |

The degree-16 input restores exactly 32 shortest words at energy eight, independently checked by a full contiguous half join through energy eight. The degree-128 input restores exactly 256 shortest words at energy five. A separate pinned-support join checks all ternary grades through five, and the only possible remaining digit patterns through five are one double digit or a double digit and one unit. Their absence is checked directly in the audit. The finite run verifies the cost of the descent after the half catalogues are built. Uniformly affordable support fingerprints on unrestricted dense native half sources remain open.

The stable parity arm on the same degree-16 input scans 21,697 half records. The ungraded source has 1,174 occupied smaller cosets and 944 folded cosets. The nine graded arms have just one live tag, found in 82 projected count queries. Restoring its signed rotation orbit reproduces all 32 independently audited minima.

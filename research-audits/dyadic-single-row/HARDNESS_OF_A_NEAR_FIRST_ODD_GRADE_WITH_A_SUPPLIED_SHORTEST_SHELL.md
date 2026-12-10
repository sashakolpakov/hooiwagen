# A hard odd grade just above a supplied shortest shell

At an unbounded sequence of dyadic degrees \(N\), exact cover by triples has a bounded-error polynomial-time nonadaptive oracle reduction to either of two questions on integral unimodular cyclotomic marked lattices of **fixed ring rank**. The reduction supplies an even grade \(m\), all \(2N\) ordinary first words at \(m\), and an odd \(G\). On the joint construction event, including every negative test,
\[
  1<G/m=1+O(1/\log N),\qquad \mu_{\rm odd}\in\{G,G+2\}.
\]
One may ask whether \(\mu_{\rm odd}=G\), or ask just for \(r(G)/(2N)\bmod2\), where \(r(G)\) is the raw number of words of squared grade \(G\). The coefficients, the normalized parity and the empty smaller odd prefix refer to the unchanged emitted metric. Consequently a strict quasipolynomial solver for either promised interface would give a bounded-error quasipolynomial algorithm for NP. The ordinary first shell of each query is constructed explicitly. Its computation alone does not decide the source problem.

## The exact-cover coordinates

Let \(R_d=\mathbb Z[X]/(X^d+1)\) and \(q_0\) be squared coefficient length. Use the unmasked X3C specialization of Liu–Feng–Pan. The input has \(s\) triples and \(3h\) ground elements. It gives dyadic \(d\), nonzero \(a\in R_d\), target \(t\in R_d\), and a squared threshold \(\Delta\). The whole set of \(u\in R_d\) with \(q_0(au-t)\le\Delta\) consists of one Boolean polynomial with \(h\) ones for each exact cover. Every one has distance exactly \(\Delta\); every other multiplier has distance at least \(\Delta+4\). The supports are the distinct exponents \(2\alpha_i\) in their Lemma 3.4, and an exact cover selects \(h\) triples. Their formulas (5)–(7) give polynomial **numerical** \(d,\Delta,\|a\|_1,\|t\|_1\) for this incidence matrix. [Liu–Feng–Pan, Lemma 3.4 and Theorems 3.5–3.6](https://arxiv.org/html/2608.23828v2#S3.SS2)

Take \(K=h+1\). Choose a polynomial integer
\[
 d_0\ge 16+d+s+h+K\Delta+\|a\|_1+\|t\|_1.
\]
Let \(e\) be the least power of two above \(\max(e_0,d_0^8)\), where \(e_0\) is a fixed sufficiently large constant. Set \(k=e,\ N=ke,\ l=\log_2(2k),\ S=2^{\lceil(\log_2 e)/4\rceil}\). The terminology “block” refers to the \(k\) coefficient indices congruent to a fixed residue modulo \(e\). Embed \(R_d\) isometrically in \(R=R_N\) by \(X\mapsto X^{N/d}\). The \(N/d\) packets are orthogonal, and multiplication by either lower element preserves each packet. Define
\[
 L_0=2S(h+K\Delta),\quad W=L_0+2S+1,\quad G=e+W+L_0,\quad
 m=2\left\lfloor {e\over2}(1-10/l)\right\rfloor .
\]
Here \(L_0+W=O(e^{3/8})\), \(S\ge e^{1/4}\), \(W\ge S\) and \(G+2=O(e)\). These constants give the claimed ratio at \(m\ge e/2\).

In three integral tracks with variables \(u,z,v\in R\) use the physical squared grade
\[
 {\cal Q}=2S q_0(u)+2SK q_0(au-tz)+Wq_0(z)+q_0(v).                 \tag{1}
\]
Impose the marked dyadic equation
\[
 v=(1+X+\cdots+X^{e-1})z
          \quad\bmod (2,X^e+1).
                                                                    \tag{2}
\]
This quotient is \(\mathbb F_2[X]/(X^e+1)\). The equation can be written as a single equation modulo \(2R\) by multiplying the difference by \((1+X)^{N-e}\). Thus the parity in each block is the augmentation of \(z\bmod2\), and \(q_0(v)\) is even since \(e\) is even. If (1) is odd, \(q_0(z)\) is odd and \(q_0(v)\ge e\). When \(q_0(z)\ge3\), the grade is at least \(e+3W>G+2\). Each remaining tag is a signed root of unity. Dividing all variables by that root preserves every homogeneous condition and every grade.

At \(z=1\), \(q_0(v)=e\) exactly for the
\[
                         F=(2k)^e
\]
words with one signed coefficient in each block. A solution at grade at most \(G\) requires that the packet of \(u\) containing the target be one of the lower exact-cover words: the gap \(4K>h\) excludes every other lower multiplier. A true lower word has \(q_0(u)=h\) and \(q_0(au-t)=\Delta\). All other packets have nonnegative cost and must vanish at equality. The least possible odd grade is consequently at least \(G\), and before adding the new split equation the pairs at the normalized tag \(z=1\) of grade \(G\) number \(FZ\), with \(Z\) the number of covers. No cover or element of that set is given to the reduction.

## One split projection and the smaller homogeneous shell

For a trial dyadic integer \(Q\) sample a uniform prime \(p=1\bmod 2N\) in \([Q,2Q]\) and a primitive \(2N\)-th root \(\omega\bmod p\). Write \(P=(p,X-\omega)\). Draw independent uniform \(b,c\in\mathbb F_p\) and impose
\[
                         v(P)+b u(P)+c z(P)=0.                       \tag{3}
\]
For any nonzero integer polynomial \(w\in R\) of squared grade at most a fixed polynomial in \(N\), AM–GM in the coefficient-normalized embedding gives
\[
                1\le |N_{K_N/\mathbb Q}(w)|\le q_0(w)^{N/2}.
\]
Thus the probability that \(w(P)=0\) is at most \(T_N/Q\) for one fixed polynomial \(T_N\) in \(N\), uniformly at all the scales below. Indeed there are \(O(N\log N/\log Q)\) such large rational prime divisors, whereas the progression in the interval contains \(\gg Q/(N\log Q)\) primes. The latter follows from Siegel–Walfisz since \(2N=O((\log Q)^2)\). It holds for all sufficiently large \(N\); a fixed finite range of input sizes can be handled by exhaustive source search. For the polynomial-time algorithm one can use the effective progression result for dyadic modulus cited below, or truncate rejection at a polynomial bound and charge failure. Primality testing, primitive-root sampling and all evaluations have polynomial bit cost. Increase \(T_N\) to cover \(1/p\), all constant-factor union bounds, and the differences of two competing words. [One-site probability and effective prime supply](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)

For a fixed nonzero triple of (1) through \(m\), its probability of passing (3) is at most \(T_N/Q\). If at least one of \(u,z\) is nonzero at the place, one uniform coefficient gives probability \(1/p\). If both vanish there but at least one is a nonzero written word, charge its norm divisors. If both are the zero word, the only test is \(v(P)=0\) and \(v\ne0\). To count the triples, drop (2) and the nonnegative \(au-tz\) term. For \(q_0(v)\le m\) the Lee norm is at most \(m\), so there are at most
\[
 2^m{N+m\choose m}\le(16k)^m,\qquad
             \log_2(16k)^m=(l+3)m\le e(l-7).
\]
Here \(e/2\le m\le e\), \(N=e^2\), and the usual binomial bound gives the constant 16. Each of \(u,z\) has at most \(e^{3/4}\) occupied coordinates, all of absolute size at most \(e\), giving \(\exp(O(e^{3/4}\log N))\) choices for both. For large \(e\) this costs at most \(2^e\). At every trial below \(Q\ge F=2^{el}\), so with failure at most \(T_N 2^{-6e}\) there is **no** nonzero triple through \(m\). This proof neither assumes that the signed words in the odd blocks are independent after evaluation nor pays for their enumeration.

For two distinct source pairs \((u,v),(u',v')\) at \(z=1\), the probability of the same value \(-v(P)-bu(P)\) before drawing \(c\) is at most \(T_N/Q\). This uses the same bound on a nonzero difference and a uniform \(b\) if \(u-u'\) is nonzero at \(P\). For large \(N\) one may set \(T_N=N^8\): the norm count times the reciprocal progression density is \(O(N^2\log N)\) throughout these intervals. Here \(N\) is dyadic, so \(T_N\) is also dyadic. Test the \(s+1\) scales
\[
                        Q_i=8T_N F\,2^i,\quad 0\le i\le s .
\]
If \(Z>0\) take \(i=\lceil\log_2 Z\rceil\). Each of the \(FZ\) orientations is unique in its bucket with probability at least \(1-FZ T_N/Q_i\ge7/8\). Conditional on the prime, root and \(b\), \(c\) is uniform. Thus the probability of hitting a singleton at this scale is at least \((7/8)FZ/(2Q_i)\ge7/(256T_N)\). General buckets of odd size also suffice for the parity oracle. There is no scan through the prime, and \(\log p=O(e\log e+s+\log N)=o(N)\). Repeat independently \(O(T_N)\) times at every scale, choosing the implied constant to give failure below \(1/12\). For \(Z=0\) there are no qualifying words for any (3). The response is the OR over all calls. For occupancy alone a second-moment argument at one scale also suffices; the displayed schedule establishes both versions directly.

## The physical output and its two possible odd minima

Add a free cubic sentinel of even weight \(m\) and a second of odd weight \(G+2\), independently of (2) and (3). Their weights and the weights in (1) are positive polynomial numerical integers. Use a fixed number of ordinary cubic tracks for each weight. For example, keep one original copy of a variable and force further copies to be its multiples with squared coefficients summing to its weight minus one. For \(au-tz\) add a copy of this expression and use the same construction. The reading (2), the one-site reading (3), and polynomial-norm equalities forcing these graphs are ring-linear. The cubic ambient is integral unimodular. The one-site exact graph and all-denominator padding theorem realize the entire required ball through \(G+2\) by a fixed-rank integral unimodular marked lattice. Use a separate broad split prime of \(\Theta(N)\) bits to enforce the literal graph. The product of both primes and their reciprocal places, together with the fixed dyadic precision for (2), has norm \(\exp(O(N))\). All local odd prime calculations are polynomial in their bit lengths, including rejected draws, and the padding rank is fixed independently of \(N,s\) and the particular covers. A joint good padding class and a single graph prime suffice for all trials: the literals and their physical cap are fixed before (3). At the extra split place the same paired-factor injection and CRT insert (3). If needed, zeros are added to give the same number of local rows at each place. The random good-class and broad-prime losses are \(\exp(-\Omega(N))\). [Literal one-site graph](AN_EXACT_GRAPH_AT_ONE_SPLIT_PLACE_ON_THE_ORIGINAL_CAP.md) · [Dyadic completion](ONE_COPY_MARKED_COMPLETION_OF_DYADIC_CONGRUENCE_BALLS.md) · [Planted cubic weights](PLANTED_CUBIC_SPONSORS_AND_A_BIT_AT_TWICE_A_SUPPLIED_MINIMUM.md)

On the simultaneous good events, the first shell in every trial consists exactly of the \(2N\) roots in the even sentinel, with their prescribed copies, at grade \(m\). Normal-form arithmetic writes every one in the actual output basis. Its next grades are even. All nonsentinel odd words cost at least \(G\) and the independent odd sentinel gives a word at \(G+2\). At \(G\) any word must be a nonsentinel odd of this exact grade with the other tracks zero. Each solution to (3) at normalized tag \(z=1\) yields precisely \(2N\) raw words by scalar rotation, with a unique normalization. Thus any positive parity oracle output implies \(Z>0\), and an isolated bucket at a good scale forces that bit to be one. For a NO input every tested grade is absent. The polynomial union over unsuccessful scale trials, prime rejection truncations if used, and all geometric failures can jointly cost less than \(1/6\) for large inputs. Repeated isolation gives bounded-error completeness and soundness on the original input. The oracle may answer arbitrarily on a rare failed promise; its prescribed running time is charged there. Deterministic preprocessing and sampling with polynomial timeouts give a bounded polynomial work schedule. An odd word is present by construction independently of the source answer on every good trial.

## Size of the supplied minimum and a finite check

The choice \(k=e\) gives \(m=\Theta(\sqrt N)\). More generally keep the choice of \(e\) from the source and let \(k\le e\) be any computable dyadic parameter with \(l=\log_2(2k)\ge32\). All counting estimates persist. Indeed \(N=ke\le e^2\), \(e/2\le m\le e\), and \(N/m\le2k\). Thus the \((16k)^m\) bound and the \(o(e)\) loss from \(u,z\) hold uniformly. The hash primes have \(\log p=O(e\log(2k)+s+\log N)=O(N)\); \(2N=O((\log Q_i)^2)\) and the graph-planting prime can always be chosen beyond every hash interval. The relative excess is \(O(1/\log(2k)+e^{-5/8})\), at a known minimum of order \(N/k\).

For example, choosing \(k\) within a factor of two of \(e^\alpha\) with any fixed \(0<\alpha\le1\) gives \(m=\Theta(N^{1/(1+\alpha)})\) and a \(1+O_\alpha(1/\log N)\) window. Choosing \(k\) within a factor of two of \((\log e)^b\) for fixed \(b>0\) gives \(m=\Theta(N/(\log N)^b)\) and a \(1+O_b(1/\log\log N)\) window. Taking a sufficiently large fixed dyadic \(k\) gives \(m=\Theta_k(N)\) and, for any prescribed fixed \(\epsilon>0\), the strict window \(G+2<(1+\epsilon)m\) for all sufficiently large inputs. These are claims about the written integral unimodular lattices, whose scaled squared minima equal their ordinary squared minima. The ring rank stays bounded in every case.

The unsigned supports and signed hashes can be checked independently at \(e=k=4\), \(N=16\). Enumerate all \(8^4=4096\) choices of one signed root power in each class of indices modulo four, and histogram their evaluations modulo \(p\). For \((p,\omega)=(97,28),(2017,500),(65537,65529)\), the pairs (number of occupied labels, number of singleton labels) are respectively \((97,0),(1536,416),(4096,4096)\). The corresponding numbers of signed nonzero zero-label, zero-block-parity words of grade at most four are \(32,0,0\); all 32 have grade four. To verify the latter numbers enumerate signed subsets of at most four coefficient indices with even occupancy in every class. The only additional words through grade four are signed double axes, none of which evaluates to zero. This tests just the local mechanism outside the asymptotic parameter range.

## Relation to the original first minimum

The dyadic block condition and its exact odd minimum are prior constructions. Consecutive odd moment evaluations can eliminate the homogeneous words at the floor if one has an appropriate small split prime. The present proof uses one tall random evaluation to exclude the smaller cap \(m\); the budget difference \(e-m\) pays the signed support entropy. At the floor itself there are \({e\choose e/2}(4{k\choose2})^{e/2}\) zero-parity words obtained from two distinct signed sites in each of \(e/2\) blocks. Their number grows exponentially faster than \(F\) as \(e=k\to\infty\). The prime-divisor union bound used here therefore gives no guarantee of a positive homogeneous minimum above the source-encoding shell. The general few-moment construction has a different prime-size hypothesis, and the controlled affine score at a root does not remove these homogeneous words. [Split prime and odd blocks](../lee-local-density/SPLIT_PRIME_WINDOW.md) · [Homogeneous floor entropy](../lee-local-density/GROWING_BLOCK_FLOOR_ENTROPY.md) · [Compressed moment limit](../lee-local-density/BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md) · [Root-tag affine price](../lee-local-density/FLLP_ROOT_TAG_AFFINE_PRICE.md) · [Earlier near-minimum decision interface](ODD_NORM_DECISIONS_WITHIN_A_VANISHING_RELATIVE_GAP.md)

The immediate-successor reduction on sparse source balls asks for a different promise: at most one orbit outside a supplied track can occur on the very next grade. Here individual random buckets may contain many covers and many choices of auxiliary signs and sites. An isolating scale ensures an inverse-polynomial chance of a singleton on a positive source. The construction gives no immediate-successor or single-extra-orbit hardness theorem. [Sparse-ball immediate-successor operation](SPARSE_NEAR_MINIMUM_BALLS_AND_THE_IMMEDIATE_SUCCESSOR_BIT.md)

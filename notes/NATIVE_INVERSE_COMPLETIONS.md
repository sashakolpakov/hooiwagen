# Leaving native values free in the reciprocal learner

Let a written layered directed acyclic graph describe physical paths, with an affordable rational tensor train for a defect \(g\), zero exactly on native paths. This includes the cost of constructing and contracting the defect. For example, \(g=1-F\) for a filter \(F\) that equals one on native paths and lies in \([0,\epsilon]\) elsewhere, with \(\epsilon<1\). A **completion** is any rational path function \(U\) agreeing with \(1/g\) on foreign paths. Its native values are free.

For a candidate train \(C\), compute the exact nonnegative contraction
\[
             D(C)=\sum_x [g(x)(1-g(x)C(x))]^2.
\]
Direct sums and tensor products of the written trains suffice, with at most four filter factors and two candidate factors. If it vanishes, \(1-gC\) is the exact native indicator. Otherwise follow a positive partial sum under successive edge pins to find a foreign counterexample. Value queries on named paths either return the foreign value \(1/g\) or deliver the path as a native witness.

At each vertex retain actual prefix representatives and suffix tests. Maintain independent representative rows on the tests. In layer order extend each representative along every outgoing edge and add independent rows at the next vertex. Express each edge extension on the next representative basis on its tests, and use those coefficients as the transition. Start at the empty source prefix. The terminal test is the empty suffix, with the named values as outputs. On a counterexample, pair the candidate coefficient row at each vertex with the actual values of its representative prefixes concatenated with the remaining suffix. These pairings start at the true value and end at the candidate value. At a step where they differ, an edge extension fails its old row relation on the remaining suffix. Add that suffix and the now independent edge extension, then close forward again. A named native path during any query ends the witness search immediately.

Fix any completion \(U\), and let \(r_v\) be its prefix-by-suffix matrix rank at vertex \(v\). Until a native witness is obtained, all observed entries agree with this same \(U\), whatever its native values. Every counterexample increases an independent table size, so there are at most \(\sum_v r_v\) of them. Time is polynomial in the graph and filter sizes, the rank sum, and rational input bit lengths. All observed values are exact reciprocals of written train outputs. Clearing their denominators in the pivot systems gives polynomial transition bit bounds by determinants. The learner needs only the input filter and graph. [Weighted automata learning by multiplicity and equivalence queries](https://doi.org/10.1137/S009753979326091X)

The pointwise product \(gU^2\) is the canonical reciprocal with native values set to zero. Its width at vertex \(v\) is at most \(w_g r_v^2\), where \(w_g\) bounds the written width of \(g\). Thus a free completion and a canonical reciprocal have equivalent quasipolynomial width promises when the filter is affordable. The direct learner can charge the smaller observed ranks and return an early native witness. Compact defects can still have expensive reciprocals of both kinds. [Exact reciprocal rank bounds](EXACT_NATIVE_RECIPROCAL_RANK.md)

A zero defect certifies exact prefix counts, and therefore rank and unrank with one path per physical word. Following an early native hit, exclude that path via a deterministic prefix-trie guard and rerun. Each new vertex has a prefix-by-suffix submatrix of an original completion matrix, so rank bounds survive. Return all witnesses already excluded as well as the remaining indicator's words. The discovery cost is polynomial also in the number of reported words. The enumeration or remaining exact prefix counts then give uniform rank and unrank on the shell.

For the ordinary fixed physical order with the exact squared energy as the graph state, the output size at the first shell is itself bounded by the completion ranks. Put \(B=\mu\), and partition the entire grade by the position and value of the first digit that raises prefix energy to at least \(B/2\), and the energy before it. There are at most \(G=n(2\lfloor\sqrt B\rfloor+1)(B+1)\) arms. Remove this fixed digit. Both the prefix and suffix have squared energy at most \(B/2\). For each arm the native indicator at its indicated cut is a submatrix of the original cut matrix. Its nonzero entries split into blocks by the matching native residue. Each block has all entries one, and there is at most one block in each row or column key, so its rank equals the number of occupied key blocks. Two distinct half words of the same key differ by a nonzero native word and have inner product at most zero. At a fixed nonzero half grade there are at most \(2n\) such words. Indeed, normalize them, let their Gram matrix be \(M\), and use \(M_{ij}^2\le -M_{ij}\) off the diagonal and \(\sum_{ij}M_{ij}\ge0\) to get \(\operatorname{tr}M^2\le2\operatorname{tr}M\). The rank bound follows by Cauchy–Schwarz on eigenvalues. A zero grade has just one word.

If \(r=\max_v r_v\) and \(w_g\) bounds the train width of \(g\), the indicator \(1-gU\) has cut rank at most \(R=1+w_g r\), even when \(U\) is only the assumed completion. Thus the whole first shell has at most \(G R (2n+1)^2\) words. The same coordinate cut proof applies when extra pins restrict each arm to a rectangle. This supplies quasipolynomial all-word discovery at a polynomial-height grade under the small completion-width hypothesis. Lower empty grades still require their own prices.

For a strict finite rank gap, take two layers with \(q\ge2\) choices each, separated by one common vertex, and declare \((i,j)\) native exactly when \(i=j\). A written filter \(F_{ij}=\mathbf 1_{i=j}\) has width \(q\). The reciprocal forced to zero on native entries is \(\mathbf 1\mathbf 1^{\mathsf T}-I_q\), of rational rank \(q\). The constant-one completion has rank one and passes the foreign-only test. This graph fixture still pays width \(q\) to supply the filter.

## Fourier support of uniform filter powers

Let \(K\colon\mathbb Z/p\mathbb Z\to\mathbb C\) satisfy \(K(0)=1\) and \(|K(a)|\le\epsilon<1\) for \(a\ne0\). If \(s_m\) is the exact Fourier support size of \(K^m\), then
\[
                  s_m\ \ge\ \frac{p}{1+(p-1)\epsilon^{2m}}.
\]
In the convention \(K(a)^m=\sum_t c_t e^{2\pi i at/p}\), Cauchy–Schwarz gives \(1=|\sum_t c_t|^2\le s_m\sum_t|c_t|^2\). Parseval bounds the last sum by \([1+(p-1)\epsilon^{2m}]/p\). Thus choosing \(m\) to enforce the uniform pointwise square bound \(\epsilon^{2m}\le1/N\) with \(N\ge p\) forces at least \(p/2\) exact Fourier terms. This bounds exact Fourier expansion of the power, including signed coefficients. Tensor representations fitted to the physical path distribution can have different widths.

## One lifted row has exponentially small foreign comparisons

Let \(n\) be dyadic, \(\omega\) have order \(2n\) modulo a prime \(p\), and let
\[
       \mu=\min\{\|x\|_2^2:0\ne x\in\mathbb Z^n,\ \textstyle\sum_i x_i\omega^i=0\pmod p\}.
\]
Fix any nonzero slope \(t\bmod p\) and integral lifts \(a_i\equiv t\omega^i\pmod p\). The one-row zero-carry comparison ratio is \(|a\cdot x|/\sum_i|a_i x_i|\). This divides the difference of the positive and negative parts of the raw sum by their total size.

Sort the magnitudes \(|a_i|\) and put \(H=\max_i|a_i|\). Some consecutive block of \(s\) sites has maximum-to-minimum ratio at most \(H^{(s-1)/(n-s+1)}\). Each adjacent logarithmic gap occurs in at most \(s-1\) block spans, and the entire spread is at most \(\log H\). On this block let \(m_0,M_0\) be the minimum and maximum magnitudes. If \(s<\mu\), its \(2^s\) binary subset sums using the signed \(a_i\) have distinct residues. Equal residues would give a nonzero native difference of squared length at most \(s\). Their exact integer sums span an interval of length at most \(sM_0\). The difference of two subsets with consecutive sums of least gap is foreign, of squared length at most \(s\), with ratio at most
\[
       \frac{s}{2^s-1}\, H^{(s-1)/(n-s+1)}.
\]
If \(\mu\ge c n\) for a fixed \(c>0\), \(p\le2^{n/4+1}\), and \(H\le p\,2^{o(n)}\), take \(s=\lfloor\min(c/2,1/4)n\rfloor\). The ratio is \(2^{-\Omega(n)}\) on the full cap for every slope and lift. Auxiliary homogeneous additive constraints with at most \(2^{o(n)}\) joint subset labels on the block preserve the conclusion. Restrict to a largest label class before taking the difference.

### Exact grades twice a prime power

Suppose also that \(p\) divides no norm of \(uX^j-v\) in \(\mathbb Z[X]/(X^n+1)\), for \(1\le j<n\) and nonzero integers \(|u|,|v|\le R_0=\lfloor2^{n/8-\sqrt n}\rfloor\). At most one \(|a_i|\le R_0\), since two such sites give this binomial vanishing at \(\omega\). Among primes \(p\ge2^{n/4}\), at most \(2^{n/4-2\sqrt n}\operatorname{poly}(n)\) violate the hypothesis. There are at most \(4nR_0^2\) binomials, each with nonzero norm of magnitude at most \((2R_0)^n\) and hence at most \(4\log_2(2R_0)\) such prime divisors.

Let \(B=2q\le\mu\) with \(q\) a prime power. Set \(L=4q-2\) and suppose \(L\le0.135n\). Discard the possible small site and average again. Some \(L\)-site block has
\[
 \log_2(M_0/m_0)\le \frac{L-1}{n-L}\big(n/8+o(n)\big)
\]
under the same bounds on \(p,H\). Take all \(k=L/2=2q-1\) element subsets. Each residue class has at most \(L+1\) of them. To see this, center their indicator vectors at \(\tfrac12\mathbf 1\). Each has squared norm \(L/4\). Two sharing a residue have inner product at most \(L/4-B/2=-1/2\). The nonnegative squared norm of their sum bounds the class size by \(1+L/2\). Retain one subset per residue.

A family with no pair at distance \(B\) has size at most \(D=\sum_{j<q}\binom Lj\). Write \(q=\ell^h\) and work over \(\mathbb F_\ell\). For each member \(S\), use the elementary symmetric polynomial of degree \(q-1\) on its site variables. On a member \(T\) it yields \(\binom{|S\cap T|}{q-1}\), nonzero by Lucas's theorem precisely when \(|S\cap T|\equiv q-1\pmod q\). The only such sizes here are \(q-1\) and \(2q-1\). The first gives distance \(B\), and the second requires \(T=S\). All evaluations on a family avoiding distance \(B\) are therefore diagonal and nonzero. The dimension of multilinear polynomials of degree at most \(q-1\) bounds the family size.

Partition the full integer sum span into \(J=\lfloor\binom Lk/(2(L+1)D)\rfloor\) equal-width bins with common endpoints assigned to one bin. When \(J\ge1\), one bin has more than \(D\) retained subsets. The forced pair at distance \(B\) is foreign because its residues differ. The ratio is at most \(L(M_0/m_0)/J\). For \(B=\Theta(n)\), the entropy estimate gives \(\log_2 J\ge(1-H_2(1/4))L-O(\log n)\), where \(H_2\) is binary entropy. Since \(1-H_2(1/4)>1/(8\cdot0.865)\), the ratio is \(2^{-\Omega(n)}\) already on this exact grade. The comparison uses one row on the entire grade. Measured leakage, nonlinear restrictions, and joint arithmetic selection can use additional information.

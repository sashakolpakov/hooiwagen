# A common score window from differences of two parents' allocations

Two parent words may have broad sets of half-word scores even when many of their *differences* have scores on a short interval. Here a repeated score on the difference set returns an original native word from up to four allocations. An energy-variance bound suffices even when some individual difference records are long. Both parents and the local intervals can be selected by the transfer.

Let the original physical space be \(\mathbb Z^n\) with coefficient energy \(q(x)=\sum_i x_i^2\), and let \(\sigma:\mathbb Z^n\to\mathbb F_p\) be its native additive row. The bound below tests a positive integer cap \(B\). A gauge \(a\) is any nonzero multiplier modulo \(p\). Use disjoint physical blocks in a common processing order. For each of two physical parents, require that once its physical block and incoming state are fixed, every admitted allocation in the block has the same outgoing state. The remaining allocation choices then combine as a product after both physical parents are fixed. In particular the canonical balanced allocations have this property on common block orders, including branches with a common deferred pivot. [Canonical parent normalization](NORMALIZED_BLOCK_ALLOCATION_PHASES.md)

## Selecting a mixed difference window

Fix two complete legal parents just for the proof. In a block \(j\) with local sets of admitted left halves \(A_j,B_j\), choose a nonempty subset

\[
      S_j\subseteq \{u-v:u\in A_j,\ v\in B_j\}.
\]

Keep distinct **physical differences**, together with one local pair attaining each. Choose an integer lift of an arc of \(a\sigma(S_j)\) of width \(w_j\), where two consecutive residues are one unit apart. Let

\[
 N_j=|S_j|,\qquad V_j=\mathbb E_{d\in S_j}\|d-\mathbb E_{e\in S_j}e\|^2,
 \qquad N=\prod_jN_j,\quad W=\sum_j w_j,\quad V=\sum_j V_j .
\]

Each mean uses the uniform distribution on the indicated *distinct* records. The product contains \(N\) different physical vectors by disjoint coordinates, and every one is a difference of two actual half allocations. Sample one uniformly, call it \(D\), and let \(Z\) be the sum of its local integer offsets from the selected arc starts. Then \(0\le Z\le W\). Equal offsets imply equal native scores even across a cyclic wrap.

**Collision criterion.** A nonzero original native word of energy at most \(B\) exists if

\[
                2V < (B+1)\bigl(1-(W+1)/N\bigr).                 \tag{1}
\]

Indeed, draw a second record \(D'\) independently conditional on the same \(Z\). A bin of size \(n_z\) is visited with probability \(n_z/N\) and has conditional repeat probability \(1/n_z\). Thus \(\Pr[D=D']=|\operatorname{supp} Z|/N\). The law of total variance gives

\[
      \mathbb E\|D-D'\|^2
       =2\mathbb E\operatorname{tr}\operatorname{Cov}(D\mid Z)
       \le 2\operatorname{tr}\operatorname{Cov}(D)=2V .
\]

If all nonzero differences in these bins had energy at least \(B+1\), the lower bound from the repeat probability would contradict (1). Each output difference is native because its integer score offsets agree. Using the actual modular bin in this proof replaces \(W+1\) by \(\min(p,W+1)\) in the existence bound. The following readout uses the integer bins and pays their width.

## Deterministic readout even at arbitrarily small excess

At named parents and dictionaries run a transfer on the sum of offsets. It has at most \(W+1\) scores at each layer. For each score store the count, the vector sum, and the sum of squared norms of the assembled records. They update by adjoining one block record. These suffice to evaluate

\[
   T_z=(B+1)n_z(n_z-1)
       -\sum_{d,e:\,Z(d)=Z(e)=z}\|d-e\|^2 .
\]

Under (1) some \(T_z>0\). To see the weighting explicitly, divide each nonempty bin's expression by \(n_z^2\), then average with weights \(n_z/N\). The same search works whenever some tested \(T_z>0\), including cases where (1) fails.

Fix this \(z\). On two sets \(C,E\) of records in the bin with arbitrary pins on their block histories, the sum of

\[
             (B+1)\mathbf1_{d\ne e}-\|d-e\|^2
\]

over \(C\times E\) uses their two counts, vector sums and norm sums, and the count of \(C\cap E\). For that intersection enforce both lists of pins on the same physical record. Exact additivity in each argument permits pinning one block on one side at a time and following any positive child. The resulting distinct pair has native difference of energy at most \(B\). Counts have \(O(1+\sum_j\log N_j)\) bits. The search is polynomial in \(W+1\), the written local dictionaries, dimension, and their bit lengths. It has no cost proportional to the inverse of the positive excess.

## Acquiring the parent pair and every admissible local interval

Assume at most \(L\) nonzero physical sites per parent per block, and absolute parent digits at most \(H\). Whole-digit allocations plus a canonical pivot have at most \(2^L\) physical left records per block, with digits at most \(H\). Local parent blocks can be enumerated in \((1+2nH)^{O(L+1)}\) work. At each admissible pair of local transitions form all distinct physical differences, at most \(2^{2L}\). A candidate arc can be tightened so its two endpoints occur among the local scores. Enumerate all such directed arcs of width at most a chosen cap \(K\), including singleton arcs.

For a size \(k\) on one arc, all possible means of \(k\) differences have denominator \(k\), numerators of absolute value at most \(2Hk\), and support in the union of the two local parent supports of size at most \(2L\). Enumerate this grid. At each center take the \(k\) points on the arc nearest that center, with deterministic ties. At the mean of an optimal size-\(k\) set, this gives no larger sum of squared distances to that mean. Recentering at the selected set's own mean can only improve its variance. Consequently this finite procedure finds the least possible variance for every candidate size and arc before either global parent is chosen. Its cost is \((2+nH)^{O(L+1)}2^{O((L+1)^2)}\) per pair of incoming states, up to polynomial input and local transition work.

For an exact acquisition promise, fix a positive integer threshold \(T\) and width cap \(K\). In the paired parent grammar retain the two ordinary outgoing states, the accumulated width at most \(K\), and the product of local cardinalities truncated at \(T\). Store the least accumulated variance with a backpointer. All future options depend only on these states and the chosen future local physical blocks. Truncation is valid because all subsequent sizes are at least one. Exact rational addition and comparison have polynomial bit cost in the number of blocks and their local input bit lengths. At any accepting state whose product reached \(T\), the test

\[
                   2V<(B+1)(1-(W+1)/T)
\]

suffices. A state with product below \(T\) uses its exact size in (1). In particular \(T=(B+1)(K+1)+1\) finds **every opportunity in the following sense**: if any paired parent path admits local dictionaries with \(W\le K\), \(N\ge T\) and \(2V\le B\), then some returned parent pair passes and yields a verified original word. The backpointer need not select the initially postulated pair. The work is quasipolynomial for polylogarithmic \(L\), quasipolynomial \(K,T\), polynomial \(B\) and quasipolynomial priced incoming parent grammars. Any additional state, such as a prior nonlocal half-score constraint, is charged in those grammars.

### The prime multiplier is also acquired from the input

Include \(a=1\). Over every local parent pair and every pair of its physical differences \(d,d'\) with \(\sigma(d-d')\ne0\), include the nonzero residues

\[
                  a=t/\sigma(d-d')\pmod p,\qquad 0<|t|\le K.
\]

It suffices to enumerate a superset consisting of all bounded sparse local parent blocks and their allocations, before any globally accepted parent path is known. Suppose some gauge works. If a selected dictionary has two distinct native scores, their lifted difference in its arc is such a \(t\), so this enumeration includes the gauge. Otherwise every selected local dictionary has width zero in every gauge, and \(a=1\) works. The menu costs \(O(1+K)\,(2+nH)^{O(L+1)}\) candidates times the local grammar resources. Trying all of them in the preceding transfer is quasipolynomial under the same bounds. No loop of length \(p\) enters the algorithm.

The short intervals here constrain \(a\sigma(u-v)\) for selected pairs of local records. There is no individual interval constraint on \(a\sigma(u)\) or \(a\sigma(v)\). The parents may both be foreign. This procedure resamples the distinct local differences from the admitted allocation sets. A local difference appearing in many pairs counts once. Its remaining coverage condition is enough distinct physical differences at a small common width and controlled variance. The argument supplies no general bound forcing that condition at the first shell.

## Learning arbitrary modular steps while keeping the exact physical energy

There is a direct algorithm for more general windows. Write \(m\) for the number of blocks. On each pair of local parent transitions enumerate all actual quadruples of left allocations and their physical values

\[
        w_j=(u_j-v_j)-(u'_j-v'_j),
        \qquad u_j,u'_j\in A_j,\quad v_j,v'_j\in B_j .
\]

Let \(\mathcal P\) be the pool of their possible modular scores over all local transitions in the input, or any enumerable superset. With the sparse local description above, there are at most \(2^{4L}\) quadruples at each local parent pair. Denote by \(S\) a bound on the combined pool size and on the work for one pass over the ordinary paired parent grammar and its local choices, including all incoming states. Extra local products to compute \(S\) are charged. This formulation also applies when a different input description writes the local vectors directly.

Fix integers \(r,e,K\ge0\). The algorithm finds a nonzero native sum \(\sum_j w_j\) of energy at most \(B\) whenever there is **one** admissible pair of parent paths with such a sum and the following property. Away from at most \(e\) exceptional blocks, its modular contributions satisfy

\[
                  \sigma(w_j)=c_j\cdot h \pmod p,\qquad
                  h\in\mathbb F_p^r,\quad c_j\in[-K,K]^r\cap\mathbb Z^r .
\]

The parents, \(h\), the coefficients, the exceptional locations and their scores are all unknown. For some \(\ell\le r\), the reductions modulo \(p\) of \(\ell\) of the actual coefficient rows span all the nonexceptional rows. Try every \(\ell\), guess those \(\ell\) scores in \(\mathcal P\) and their integer coefficient rows in the stated box, and solve the resulting affine system for any \(h'\in\mathbb F_p^r\). Inconsistent systems are skipped. On the correct guess \(c_j\cdot h'=c_j\cdot h\) throughout the wanted path, even when the row rank is smaller than \(r\). This argument also holds when \(p\le2K\).

Guess the exceptional indices and their literal scores in \(\mathcal P\). Let \(s_0\) be the sum of those guessed scores modulo \(p\). At each ordinary nonexceptional transition retain a local quadruple if some \(c\) in the written box satisfies \(c\cdot h'=\sigma(w_j)\). Either keep all such coefficients or choose one deterministically. At an exceptional transition enforce its guessed score and use \(c=0\) for the update. Store the two parent states, the cumulative integer vector \(z=\sum_j c\in[-mK,mK]^r\), and the cumulative physical energy up to \(B\). The squared energies add exactly because different blocks have disjoint physical coordinates. Accept a terminal state of positive energy if \(s_0+z\cdot h'=0\bmod p\). A backpointer yields the actual four allocations and a verified native difference. Choosing any one coefficient representation per transition is sufficient because the final test depends on it only through its modular contribution.

Including all guesses, the number of arithmetic operations is bounded, up to polynomial bit arithmetic and constant factors in the written local transition cost, by

\[
 (r+1)(e+1)(1+mS)^e
 \big(1+S(2K+1)^r\big)^r\,
 S(B+1)(2mK+1)^r(2K+1)^r .
\]

The empty coefficient vector is allowed for \(r=0\). This gives quasipolynomial work for quasipolynomial \(S,B,m,K\), polylogarithmic \(r,e\), and polynomial input bit lengths. In particular suppose every selected local dictionary has its modular scores in an *unknown translate* of the same progression with steps \(h\) and coefficient box \([0,K]^r\). The difference of two records in that dictionary has coefficients in \([-K,K]^r\). Every affordable native collision in the product is covered by the algorithm. No common translation or local label needs to be supplied. If \(\prod_i(1+\sum_j w_{ji})\) bounds the number of sums in boxes of local widths \(w_{ji}\), it can replace \(W+1\) in (1) by grouping records by their vector of integer offsets. Alternatively one may use any tighter upper bound on the number of modular scores in the same variance argument.

## When solely the number of actual scores is small

Suppose unknown local dictionaries \(S_j\) on a pair of parent paths have

\[
                     M=\left|\sigma(S_1)+\cdots+\sigma(S_m)\right|
\]

actual accumulated modular scores. The local score sets can be arbitrary. Start with no steps. From any as-yet unused block select a difference of two of its scores outside the ternary span of the previous steps, if one exists. Mark that block used. The subset sums of the selected steps are distinct. Indeed, a new subset-sum collision would place the newest step in the ternary span of its predecessors. All these subset sums occur, up to one common shift, in the actual modular cloud: use either of the chosen local records in each selected block and a fixed record elsewhere. Consequently at most \(\lfloor\log_2 M\rfloor\) steps are selected. At termination every within-block score difference outside the selected blocks has a representation with coefficients in \(\{-1,0,1\}\) on those steps.

Thus the exact physical transfer with \(e=r=\lfloor\log_2 M_0\rfloor\), \(K=1\) finds an affordable native collision in **any** such cloud with \(M\le M_0\), whenever one exists. Only the upper limit \(M_0\) is needed. For this special case the unknown steps can simply be guessed from \(\mathcal P\), since the greedy steps were themselves possible local scores of quadruples. Taking the modular score for \(Z\) in the variance proof gives the following sufficient condition, with no loss from passing through a progression:

\[
                    2V<(B+1)(1-M/N).
\]

Under this inequality and \(M\le M_0\), the input-only transfer with a quasipolynomial \(M_0\) returns a word even when the dictionaries and the occupying score bins are unknown. Without a small-score assumption one always has \(M\le p\), so \(2V<(B+1)(1-p/N)\) suffices for **existence**. This latter substitution alone does not pay the readout for an exponential prime.

There is a sharp restriction at \(B=\mu\), the original nonzero minimum. Let an output \(w\) have nonzero restrictions on \(k\) physical blocks. Fix one of these blocks and take subset sums of the other \(k-1\) nonzero block scores. Any collision of subset sums would give a nonzero native signed subword of \(w\) supported away from the fixed block and hence of strictly smaller energy. The \(2^{k-1}\) sums are therefore distinct. When \(w\) arises from two records in the above product, choosing independently between those records block by block realizes all these sums up to translation. In particular

\[
                             2^{k-1}\le M .
\]

For the one-path progression theorem one likewise has \(2^{k-1}\le 2^e(2mK+1)^r\). There are at most that many choices of an exceptional subset and an ordinary integer coefficient sum. A quasipolynomial container can therefore serve only targets nonzero in polylogarithmically many blocks at the exact first shell. With the present sparse local parents, each block of the physical output uses at most \(2L\) sites. In that regime direct sparse physical enumeration also has quasipolynomial cost. Large local vectors in other input-specified block grammars need their own presentation cost. This argument gives no coverage of a minimum spread across many blocks by the small-score criterion.

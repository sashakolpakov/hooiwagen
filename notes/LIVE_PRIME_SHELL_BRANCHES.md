# Exact local grades leave many branches while the prime stays hidden

Let \(A\) be the saturated integer direction lattice of a written affine section, with only the original prime condition removed. In particular \(A\) can retain the lane parities. Write \(M=\ker(w:A\to\mathbb F_p)\) for its native sublattice, where \(w\) is the original evaluation row. After \(k\) coordinates of an integral flag, write its remaining direction lattice as \(M_k\), and set
\[
 A_k=A\cap\operatorname{span}_{\mathbb Q} M_k,\qquad
 M=\mathbb Z v_1\oplus\cdots\oplus\mathbb Z v_k\oplus M_k.
\]
Here the \(v_i\) are the flag's actual integral lifts. Let \(P_C\) project onto a selected union of physical lanes. The prime is invisible on that projection when \(w\) is nonzero on \(A_k\cap\ker P_C\). This condition is equivalent to equality of the two projected integer lattices \(P_CM_k=P_CA_k\), provided the prime still survives on \(A_k\). [Projected index and visibility](PROJECTION_GLUE_CERTIFICATES.md#track-where-the-native-prime-enters-a-projection)

## Exact shell words generate live prefixes

Assume the prime is invisible on every tested projection at depth \(k\). Then \(A_k\) surjects onto \(A/M\). It follows that
\[
 A=\mathbb Z v_1\oplus\cdots\oplus\mathbb Z v_k\oplus A_k .
\]
Consequently every integer word \(y\) in the saturated starting affine coset has an actual integral native prefix label through depth \(k\). On each tested coalition \(C\), its projection can be kept fixed by correcting the prime using a vector in \(A_k\cap\ker P_C\). The correcting vector may depend on the coalition. Therefore, if \(y\) has the prescribed exact grades and energy, its native prefix passes **all** those exact local grade tests. Its full real affine section contains \(y\), so it also passes any genuine real feasibility test on the energy and grades. The same correcting vectors work at earlier flag depths.

In the full coefficient chart with the lane parities imposed, take \(k\) independent coordinate columns of the rational prefix map. Let \(k_j\) be the number in lane \(j\), of width \(m_j\) and integer grade \(0<e_j\le m_j\). Place freely signed units at \(\min(k_j,e_j)\) of these sites. Fill each remaining portion of the exact grade with fixed unit digits in that lane. The prefix map is injective on the resulting sign cube. Thus at least
\[
                 2^{\sum_j\min(k_j,e_j)}
\]
different native affine prefixes pass all the tests. In particular, \(e_j\ge\beta m_j\) on every active lane gives at least \(2^{\beta k}\). This count concerns prefixes visited by a traversal that relies on those local and real tests. A joint integer certificate may exclude the entire family at once.

## The count persists when the next reading depends on the current branch

Take the uniform distribution on signed unit words with exactly \(e_j\) occupied sites in each lane, independently across lanes. For any affine section of rational codimension \(k\), choose \(k\) independent pivot columns of its normals, with \(k_j\) in lane \(j\). Given the nonpivot coordinates, at most one pivot vector fits the equations. If \(s_j\) pivot sites in lane \(j\) are occupied, the conditional probability of this fit is at most \(\prod_j(2^{s_j}\binom{k_j}{s_j})^{-1}\). The values \(s_j\) are determined by the nonpivot physical grades and have independent hypergeometric laws. The fraction of the whole source in any such section is at most
\[
    \prod_j \left(\frac{1}{\binom{m_j}{e_j}}
              \sum_{s=0}^{k_j}2^{-s}\binom{m_j-k_j}{e_j-s}\right)
    \ \le\ \prod_j(1-e_j/(2m_j))^{k_j}.
\]
For the inequality, drop the reciprocal binomial factor from the conditional probability and average \(2^{-s_j}\). The result is the mean product of a sample without replacement of \(k_j\) of the \(m_j\) weights, where \(e_j\) weights are \(1/2\) and all others are one. This mean product is at most the \(k_j\)-th power of the mean weight. To see this, maximize the elementary symmetric sum with the weight sum fixed. Replacing two weights by their average leaves the terms linear in their sum unchanged and increases their product. A maximizer that minimizes the sum of squared weights therefore has equal weights.

If the next independent reading is chosen using earlier labels, each branch still determines one affine section and obeys this same bound. Invisibility at the child tail makes the chosen reading integral on the parent saturation, so every physical source word generates the actual next flag label and survives the local tests. Thus adaptive choices with \(e_j\ge\beta m_j\) also require at least \((1-\beta/2)^{-k}\) live branches at depth \(k\), when all the considered projections remain invisible on these paths and the method relies only on the stated local and real tests. More generally the same bound times \(\alpha\) applies if a fraction \(\alpha\) of the source remains on such paths. Choices that apply a further joint certificate are outside that price.

## Visibility forces a large determinant in the omitted lane

Suppose the rational direction of the tail is defined by \(k\) integer normals, together with coordinate lane parities as finite congruences. Consider a tested coalition that omits one entire active conductor lane of degree \(m\). Let \(U\) be the rational span of the restrictions of the normals to this lane, of dimension \(0<r<m\). If the coalition sees the prime, then
\[
              \operatorname{covol}(U\cap\mathbb Z^m)
                    \ \ge\ (p/r^{r/2})^{1/(r+1)} .
\]
The case \(r=0\) always leaves the prime invisible because every free lane coordinate has nonzero native weight. For \(r>0\), take a column basis \(B\) of the saturated lattice \(U\cap\mathbb Z^m\), of covolume \(D_U\). Saturation ensures that it has full rank modulo \(p\), so one pivot minor is a unit. The integral annihilator of \(B\) reduces onto its corresponding kernel modulo \(p\). For example, assign nonpivot integer coordinates and clear the chosen pivot determinant in solving the remaining equations. Multiplying kernel vectors by two leaves all lane parities intact and preserves the kernel's image at the odd prime.

If the coalition saw the prime, the coefficient column \(u=(1,\rho,\ldots,\rho^{m-1})^{\mathsf T}\) of the lane's native evaluation would lie in \(\operatorname{col}(B\bmod p)\). Here \(\rho\) has order \(2m\), and a nonzero phase factor relating the lane and the original evaluation can be removed. Let \(J\) denote signed coordinate rotation on this lane. The column \(u\) is a \(J\)-eigenvector modulo \(p\). It would lie in every translated column space \(J^i\operatorname{col}(B\bmod p)\) for \(0\le i\le r\).

Over \(\mathbb Q\) these \(r+1\) spaces intersect only at zero. Otherwise a common nonzero vector \(v\) would put \(v,J^{-1}v,\ldots,J^{-r}v\) into \(\operatorname{col}(B)\). Those \(r+1\) vectors are independent because \(J\) has the irreducible cyclotomic polynomial of degree \(m\). The stacked equations \(Ba_0=J^iBa_i\) therefore have full rational column rank \(r(r+1)\). The first block of \(r\) columns repeats \(B\) across \(r\) equation blocks, so its volume is \(r^{r/2}D_U\). Every other block of \(r\) columns has volume \(D_U\). Orthogonal projection of each block off the previous ones decreases its volume. Each maximal minor of the whole matrix is therefore at most \(r^{r/2}D_U^{r+1}\) in absolute value. If \(u\) lies in every translated column space modulo \(p\), every maximal minor is divisible by \(p\). A nonzero minor proves the lower bound.

If the written normals have height at most \(H\), take \(r\) independent ones on the lane. The lattice they generate is a sublattice of the saturation, so \(D_U\le(H\sqrt m)^r\). Thus the strict inequality \(p^2>(mH^2)^{r(r+1)}r^r\) certifies invisibility. This bound holds for input-dependent choices of normals. Previous rational cuts count among the normals in the rank and height comparison. A low-height basis for the whole written normal space suffices.

The determinant bound also controls the real projection. The orthogonal projection \(\pi_U\mathbb Z^m\) has dual \(U\cap\mathbb Z^m\), hence covolume \(D_U^{-1}\). Imposing one homogeneous parity equation in the lane increases that covolume by at most two. Averaging the number of points of the projected lattice in a translated ball of radius \(R/2\) and subtracting a point in a maximizer shows that its centered radius-\(R\) ball contains at least \(D_U\operatorname{vol}(B_r(R/2))/2\) points. This estimate concerns raw projected labels, whose integer representatives may have large physical energy. The next section gives a different lower bound on honest bounded-energy lane readings.

For at most polylogarithmically many equal conductor lanes, \(\log p=\Theta(n)\), and \(H=n^{O(1)}\), the inequality permits \(k\) up to a sufficiently small multiple of \(\sqrt{n/\log n}\). At a balanced exact grade \(e_j=\lfloor m_j/100\rfloor\), all local and real tests described above leave \(\exp(\Omega(\sqrt{n/\log n}))\) live prefixes on such flags. On almost all hard-band primes this grade is empty. Indeed, at \(t=1/32\) the number of integer words through \(n/100\) is at most
\[
   t^{-n/100}\left(1+2\sum_{a\ge1}t^{a^2}\right)^n
      \le \left(2^{1/20}\frac{33}{31}\right)^n<2^{0.15n}.
\]
Each nonzero word can exclude only \(O(\log n)\) hard-band primes by its nonzero cyclotomic norm. Compare this with the \(2^{n/4-o(n)}\) eligible split primes. The assertion permits any tested coalition with a full omitted lane, even a catalogue containing every proper union of the written lanes. [Norm counting and split-prime population](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## The first visibility can have a large physical reading set

Suppose a newly visible coalition omits an entire lane of width \(m\) and exact grade \(e<\mu/4\), where \(\mu\) is the original first nonzero energy. The complete prefix reading is injective on that lane's grade-\(e\) words, with all other lanes fixed. Two different words with equal readings differ by an element of \(A_k\cap\ker P_C\), so their difference is native. Its energy is at most \(4e<\mu\).

Assume the previous \(k-1\) normal rows were integral with height at most \(H\). They take at most \((1+2\lfloor H\sqrt{me}\rfloor)^{k-1}\) different tuples on this lane. The fixed-support unit sign cube has \(2^e\) words. Some single actual parent tuple therefore has at least
\[
        \frac{2^e}{(1+2\lfloor H\sqrt{me}\rfloor)^{k-1}}
\]
distinct next readings. If the prime still survives in the new tail, all of them are actual integer flag branches with a real word of the prescribed energy, by the same saturation argument. Newly visible coalition tests can still exclude them, and global absorption of the prime can discard them by arithmetic. Thus a literal catalogue of the newly visible lane or an enumeration of all these next readings can be expensive even when earlier tables were small. It remains possible to process them implicitly with a coupled test.

## Exact native controls

The replay checks the adaptive argument's uniform bound on individual cells against all 43,284 occupied affine cells from 150 random normal matrices on two width-four lanes of grade two. Codimension ranges from one to six.

On \((n,p,\omega)=(64,67073,1266)\), fix three of the eight conductor lanes at grade one and set the others to zero. Pin seven of the eight coefficients of each active lane. Each lane has 15 supported prefixes, so all \(15^3=3{,}375\) affine branches pass exact grade tests for every proper union. Independent native matching proves the cap three empty, and the replay checks every branch and every maximal proper coalition.

On the degree-32 input \((32,79228162514264337593544297601,10036722331269305444635444603)\), take eight lanes of width four with grade four in each, and pin three coefficients per lane. Again each lane supports exactly 15 prefixes. Eight are signed unit triples, six use a single signed digit of magnitude two, and the final prefix is zero. All \(15^8=2{,}562{,}890{,}625\) branches pass every proper-union exact local test and the real cap. Every omitted lane has a free coordinate available for an even correction of the original checksum. The full cap 32 is empty since \(32^{16}<p\) and every nonzero cyclotomic integer through that cap has absolute norm at most \(32^{16}\). The replay proves the count by the product of the exact local supports and checks all maximal proper projections on 128 sampled branches. [Replay](../code/experiments/live_prime_shell_branches.py)

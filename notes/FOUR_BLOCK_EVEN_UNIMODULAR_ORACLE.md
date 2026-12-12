# One even unimodular oracle call for an arbitrary unimodular source

Let $n\ge2$ be a power of two, $R=\mathbf Z[Z]$ with $Z=\zeta_{2n}$, and let $L$ be a positive integral unimodular lattice with a marked isometric $R$-action. Write $\mu(L)$ for its *squared* minimum. The input consists of an ordinary integral Gram matrix $G$ and the matrix of $Z$ on an arbitrary integral basis.

**Theorem.** If $L$ has ring rank $r$, a deterministic polynomial-bit reduction constructs one free even unimodular lattice $\Lambda$ of ring rank $2r$ and conductor $8n$ such that
$$
                      \mu(\Lambda)=2\mu(L).
$$
From **any** shortest vector returned on this one input the reduction computes a shortest vector of $L$. For rank one this works, in particular, for every canonical $U=J/\bar J$, with either parity of its shortest vectors. Both the original and the oracle markings are given. The oracle requires only the target Gram and marking. The reduction retains the coordinate maps for reading its answer. The field degree increases from $n$ to $4n$, and the ordinary dimension from $rn$ to $8rn$.

## The two tracks

Write $z=\zeta_{8n}$, $z^4=Z$, and $S=\mathbf Z[z]$. Put $L^c$ equal to the same ordinary Euclidean lattice as $L$, with the conjugate action $Z\mapsto Z^{-1}$. Extend both to $S$. In
$$
 W=S\otimes_R L=\bigoplus_{j=0}^3 z^j L,\qquad
 W'=S\otimes_R L^c=\bigoplus_{j=0}^3 z^j L^c
$$
declare the four coefficient blocks orthogonal, each with its original metric. The shift by $z$ is an isometry, with $Z$ or $Z^{-1}$ at the respective seam. In particular each nonzero physical block has cost at least $\mu(L)$.

We use an $R$-linear identification $\phi$ of the two tracks locally above two, preserving their Euclidean inner products. For a rank-one ideal $(I,q_\alpha)$, where $q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n$, take the second lane as $(\bar I,q_\alpha)$. Both localized ideals are literally equal at the unique dyadic prime $\pi=1-Z$. The identity gives $\phi$, and field conjugation sends a recovered second-lane vector to the source. For $U=J/\bar J$ this common dyadic ideal is the local ring itself. An intrinsic construction from matrices, including the higher-rank case, is given below. Extend $\phi$ to the four blocks without mixing them.

Take $g=1+z+z^3$, $s=z^n$ (of order eight), and
$$
 c=1+s-s^2+2s^3,\qquad f=c\,g/\bar g\quad\text{in }S/4S .
$$
The denominator is a unit since its residue modulo $1-z$ is one. Direct multiplication gives $c\bar c=7-4s+4s^3\equiv-1\bmod4$. Thus $f\bar f=-1\bmod4$, so its binary reduction is a unit with inverse $\bar f$. Define
$$
 \Lambda=\{(x,y)\in W\oplus W': y\equiv f\phi(x)\pmod {2W'}\},
 \qquad q_\Lambda(x,y)=\frac{q_W(x)+q_{W'}(y)}2 .
$$
The congruence only uses $\phi$ at two, since it takes values in $W'/2W'$. It commutes with $z$.

To check evenness, use the local isometry and take any integral lift of $f$ with its given residue modulo four. For $v=\phi(x)$, the element $h=(1+f\bar f)/4$ is an integral self-adjoint scalar. Hence $q(v)+q(fv)=4\langle v,hv\rangle$ belongs to $4\mathbf Z_2$. Replacing $fv$ by the congruent $y=fv+2u$ changes its norm by $4\langle fv,u\rangle+4q(u)$. The two original norms are global integers, so their sum is divisible by four. Polarization now gives integrality of the halved pairing. The graph has index $2^{4rn}$ in $W\oplus W'$; the halved metric cancels its squared index in the Gram determinant, giving determinant one.

Projection onto $W$ is onto and its kernel is $2W'$. This exact sequence splits as $S$-modules since $W$ is projective. Unimodularity identifies $L$ with the $R$-dual of $L^c$ through its integral Hermitian form, so their determinant ideal classes are inverses. Their extensions to $S$ are still inverses, and multiplication by two preserves the module class of $W'$. Thus the determinant class of $\Lambda$ is trivial. The classification of projective modules over a Dedekind domain makes $\Lambda$ free. The oracle can receive an ordinary integral basis without constructing a free $S$-basis.

## Why four blocks suffice

Normalize the valuation of $\pi$ to one. In $R/2R$ a nonzero residue has valuation $0,\ldots,n-1$, since $(2)=(\pi)^n$. For a module vector its valuation is the largest $v$ for which it belongs to $\pi^vL/2L$. An invertible local module identification preserves it. Also
$$
                (1+i)R=\pi^{n/2}R,\qquad q((1+i)u)=2q(u),
                \qquad i=Z^{n/2}.
$$
The ideal identity follows from total ramification and $|N_{K/\mathbf Q}(1+i)|=2^{n/2}$. For the norm identity use the isometry $i$ and its adjoint $-i$. Every lift of a residue of valuation at least $n/2$ belongs to $(1+i)L$.

For $n\ge4$, $c$ is a dyadic unit from the lower ring $R$. In the binary ring $S/2S$, the denominator $\bar g^4=1+Z^{-1}+Z^{-3}$ is likewise a unit from $R$. In the basis $1,z,z^2,z^3$, direct expansion of $g\bar g^3$ gives
$$
    \bigl(Z^{-2},\ Z^{-2}+Z^{-1},\ Z^{-2}+1,\ Z^{-3}+1\bigr).
$$
The coefficients at offsets $0,1,3$ have valuations $0,1,1$. Multiplication by the omitted common unit $c/\bar g^4$ preserves these valuations. The inverse $\bar f$ has the same three valuations up to permutation, since conjugation reverses offsets and inserts lower units at the seam. For $n=2$ one can use exactly the same definition of $f$. Its binary polynomial has coefficient mask $\mathtt{bf}$ in ascending powers of $z$ (constant coefficient is the low bit). Its four Gaussian blocks are $(1+i,1+i,1,1+i)$, with valuations $(1,1,0,1)$. This also supplies the three required offsets for $f$ and its inverse.

Let a graph word have nonzero residue, and count the nonzero blocks **in the two reductions modulo two**. Both streams are nonzero since the residue map is invertible.

* If all nonzero residues have valuation at least $n/2$, all physical blocks belong to $(1+i)L$ or to its second-lane counterpart. Each nonzero block costs at least $2\mu(L)$, and there are at least two.
* Otherwise one stream contains a residue of valuation $v<n/2$. The minimum block valuation is the same in both streams: the map and its inverse preserve each power of $\pi$. If each stream has at least two nonzero residues, there are already four physical blocks. If one stream has a single nonzero residue, its valuation is $v$. Its image has at least three nonzero blocks because the three coefficients above have valuations $0,1,1$ and $v+1<n$. There is no collision between distinct offsets of a single block. The same argument with the inverse treats a singleton in the other stream. Thus there are again at least four physical blocks, each of cost at least $\mu(L)$.

In either case the unhalved cost is at least $4\mu(L)$. For zero residue both streams are doubled, so the same bound follows from any nonzero block. Conversely, put $2u$ in one block and zero everywhere else, with $q(u)=\mu(L)$. This word attains the bound.

Equality also gives an explicit decoder. In the zero residue case divide the unique nonzero block by two. In the deep residue case there are exactly two nonzero blocks and each has cost $2\mu(L)$; divide either by $1+i$ in its own marking. In the shallow case there are exactly four nonzero blocks of cost $\mu(L)$; take any one. Translate a second-lane answer through the known ordinary isometry $L^c\to L$. These rules apply to ties and to words a shortest-vector oracle may select without any control over its tie breaking.

**Approximation and successive minima.** For any nonzero target word of squared energy E the same three cases yield a source word of energy at most E/2. For zero residue divide the least nonzero block by two. In the deep case the cheapest of at least two nonzero blocks costs at most E before division by 1+i. In the shallow case the cheapest of at least four costs at most E/2. Conversely a source word x gives a pure doubled block of target energy exactly 2q(x). With the two minima in the same ratio, this preserves every length approximation factor, with arbitrary tie breaking. For rank-one sources all target successive minima equal its first minimum. The signed scalar rotations of any one source minimizer span each lane after extension; the doubled pure words in the two lanes are orthogonal and together span the full target. This remains true when there are additional mixed minimizers.

## Constructing the local identification and the actual oracle input

All local work can be done modulo four. The pairing of $L$ determines its Hermitian form $H$ over $R$, normalized by $\langle u,v\rangle=\operatorname{Tr}(H(u,v))/n$. Indeed its coefficients are the pairings against the marked powers, since the power basis is self-dual for normalized trace with conjugation. This also proves integrality of $H(L,L)$. The associated Hermitian dual equals the ordinary Euclidean dual by the same coefficient test. Thus $H$ is perfect over the local ring at $\pi$. On the conjugate module its Hermitian form has conjugate coefficients.

Choose $r$ ordinary generators whose reductions form a basis of $L/\pi L$, by binary linear algebra. They give a local basis and a basis modulo four by Nakayama's lemma. In this basis the Hermitian matrix is invertible. If it has a unit diagonal entry, split the corresponding line by orthogonal elimination. Otherwise there is a unit off-diagonal entry $a$. The two associated diagonal entries are nonunits, so their $2\times2$ block has unit determinant. Rescale one vector by a unit so the off-diagonal entry is one, and use the inverse of this block to split off its orthogonal complement. Continue. The resulting basis has a Gram matrix fixed entrywise by conjugation: the diagonal entries are fixed, and every off-diagonal entry is zero or one. In the conjugate basis on $L^c$ the Gram matrix therefore agrees. Sending basis to conjugate basis with the **same** local scalar coefficients gives the required marked local isometry. This argument works in the localization, using only units as denominators. Performing its operations in $R/4R$ gives exactly the congruence identification needed for evenness. In rank one no elimination is needed. For instance if $u$ generates at two, the map $a(Z)u\mapsto a(Z^{-1})u$ is already the required local isometry between the two markings.

In the original ordinary bases compute the binary matrix of $f\phi$ and take its zero-one integer lift $T$. If $D=4rn$, the columns of
$$
 P=\begin{pmatrix}1_D&0\\ T&2\,1_D\end{pmatrix}
$$
give the full graph. Its Gram is $P^{\mathsf t}\operatorname{diag}(G,\ldots,G)P/2$ (eight copies), and the output marking is $P^{-1}\operatorname{diag}(z_W,z_{W'})P$ using the two block shifts. These expressions are integral as proved above. Multiplication by $P$ recovers the physical blocks of an oracle answer. Division by $1+i$, when called for, is $(1-i)/2$ in the relevant marking.

For fixed $r$ all finite-ring operations cost $\operatorname{poly}(n)$ after reading the entries modulo four. The Gram and the two displayed change-of-basis products involve only additions and fixed small integer multipliers of the original entries and the entries of the two shifts. Their bit cost is polynomial in $n$ and linear in the coefficient bit size. If only the forward marking is supplied, compute its inverse as $-Z^{n-1}$ by repeated squaring. With maximum entry bit size $b$, the intermediate entries have $O(n(b+\log(rn)))$ bits. Fast integer multiplication gives total preprocessing $\widetilde O_r(n^{O(1)}(b+1))$ bit operations, including the inverse. Thus the dimension increase is linear, and the full algorithm is quasilinear in coefficient height up to factors polynomial in dimension. A quasipolynomial quantum SVP oracle on the promised target family would give $n^{O(\log n)}\operatorname{poly}(\beta)$ time on this entire source family, where $\beta$ is its input size.

## Exact replay and scope

The replay computes the full first shell of each scrambled target Gram in PARI/GP. Independently it exhausts the signed coefficient ball of unhalved energy at most four in the physical cube coordinates of these two specific fixtures. It compares the actual sets, verifies the Gram determinant, evenness and marked action, and applies the decoder to **every** target minimum. [Run the Python replay](../code/experiments/unimodular_graph_minimum.py)

| Source | Ordinary target dimension | Shortest target vectors | Kernel | Deep | Shallow |
|---|---:|---:|---:|---:|---:|
| $n=2$, $U=((3+4i)/5)\mathbf Z[i]$ | 16 | 480 | 32 | 64 | 384 |
| $n=4$, $I=R$, $\alpha=(1+\sqrt 2)^2$ | 32 | 64 | 64 | 0 | 0 |

The source and target squared minima are one and two in both examples. The degree-two source has four fractional minimum vectors. In degree four all eight source minima have squared coefficient norm three in the given nonconstant metric. These finite computations exercise the oracle reduction; the construction itself gives no general algorithm for optimizing its even unimodular target.

At the original conductor the canonical paired even neighbor of $U$ has minimum $\mu(\pi U)$, which may miss the odd shortest shell. The ordinary tensor $U\otimes_{\mathbf Z}E_8$ has minimum $2\mu(U)$ by Kitaoka's theorem and uses ring rank eight. The four-block graph keeps the target rank two at the larger conductor for every unimodular rank-one source. For an arbitrary nonunimodular lattice the determinant cancellation above still leaves the product of the initial track determinants; the two-copy construction on identical tracks, for example, gives $(\det G)^8$. An earlier even unimodular lift for a general integral input uses target ring rank $16r$ and conductor enlargement depending on $\mu(L)/\mu(L^\#)$. The present theorem therefore gives a uniform reduction for the unimodular source class; unrestricted positive invariant metrics can have a nontrivial discriminant. [Same-conductor neighbor](EVEN_NEIGHBOR_CENTRALIZERS.md) · [Rank-eight tensor](EVEN_UNIMODULAR_BLOCK_SUPPORT.md) · [General integral lift and its parameter](../manuscripts/dyadic-decoding/unimodular-general.tex)

## A weaker sufficient oracle for the exceptional trinomial problem

The unresolved strict signatures from the [hidden ideal theorem](TRINOMIAL_WITNESSES_IN_HIDDEN_IDEALS.md) give a concrete benchmark for the target. On a positive trial even an arbitrary polylogarithmic-energy vector in the constructed free even rank-two lattice suffices. The oracle may return a word that has no prescribed Hermitian profile.

Fix a trial physical value h and ternary f with distinct signed coefficient sites, and set p=f·bar(f), β=h/p. Given the input ideal chart (I,α), check β totally positive and αI·bar(I)=βR. Reject if either fails. The Gram of q′(x)=av((α/β)x·bar(x)) on the same written I is now integral and unimodular by the normalized trace dual formula. An actual solution for h has q′=av(p)=3. Build the four-block graph for this Gram. On a positive trial its minimum is at most six. A solver need only return a nonzero graph word of squared energy at most B=polylog(n) on such inputs within QP time. Indeed the two-lane physical coordinates always lie in copies of I or its conjugate. The three-case decoder above gives a word v of q′-energy at most B/2. Even a direct method producing such a v before constructing the graph meets the same condition.

The n scalar rotations of v are independent and lie in the dual of I for q′ by unimodularity. Their integral span has a dual superlattice containing I. Fincke–Pohst on that superlattice through cap three takes n^{O(1+B)} polynomial bit operations: in reverse dual order all squared Gram–Schmidt lengths are at least 2/B, since the original dual generators have squared length at most B/2. The sorted nearest-integer branch ranks j cost at least j²/(2B) each. Thus at most 6B nonzero branch-rank units can occur, giving the stated node bound, including partial prefixes. Filter by actual membership in I and by αx·bar(x)=h. The computation then certifies the entire prescribed fiber on this trial. An accepted solution recovers the short ternary comparison chart used by the physical solver in the linked theorem. For an oracle promised only on positive trials use a uniform time cutoff and verify the word before enumeration; a failed or oversized output supplies no exclusion certificate. The positive target above suffices for witness recovery under the original family promise. The unconditional [allocation baseline](research-audits/sparse-prime-charts/LOCAL_TAG_REFINEMENT_OBSTRUCTION.md) still applies when no such algorithm is available.

Odd local tests alone leave many choices. At three the two field factors of R/3 have size 3^(n/2) for n≥4, and conjugation exchanges them. For the strict nonconstant signatures |N(f)|<3^(n/2) by strict AM–GM applied to av(p)=3, so f is a unit at three. The prescribed unit norm modulo three then has exactly 3^(n/2)−1 possible local preimages even after choosing coordinates. This counts locally allowed residues before dividing by signed rotations; it gives no lower bound for finding a physical probe from the Gram. The missing step is to produce one short global vector, with the costs of unsuccessful candidates included.

The [bounded numerical decision queries](BOUNDED_MINIMUM_FREE_EVEN_DECISION.md) recover a shortest source word using only yes/no answers on free even lattices for the broader bounded-minimum rank-one class. This uses a different reduction; the four-block construction above preserves approximation factors.

# Reading a native minimum from parity measurements

Fix a dyadic degree $n$, an odd prime $p$, and an element $\omega$ of order $2n$ modulo $p$. Write $s(x)=\sum_i x_i\omega^i\bmod p$, $q(x)=\sum_i x_i^2$, and $\mu=\min\{q(x):x\ne0,\ s(x)=0\}$. Supply a numerical bound $B\ge\mu$. On the native family with $p<2^n$, take $B=n$ by the collision of two distinct binary words. Polynomial factors in $B$ below are charged at its numerical value.

There is a nonadaptive way to recover a shortest word even when the pricing procedure gives information on only a fraction of binary masks. The estimate involves that fraction at **one score of the true shell**. It places no condition on the work needed to decide an earlier empty shell.

## Isolate a signed word with a polynomial score range

Put $d=\lfloor\sqrt B\rfloor$ and $W_0=2^{\lceil\log_2(4nd)\rceil}$. Draw $w_i$ independently and uniformly from $1,\ldots,W_0$, and set $T(x)=\sum_i w_i x_i$. With probability at least $1/2$, the least score on the nonempty finite set $\{x:s(x)=0,\ q(x)=\mu\}$ is attained by exactly one word, including its sign.

To prove this, fix all weights except $w_i$. For each occupied digit $k\in[-d,d]$, keep the smallest intercept of the lines of slope $k$ coming from that digit. The lower envelope changes slope at most $2d$ times. A tie between minimizers that differ at coordinate $i$ requires $w_i$ to equal one of those breakpoints. Union over the coordinates bounds the probability of any tie by $2nd/W_0\le1/2$. The reasoning also works on any finite nonempty set of words with this digit bound.

Use $b=\lceil\log_2(2d+1)\rceil$ bits for each digit $x_i+d$. Denote the resulting injective encoding by $z(x)\in\mathbb F_2^D$, $D=nb$. For each $1\le e\le B$ try every integer score $|t|\le W_0 B$, since $\sum_i|x_i|\le q(x)$. This scan includes the winning pair $(\mu,t_*)$ without finding its score beforehand.

For a mask $a\in\mathbb F_2^D$, take the ordinary words satisfying

$$
 q(x)=e,\qquad T(x)=t,\qquad a\cdot z(x)=1\pmod 2 .
$$

At a winning singleton pair let $f$ denote its unique native word. The number of marked words with $s(x)=0$ is precisely the bit $a\cdot z(f)$. More generally its parity at any pair equals the corresponding bit of the bitwise XOR of the encodings of all native words there.

## An input-derived price at a scale of any order greater than one

Let $h\mid p-1$ be an affordable positive integer, and $G=(\mathbb F_p^\times)^h$. At fixed $(e,t,a)$ let $A$ count all marked words and $c_0$ their zero bin. For $y\in G$ **sum** the counts of all residues $s\ne0$ satisfying $s^h=y$ to obtain $c_y$. This pooling works with asymmetric scores and masks. In particular $A=c_0+\sum_y c_y$.

For $u\in G\setminus\{1\}$ set $D_y=c_y-c_{y/u}$. Reindexing the product gives

$$
 W=\prod_{y\in G} y^{D_y}=u^{c_0-A}\pmod p .
$$

If $c_0\in\{0,1\}$, compare $u^A W$ with $1,u$. The two possibilities are distinct even at order two. At order two the test gives the parity of $c_0$ for *every* score. Other orders determine the bit under the singleton bound. Physical checks at the end protect search at all other scores.

Here is a bounded algorithm to obtain the jump product. Use an input-computed $u$, for instance $h=1,u=-1$. Specify a jump budget $K$ and suppose each ordinary bin at the true energy is at most $C$, with $hC<p/2$. A native per-bin bound throughout the first shell satisfies this requirement asymptotically for polynomial $h$. Restrictions on score and mask only decrease the counts. [First-shell bound](NATIVE_TARGET_SELECTION.md)

1. A digit transfer indexed by spent energy, score and a single parity bit gives the exact augmentation $A$ and modular moments $S_j=\sum_x s(x)^j\bmod p$. Inserting digit $k$ translates the syndrome by $k\omega^i$, so the binomial theorem updates the moments. Every intermediate score lies in the same polynomial range. The positive moments of the key difference are $(1-u^j)S_{hj}$.
2. From the first $2K$ positive moments recover a proposed difference of support at most $K$ by a linear recurrence, polynomial factorization and a Vandermonde solve over $\mathbb F_p$. With actual support $k\le K$, the $k\times k$ Hankel matrix is a Vandermonde matrix times a nonsingular diagonal of weights times keys, times its transpose. This holds even if many of the moment indices are multiples of the order of $u$. Lift the weights to centered integers, require zero augmentation and keys in $G$. Under the bin bound all true nonzero jumps survive reduction.
3. Certify the lifted difference or return inconclusive. Choose $g^h=u$ by finite-field root finding. Let $F(\xi)=\sum_x\xi^{s(x)}$ for the same marked words. At a primitive $p$-th root, the Fourier value of the proposed pulled-back difference must equal

   $$
   \sum_{r^h=1}\bigl(F(\xi^r)-F(\xi^{rg})\bigr).
   $$

   The pullback gives weight $D_y$ at all $h$ roots of $X^h-y$, and weight zero at zero. Both sides have zero augmentation. For a nonzero integer discrepancy, no primitive conjugate is zero because the only degree-below-$p$ rational multiple of $\Phi_p$ is constant times $\Phi_p$. Its algebraic norm has absolute value at least one. If $H\ge 2$ bounds the conjugate magnitudes, at least half have magnitude at least $1/(2H)$. The digit transfer evaluates any chosen conjugate to rigorous absolute precision $1/(8H)$ in time polynomial in $\log H,n,B,\log p$ and the score range. One may take $H=2+2hA+h\sum_y|D_y|$. Independent random conjugates and a confidence budget certify the test with bounded error. A deterministic alternative applies when both true and proposed support are bounded in advance and enough moments are available for Vandermonde uniqueness. [Jump acquisition and precision](NATIVE_JUMP_DIRECTION_SEARCH.md)

The resulting per-mask work is polynomial in $n,B,h,K,\log p$ and the confidence bit count. Factoring $X^j-1$ over the finite field and testing its roots in $G$ also tries all scales of order $2\le j\le 2K+1$ for a polynomial factor in $K$. A successful test at any such scale suffices. The singleton argument uses no discrete logarithm. This improves the order required for decoding; it still charges recovery of the jump product.

## Readout on all masks at once

At a singleton pair write $z=z(f)$. First fix the random tape of a bounded classical pricing circuit; let $g(a)\in\{0,1\}$ be its conclusive flag and $b(a)$ its returned bit when conclusive. Initialize a uniform superposition over masks, compute the circuit, copy its flag, apply the sign $(-1)^{b(a)}$ on conclusive masks, and reverse the computation. Apply Hadamards to the mask register. The probability of seeing flag one and measuring $z$ is exactly

$$
 \left|2^{-D}\sum_a g(a)(-1)^{b(a)+a\cdot z}\right|^2 .
$$

In particular, correct replies on a fraction $\rho$ of the masks and erasures elsewhere give success $\rho^2$ per trial, including the cost of the flag. The same formula allows wrong answers when the signed correlation still has magnitude at least $\eta$, giving success at least $\eta^2$. It measures all coordinates of $f$ in one trial. A bounded classical circuit can be run reversibly at polynomial overhead. For a bounded-error implementation of the certified pricer one can fix common random coins for all mask inputs, first amplifying reliability on each fixed mask to error at most $\delta 2^{-D}$. A union bound costs $O(D+\log(1/\delta))$ confidence bits and controls the full superposition. The fixed-step implementation requires only classical randomized field arithmetic during this preparation.

There is also a classical recovery bound for reliable erasures. Draw uniformly random masks and collect independent conclusive equations $a\cdot z=b(a)$. While their rank is below $D-\lceil\log_2(2/\rho)\rceil$, their span occupies at most $\rho/2$ of all masks. Each draw therefore increases the rank with probability at least $\rho/2$. After $O((D+\log(1/\delta))/\rho)$ draws the desired rank has been reached with probability at least $1-\delta$, by comparison with independent Bernoulli trials. Enumerate the at most $4/\rho$ remaining encodings, discarding invalid digits. If the rank threshold is nonpositive this size bound holds from the start.

At every energy and score, decode and verify the nonzero word, its original congruence, score and energy. Keep the least verified energy. A failed verification or an erasure supplies no emptiness conclusion. Suppose a random score weighting has probability at least $\gamma>0$ of producing a singleton minimum score with signed readout correlation at least $\eta$. Take fresh weights in each round and try the polynomially many energies and scores. With exact circuit arithmetic, after $\lceil \log(1/\epsilon)/(\gamma\eta^2)\rceil$ rounds the miss probability is at most $\epsilon$. Confidence errors can be charged separately. In the certified case take $\eta=\rho$. Thus inverse-quasipolynomial $\gamma,\eta$ and quasipolynomial per-mask work suffice. Isolation alone guarantees the singleton with probability at least one half. It gives no lower bound on the correlation of an affordable pricing circuit there.

Physical verification also permits amplitude amplification. For a threshold $E$, prepare uniform weights, a uniform positive energy up to $B$, and a uniform score in its allowed global interval of size $R=2W_0B+1$. Run the clean readout and flag an outcome only if it passes all physical checks and its energy is at most $E$. These preparations can be padded to powers of two with constant success loss for energy and score. Each weight register already has a power-of-two range. If $E<\mu$, the accepting probability is exactly zero. If $E\ge\mu$, it is at least a constant times $\gamma\eta^2/(BR)$ under the coverage hypothesis, even if only one score per good weighting works. Randomized Grover iteration up to a constant times $\sqrt{BR/\gamma}/\eta$, interleaved with direct trials to handle high success probabilities, distinguishes the two cases with bounded error. Every success supplies a physical witness. Binary search with amplified confidence finds $\mu$ and its witness. The unitary and its inverse each use a bounded pricer; any shared random tape for certification is amplified over all its polynomial-bit input registers. This gives a query bound up to logarithmic confidence factors and does not assume access to a state conditioned on native membership.

## A circuit for all masks from one set of binary-field transfers

Here is a second input-derived bit estimator. Its cost includes $r=\operatorname{ord}_p(2)$ and a numerical rank budget $K\ge1$. Choose $\xi$ of order $p$ in $\mathbb F_{2^r}$. Given affordable $r$, a random monic degree-$r$ polynomial with an irreducibility test constructs a field in expected polynomial time. Exponentiating a random nonzero field element to $(2^r-1)/p$ gives a nontrivial $p$-th root with probability $1-1/p$. Retry or cap each step. A search with a degree budget can first test successive powers of two modulo $p$ up to that cap.

For a fixed score, energy and mask let $c_s$ count the marked words with syndrome $s$, and let $A=\sum_s c_s$. Group the nonzero residues into pairs $\{s,-s\}$. If $k$ is the number of pairs for which $c_s+c_{-s}$ is **odd**, then

$$
                  c_0\equiv A+k\pmod 2 .
$$

Write $F_a(X)=\sum_x X^{s(x)}$ over the binary field, summing the marked words, and put $b_j(a)=F_a(\xi^j)+F_a(\xi^{-j})$. Powering the single-coordinate factors and doing the energy, score and parity transfer gives these values. The sequence consists of the power sums of the $2k$ distinct reciprocal nodes belonging to the odd pairs. In particular $b_{-j}=b_j$, $b_0=0$ and $b_{2j}=b_j^2$.

Form the $2K$ by $2K$ matrix $T(a)_{ij}=b_{i-j}(a)$ for $0\le i,j<2K$. This is alternating, so its rank is even for every mask. When $k\le K$, write $V_{is}=(\xi^s)^i$ on the $2k$ nodes. Then $T=VPV^\mathsf T$ with $P$ the permutation interchanging reciprocal nodes. The rectangular Vandermonde matrix $V$ has full column rank, hence $\operatorname{rank}T=2k$. Use the bit

$$
              \widehat b(a)=\big(A+\operatorname{rank}T(a)/2\big)\bmod2 .
$$

This rule is correct whenever $k\le K$. The condition can be verified from $A\le K$, and also holds with a large population when equal parities cancel across reciprocal bins. Rank at a fixed cap does not certify the condition. If it holds on at least $1/2+\epsilon$ of the masks at an isolated score, arbitrary answers on the other masks still leave signed correlation at least $2\epsilon$. One can also use the measured correlation when the proxy is correct on more masks than the sufficient condition predicts.

**Compilation across masks.** Reduction of the mark indicator modulo two is exactly $a\cdot z(x)$. Thus $A(a)\bmod2$ and every $b_j(a)$ are binary-linear in $a$. Compute their values on a binary basis by $D$ digit transfers and use XORs for all subsequent mask queries. Only the $K$ odd indices below $2K$ need independent field values. The resulting explicit binary linear map $L$ has at most $1+rK$ output bits. On a quantum mask register the remaining work is an XOR circuit, field arithmetic, a matrix rank and their reversible cleanup. No residue table or exponential list of masks is implicit in this gate count.

There is an input-chosen classical family as well. The bit estimator factors through $La$. Characters outside $\operatorname{row}_{\mathbb F_2} L$ sum to zero on each fiber of $L$. Thus a minimum with nonzero Walsh coefficient must have its encoding in that explicit row space. Compute its rank $d_L$ before enumerating anything. At affordable $d_L$, test all $2^{d_L}$ encodings in that space for the original energy, score and congruence. Equivalently, an exact transform on $\operatorname{im}L$ gives the full nonzero Walsh spectrum. This costs $2^{d_L}\operatorname{poly}(n,B,r,K,\log p)$ at the given pair, and even a very small nonzero coefficient suffices for coverage. The quantum estimator can instead use inverse-quasipolynomial bias when the row space is large.

The field-degree cost of using a primitive $p$-th root directly matters. All primes of order at most $R$ divide $\prod_{j=1}^R(2^j-1)$. The number of such primes in the native interval starting at $2^{n/4}$ is $O(R^2/n)$ by taking logarithms. The following exact integer lift removes that field-degree cost.

## A small binary field at every native prime

Let $h_i$ be the centered integer representative of $\omega^i\bmod p$, and $V(x)=\sum_i h_i x_i$. On energy $e\le B$,

$$
 |V(x)|\le H_e=\lfloor p/2\rfloor e,\qquad
 s(x)=0\ \Longleftrightarrow\ V(x)=pj
 \quad\text{for some } |j|\le J_e=\lfloor H_e/p\rfloor .
$$

Choose $M=2^m-1>2H_B$, so $m=O(\log(pB))$. In $\mathbb F_{2^m}$ use an element of order $M$. It can be found by factoring $M$ once and testing element orders. Quantum integer factorization costs polynomial in $m$. A random nonzero field element is primitive with probability $\varphi(M)/M\ge1/(1+\log_2 M)$, since the $j$-th distinct prime factor is at least $j+1$. Alternatively choose a larger field and a random point: there are at most $H(H+1)/2$ nonzero elements of order at most $H=2H_B$, by summing the degrees of $X^i-1$. A field of size greater than $1+H(H+1)/(2\delta)$ gives sufficient order except with probability $\delta$, at polynomial bit cost without factorization.

Price $V-pj$ in the auxiliary cyclic group. Its residue vanishes exactly at the specified integer target. The base transfers depend only on the centered weights. Changing the target multiplies the evaluations at indices $\pm k$ by the known factors $\xi^{\mp kpj}$. The reciprocal-pair proof requires odd group order and distinct reciprocal nodes. Both hold here, including for composite $M$. All true minimum words are retained in the union over $O(B)$ input-computed targets. The binary-field degree, number of targets, and cost to compile the entire mask circuit are now polynomial in $n,B,\log p,K$. One may also use the centered representatives of $\kappa\omega^i$ for any known nonzero $\kappa\bmod p$.

To handle all integer targets in one transfer, multiply each marked Laurent polynomial by $\sum_{|j|\le J_e}X^{-pj}$. Every original native word contributes once to its constant coefficient. Its augmentation in characteristic two is unchanged. This pooled transfer covers the same native words in every choice of $\kappa$. Pooling may change the rank and the readout bias; the guarantee on the field degree requires neither of them to be small.

## An affine cut with guaranteed coverage at an isolated score

Augment the encoding by a leading one, writing $w(x)=(1,z(x))\in\mathbb F_2^{D+1}$. At a given energy and score, for one integer target or for the pooled transfer, let $P_v$ be the XOR of all encoding vectors in the integer bin $v$. With pooling these are bins of the shifted records $(x,j)$ with value $V(x)-pj$. Define

$$
 U=\bigoplus_v P_v,\qquad S=\operatorname{span}_{\mathbb F_2}\{P_v+P_{-v}:v>0\}.
$$

The exact inclusion $P_0\in U+S$ follows by pairing terms in the augmentation. At a singleton origin, $P_0=(1,z(f))$. At an empty origin, $P_0=0$. Thus a computed coset excluding zero certifies that the origin is occupied, and testing the encodings in a small coset recovers any isolated word there. This inclusion has no bound on the number of occupied bins.

The entire space $S$ can be acquired without listing bins. If all labels have absolute value at most $H$, evaluate at a uniform nonzero binary-field point $\alpha$ the vector Laurent polynomial

$$
 B(X)=\sum_v P_v(X^v+X^{-v}).
$$

Evaluate its coordinates using the digit transfer and expand the result in a binary basis of the field. Its binary coefficient rows span a subspace of $S$. For any binary mask $a$ nonorthogonal to $S$, $X^H a\cdot B(X)$ is a nonzero polynomial of degree at most $2H$. Choosing a field with $2^m-1\ge 2^{D+1}\,2H/\delta$ gives simultaneous equality of the computed row space with $S$ except with probability at most $\delta$, by the root bound and a union over masks. Only $m$ enters the cost; it is polynomial in the written input and confidence bits. The method needs no primitive element. A basis of $S^\perp$ gives explicit affine parity equations obeyed by the isolated native word.

Pooled cuts for several choices of $\kappa$ contain the **same** isolated encoding. Intersect them by binary elimination, charging the rank and size of the intersection. If its dimension is $d'$, exhaustive physical verification costs $2^{d'}\operatorname{poly}(n,B,\log p)$. This supplies an input test of whether a proposed family bounds the remaining search. The affine space may retain all the unknown bits. An unproved rank drop cannot be charged as progress.

There is a stronger way to combine different centers at this step. Fix $c=pj$ and use the unpooled integer transfer $F(X)=\sum_x w(x)X^{V(x)}$. Group **only the nonnative** words at distances $k=|V(x)-c|$ and write $S_c$ for the binary span of the resulting XOR vectors. Because $p\mid c$, a distance is a multiple of $p$ exactly when its word is native. At a random field element evaluate $\alpha^{-c}F(\alpha)+\alpha^c F(\alpha^{-1})$ and project its field coordinates onto the binary quotient by

$$
 \operatorname{span}\{\alpha^k+\alpha^{-k}:0<k\le H_e+|c|,\quad p\mid k\}.
$$

This quotient removes all native contributions, including those at the other integer targets. The zero-distance term already vanishes. There are $O(B)$ generators for $|c|\le H_e$. To prove the acquired rows span $S_c$, union-bound over masks and linear combinations of these generators. A mask hitting a nonnative coefficient gives a nonzero Laurent polynomial for every such combination, since the exponents are disjoint. With $H'=H_e+|c|$, a field of degree $D+O(B)+O(\log(2+H')+\log(1/\delta))$ suffices by the same root bound. The XOR of **all** native encodings at that score belongs to $U+S_c$, where $U$ is the original unpooled augmentation. Thus all these input-computed center cuts can be intersected without guessing the winning $j$. The bound on the dimension after intersection is still instance-dependent.

With higher-degree Boolean features, these same equations hold on the feature vector of the isolated word. The accompanying feature calculation recovers all 24 digit bits on a 93-word degree-eight slice where the linear-feature tests retain every word. Its energy and score were specified for that comparison. Successive affordable cuts on a general integral lattice have a separate height and total-work argument. [Reciprocal feature selection](RECIPROCAL_FEATURE_SELECTION.md) · [Successive cuts at arbitrary metric height](PARITY_CUT_COMPLEXITY.md)

A different calculation keeps linear digit features and learns their weights as functions of the integer distance. It recovers the same degree-eight word at one supplied carry. A separate extremum search proposes scale ratios for joint equations across lifts. [Polynomial weights and residual dimension](RECIPROCAL_COFACTOR_ROWS.md) · [Acquiring scale factors](RECIPROCAL_SCALE_ACQUISITION.md)

## Finite replay

The [input-only replay](../code/experiments/isolated_parity_readout.py) uses $n=4,p=73,\omega=10$ and the fixed score $T(x)=\sum_i(i+1)x_i$. Its first selector uses only $u=-1$, tries score bins with a work cap, and reconstructs words from sixteen nonadaptive binary masks at energy nine. It recovers $(2,0,1,-2)$ at score $-3$. Across the scan it skips twelve score slices and verifies seven distinct minima. A separate count certifies that energies one through eight are empty and direct enumeration verifies eight minima at nine. The finite price certificate charges the small populations of the tested bins. The proof above permits much larger populations provided their differences are affordable.

On a three-dimensional subspace of masks at the returned score, the measured signs with erasures are $(1,1,-1,0,-1,0,1,1)$. The exact Walsh sums in binary order are $(2,-2,0,0,0,0,6,2)$. The correct three-bit projection has amplitude $6/8$ and joint measurement probability $9/16$. This is a classical exact replay of the quantum amplitudes.

The [binary-field replay](../code/experiments/reciprocal_parity_rank.py) tests the full 16-bit encoding. At the selected energy nine and score $-3$, it computes the rank-based estimator on all 65,536 masks from sixteen basis transfers. With $K=3$, 10,240 answers are wrong, yet the coefficient of $(2,0,1,-2)$ is $45{,}056/65{,}536=11/16$. It is the unique largest absolute coefficient. The next magnitude is $5/16$. The corresponding ideal quantum measurement succeeds with probability $121/256$. At $K=1,2$ the largest coefficients give words that fail physical verification. The explicit map $L$ has rank six in these three trials, so each estimator takes only 64 distinct rank inputs. The full transform checks the compressed calculation.

As separate controls, the same program recovers squared minima nine and five for $p=73$ and $p=17$, respectively, and independently checks 3,525 marked slices on each fixture. At $p=17$ four nonzero integer jumps on one slice cancel completely in characteristic two. An undersized cap on a different slice yields an incorrect origin bit. These controls distinguish a proven price from a biased answer usable in a joint readout.

The [integer-lift replay](../code/experiments/lifted_parity_rank.py) searches all possible $j$ and returns the same two minima. At $p=73$ the winning shift is $j=1$; at $p=17$ it is $j=0$. At the selected six-word score for $p=73$, the affine cut rejects the eight false shifts before listing candidates and checks 16 candidates at $j=1$. The ranks give a deterministic check in this fixture: rank six exhausts the six-word population in nonzero pairs; at the surviving shift an observed rank five plus a verified word certifies the singleton and the full pair space. This small population also permits direct enumeration.

At degree 128, $p=4294968833,\ \omega=3579871529,\ B=6$, the replay uses $\mathbb F_{2^{35}}$. It evaluates a full 128-coordinate, energy-six digit product on the input-selected score 747 with one two-coordinate mask. Seven of the eleven words are marked. All five admissible integer shifts return bit zero and rank 14, confirmed by independent enumeration of that slice. This verifies the all-prime field construction and the actual restricted transfer; it does not locate the degree-128 minimum.

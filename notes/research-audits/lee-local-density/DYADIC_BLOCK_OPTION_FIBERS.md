# Signed block choices at the ramified prime

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), let \(\pi=1-X\), and fix a dyadic divisor \(Q\mid n\). A specified subset of the residue classes \(j\bmod Q\) is active. In an active class choose exactly one item from an arbitrary supplied list of signed positions \(\pm X^{j+Qt}\), \(0\le t<n/Q\). Inactive classes contribute zero. Let \(x\) be the resulting sum. A syndrome is given by an ordinary coefficient representative \(b\in R\) and an exponent \(e\ge0\). All unary linear checks in finite modules of 2-power order can be treated this way on a represented fiber: the kernel is an ideal \(\pi^e R\), since \(\pi\) is the unique prime above 2. If the checks are supplied as integral module maps, integer linear algebra tests consistency and computes a representative and the kernel.

**Theorem.** For every \(b,e\), the number of admissible words with \(x=b\bmod\pi^eR\), a witness if present, and the minimum of any sum of independently specified rational item costs can be computed deterministically in polynomial bit time. Signed lists may be asymmetric or empty. The input may give \(e\) in binary. For positive precision \(e\le n\), each surviving position in one class has a fixed initial string of low index bits; at most one further bit across the classes enters a binary linear constraint. For \(e>n\) the position in every active block is fixed by the syndrome.

The counting and optimization statements charge the actual input lists. The result applies to arbitrary prescribed syndromes. It complements the earlier count for a *uniformly drawn* syndrome and uses the standard repeated-root recursion for a sum of local costs. [Uniform-target bound](DYADIC_UNIFORM_SYNDROME_BOUND.md) · [Repeated-root recursion](../../manuscript/src/dyadic-decoding/ramified.tex)

## Reading position bits

For \(0\le e\le n\), the identity \(\pi^nR=2R\) identifies the syndrome condition with congruence modulo \((1+X)^e\) over \(\mathbb F_2\). Signs disappear. Write \(e=Qh+c\), \(0\le c<Q\), and \(Y=(1+X)^Q=1+X^Q\). The coefficient expansion is
\[
 b=\sum_{j<Q}X^j b_j(Y),\qquad
 [Y^k]b_j(Y)=\sum_{t<n/Q} b_{j+Qt}\binom tk \pmod2 .
\]
This binomial transform is invertible since translation by one is its own inverse over \(\mathbb F_2\). The polynomials \(X^j\) form a free basis over \(\mathbb F_2[Y]\) before truncation, and over \(\mathbb F_2[Y]/Y^{n/Q}\) in the ring of length \(n\). A chosen position in class \(j\) contributes \((1+Y)^t\) to \(b_j\). Hence congruence modulo \(Y^h\) is equivalent to agreement in coefficients \(0,\ldots,h-1\) separately in every class.

When \(h>0\), set \(H=2^{\lceil\log_2 h\rceil}\). In characteristic two,
\[
 (1+Y)^t=\prod_{i:\,t_i=1}(1+Y^{2^i}).
\]
At the powers \(2^i<h\), the received coefficients therefore give the low \(\log_2H\) bits \(t_i\) exactly. Form their representative \(t_0\in[0,H)\), and verify **all** received coefficients below \(h\) against \((1+Y)^{t_0}\). Inactive blocks must have zero in those coefficients. Each active list can now be filtered for \(t=t_0\bmod H\). This includes \(h=1\), where only the constant coefficient is tested, and \(h=n/Q\), where every physical position is fixed.

When \(c>0\), division by \(Y^h\) leaves one more condition:
\[
 \sum_{j<Q}X^j\big(v_j-[Y^h]b_j\big)=0\bmod(1+X)^c .
\]
Here \(v_j=\binom{t}{h}\bmod2\) on an active block and \(v_j=0\) otherwise. All terms of higher \(Y\)-degree have enough divisibility and drop out. If \(h\) is a positive power of two, \(v_j\) is the next bit of \(t\). If \(h>0\) is not a power of two, its binary expansion uses solely lower positions than \(\log_2 H\), so all \(v_j\) are already determined. At \(h=0\) there are no low-bit tests and \(v_j\) is the fixed active-block indicator. At \(c=0\) no extra constraint is needed. All surviving higher bits and both signs are constrained only by the supplied local menus.

## Reading signs and pricing the fiber

For \(e>n\), reduction mod 2 fixes the support \(S=\{i:b_i\ {\rm odd}\}\). It must give precisely one position per active block and none in an inactive block. Write \(w_+=\sum_{i\in S}X^i\). For \(n<e<2n\), a candidate has form \(x=w_+-2\sum s_iX^i\), with \(s_i=0\) off \(S\). Its sign choices therefore satisfy
\[
 \sum s_iX^i=(w_+-b)/2\bmod \pi^{e-n}R .
\]
This is an affine binary repeated-root check. Each sign is forced, forbidden or free according to its local list. For \(e\ge2n\), the coefficient residues modulo four fix both support and signs. Test the unique possible word in the original syndrome. For nonzero \(z=x-b\), put \(k=\min_i v_2(z_i)\). The valuation of \(z\) equals \(nk\) plus the first nonzero coefficient index of \((2^{-k}z)(1+T)\bmod2\); that second index is below \(n\). For \(z=0\) membership is automatic. This avoids calculations of size proportional to the numerical value of a huge \(e\).

In each binary branch, group the available local choices by the surviving bit. Count their sizes, or take the cheapest cost in each group. Absorb a representative of the affine check by flipping the two entries wherever that representative has a one. For a word \(u+X^h v\) of length \(2h\), divisibility by \((1+X)^c\) requires \(u+v\) to pass the length-\(h\) check of order \(c\) when \(c\le h\). When \(c>h\), it requires \(u=v\) and \(v\) to pass the check of order \(c-h\). This follows from \(X^h=1+(1+X)^h\). Pair positions across halves and combine their two-entry tables by these rules. For counting, sum products of compatible entries; for minimum cost, minimize sums. The root at length one allows only zero for order one. There are linearly many merges, and storing their attaining choices recovers a witness. The binomial data require at most \(O(n^2)\) elementary operations. All counts have \(O(n\log(2n+1))\) bits, and sums of the listed rational costs have polynomial bit length.

## Coupled graph scores and the homogeneous competitor

The unary syndrome may permit all assignments. For instance \(e=n\) and a prescribed support permit all signs on that support. A coupled graph score can already encode Independent Set in this case, even with a positive invariant metric and with the entire affine coset included in the optimization.

For a graph on \(s\ge4\) vertices, take \(s+1=d\) signed sites \(a_i=i+(2s+1)i^2\), \(0\le i\le s\), in dyadic degree \(n>2a_s\). Every positive difference \(a_j-a_i\) is distinct: reducing it mod \(2s+1\) determines \(j-i\), and division then determines \(j+i\). Prescribe \(b=\sum_iX^{a_i}\bmod 2R\). Write \(\sigma_i\) for the sign at site \(a_i\), and use \(\sigma_0\) as an anchor. The bits \(y_i=(1+\sigma_0\sigma_i)/2\) range over all assignments. The graph score
\[
 F(y)=2\!\sum_{\{i,j\}\in E} y_i y_j-\sum_{i=1}^s y_i
\]
has minimum \(-\alpha(G)\): removing a selected vertex involved in a selected edge strictly reduces \(F\).

Let \(J\) be the signed coefficient shift. Assign \(c_{a_i}=\deg(i)-1\) for \(i\ge1\) and \(c_{a_j-a_i}=1\) for graph edges \(1\le i<j\); other lags have coefficient zero. Set \(D=2\sum_k|c_k|\), \(M=(d+4)(D+1)\), and take Gram \(G=M I+\sum_k c_k(J^k+J^{-k})\). Its eigenvalues lie in \([M-D,M+D]\). On the sign words the exact energy is
\[
                 Md+4 F(y)-2|E|+2s .
\]
The use of \(n>2a_s\) prevents any second site pair from contributing through negacyclic wrap. Any other representative of the same coset has coefficient squared length at least \(d+4\), and \((M-D)(d+4)>(M+D)d\). Thus the displayed minimum is the actual affine optimum, computed on signs alone. But the homogeneous lattice contains \(2\) with energy \(4M\), whereas every sign word costs at least \((M-D)d>4M\). A positive orthogonal tag price only increases this separation. The calculation distinguishes an exact graph score from an SVP transfer whose homogeneous competitors must lose.

More generally, let \(q\) be any positive definite invariant unary metric, and let \(K=\pi^e J'\) where \(J'\) is an odd-index integral ideal. If a syndrome contains two signed words with different unsigned supports, it must have \(e<n\), so \(2J'\subseteq K\) and \(\mu_q(K)\le4\mu_q(J')\). If only signs differ, \(e<2n\) is necessary and \(4J'\subseteq K\), giving \(\mu_q(K)\le16\mu_q(J')\). These statements concern signed coefficient words. In comparing their energies to the homogeneous minimum, a centered first-track energy \(q(x)\) is required. An arbitrary shear can add a cross term depending on the tag.

There is a metric-independent restriction on attempts to put an entire binary affine family of fixed-support signs below the homogeneous minimum of a *pure dyadic* kernel. For such a family of dimension \(k>0\), each sign is a constant times a Walsh character of the \(k\) bits. Group coordinates by their character to write \(x=z_0+\sum_{g\ne0}\chi_g v_g\). The \(v_g\) are integral and nonzero on distinct, disjoint groups. At least \(k\) different characters occur because the map is injective. Orthogonality gives, for any center \(t\) and any positive definite \(q\),
\[
              \mathbb E q(x-t)=q(z_0-t)+\sum_{g\ne0}q(v_g).
\]
When \(e\le n\), \(2v_g\in K\), so strict affordability of every word at radius squared below \(\mu_q(K)\) implies \(k\le3\). When \(n<e<2n\), \(4v_g\in K\), giving \(k\le15\); \(e\ge2n\) fixes all signs. This bound allows arbitrary correlations given by affine binary signs and arbitrary centers or Gram matrices. A construction that keeps only a nonlinear subset of signed representatives can have different behavior. The presence of an odd ideal factor can also invalidate \(4v_g\in K\). [Earlier affine-sign and binary-code estimates](EXACT_AFFINE_FLOOR_LIMITS.md) · [Quasi-cyclic estimate](QC_BINARY_AFFINE_FLOOR.md)

## Exact checks

The standard-Python replay compares the algorithm with direct enumeration of signed block words and an independent successive exact division by \(1-X\). In degree four it verifies 24,564 counts across all syndromes of every order \(0\le e\le10\), all block divisors, and four menu/active-set patterns. In degree eight there are 5,852 fixed-seed comparisons through \(e=18\). Separate \(e=10^{100}\) tests exercise terminal valuation arithmetic. Three finite graph controls check the signed Gram energies against the independent-set score and the homogeneous competitor. [Run the replay](../../../code/research-audits/lee-local-density/check_dyadic_block_options.py)

## The capped first minimum with every tag included

Consider a full-rank \(R\)-submodule \(L\subset R^2\) given by an integral basis in the physical coefficient coordinates. Its pure first-track ideal is \(K=\{x:(x,0)\in L\}\). Assume \([R:K]\) is a power of two, so \(K=\pi^eR\), including \(e=0\). The tag projection of \(L\) can be any integral ideal. Give a positive rational Gram form \(q(x,y)\), a positive rational tag weight \(a\), and rational constants \(0<l\le u\) satisfying on the real coefficient space
\[
 l\big(q_0(x)+a q_0(y)\big)\le q(x,y)
 \le u\big(q_0(x)+a q_0(y)\big).
\]
Here \(q_0\) is ordinary squared coefficient length. These inequalities permit arbitrary cross terms and can be checked by rational positive-semidefiniteness tests. The coordinate chart is an input to this algorithm.

**Theorem.** For a positive rational cap \(B\), there is a deterministic algorithm that either reports that the squared first minimum of \(L\) exceeds \(B\), or returns its exact value and all shortest words. Its running time, including the output, is
\[
 (2n+1)^{O(1+B/(la)+u/l)}\operatorname{poly}(\beta,n),
\]
where \(\beta\) is the written bit length. In particular the cost is polynomial at constant tag budget and distortion. Polylogarithmic bounds on both parameters give quasipolynomial time. The syndrome selection rule plays no role.

**Proof.** Let \(M=2^{\lfloor e/n\rfloor}\). Since \(2R=\pi^nR\) up to a unit,
\[
  2MR\subseteq K\subseteq MR .
\]
The word \((2M,0)\) is a nonzero incumbent. List only through the squared radius \(U=\min\{B,q(2M,0)\}\). This keeps every shortest word when the first minimum is at most \(B\), and \(U\le4uM^2\).

Every affordable tag has \(q_0(y)\le U/(la)\). Enumerate all such integer words: their coefficient one-norm is at most \(\lfloor U/(la)\rfloor\), since \(|c|\le c^2\) for integers \(c\). For example, sums of that many entries chosen from \(0,\pm X^j\) cover the list. Reject excessive squared lengths and remove duplicates. For each retained \(y\), integer linear algebra on the given basis either proves the fiber empty or produces one \((x_0,y)\in L\). The possible first lanes form exactly \(x_0+K\). Take a coefficientwise least-absolute-value representative \(r\) of \(x_0\bmod M\), breaking ties consistently. Every admissible \(x\) then has \(x=r+Mv\) with \(v\in R\) and \(\|r\|_2\le\|x\|_2\). Hence
\[
 q_0(v)\le 4q_0(x)/M^2\le 4U/(lM^2)\le16u/l .
\]
Enumerate all integer \(v\) of one-norm at most \(\lfloor16u/l\rfloor\) by the same finite procedure. Verify \((r+Mv,y)\in L\) in the original basis and test its true cost \(q\le U\), discarding zero. If the list is nonempty retain all ties of least cost. An empty list implies the first minimum exceeds \(B\), since the incumbent would be present if \(B\ge q(2M,0)\). This proves the assertion, including fibers of even or otherwise undesired tags.

**Written size.** Compute the pure ideal and the projection by integer kernels and Hermite normal form. The projection onto the second lane gives the index identity
\[
 [R^2:L]=[R:K]\,[R:\operatorname{pr}_2L].
\]
Thus \(e=\log_2[R:K]\le\log_2[R^2:L]\). For an explicit integer basis, the bit length of the right-hand determinant, and hence the *numerical* value of \(e\), is polynomial in \(\beta,n\) by Hadamard's inequality. Writing \(M\), an incumbent, a fiber representative, and carrying out the rational comparisons all take polynomial bit length in these data and the written cap. One can obtain the uncapped first shell by taking \(B=q(2M,0)\); the bound above then uses this input-computable tag budget. Any cheaper known nonzero word gives a smaller cap for the same purpose.

There is also a compact-input version for \(L=\{(x,y):x-Hy\in\pi^eR\}\) with an explicit integral \(H\) but \(e\) encoded in binary. Choose an integer \(k\) of polynomial size in the bit length of \(B/l\) with \(2^k>2\sqrt{B/l}\). If \(\lfloor e/n\rfloor\le k\), use the preceding algorithm with \(x_0=Hy\). If \(\lfloor e/n\rfloor>k\), enumerate tags through \(B\) and center the coefficients of \(Hy\bmod 2^k\). Each fiber now has at most one candidate \(x\) through the cap because its coefficients have magnitude at most \(\sqrt{B/l}<2^{k-1}\). In either branch verify membership by testing the valuation of \(x-Hy\) against the binary integer \(e\), using the exact formula in “Reading signs and pricing the fiber” above. For \(x-Hy=0\) the test succeeds immediately. This version never constructs a modulus or incumbent with bit length proportional to an exponentially large compact exponent. An uncapped complexity statement in this representation must also account for the output length and the tag budget.

**Consequence for block floors.** Both block-floor constructions price a nonzero tag by \(a=\Theta(B)\), with bounded relative perturbation of the base score. Replacing their unary odd checks by any marked additive collection of purely dyadic checks therefore gives an actual polynomial-time first-minimum decision procedure in their explicit coefficient chart. Already at a root tag, if \(B>16\), then \(e\le2n\) leaves the zero-tag word \((4,0)\) of base cost 16. If \(e>2n\), the fiber fixes \(x\) modulo four, hence identifies at most one signed floor word with coefficients in \(\{0,1,-1\}\). The theorem handles all tags at the perturbed threshold without relying on a uniform choice of fiber. It applies to the integral two-track architecture, before any subsequent compiler. The pure dyadic ideal there is principal. [Original block construction](BLOCK_FLOOR_FIRST_MINIMUM.md) · [Two-sided construction](TWO_SIDED_BLOCK_FLOOR.md) · [Earlier uniform-syndrome bound](DYADIC_UNIFORM_SYNDROME_BOUND.md)

## What unramified Witt coordinates permit

Let \(\mathcal O=W(\mathbb F_{2^f})\) be the integers of the unramified extension of \(\mathbb Q_2\) of degree \(f\). For \(b\ge2\), a linear operator \(T\) on \((\mathcal O/2^b)^h\) satisfying \(T^n=-I\) exists exactly when \(n\mid h\). Every such operator is conjugate over \(\mathcal O/2^b\) to a direct sum of ordinary \(n\)-dimensional negacyclic shifts.

Indeed \(D=\mathcal O[X]/(X^n+1)\) is a discrete valuation ring with residue field \(\mathbb F_{2^f}\), uniformizer \(\pi=X-1\), and \((2)=(\pi)^n\). The translation \(X=1+Y\) gives the Eisenstein polynomial \(Y^n+2u(Y)\) with \(u(0)=1\). The quotient is a domain. It is finite over the local ring \(\mathcal O\), and reduction modulo two is \(\mathbb F_{2^f}[Y]/Y^n\), so its only maximal ideal is \((2,Y)\). Therefore \(u(Y)\) is a unit and \((2,Y)=(Y)\). This one-dimensional noetherian local domain with principal maximal ideal is a DVR. The operator gives the additive space a \(D\)-module structure. The finite-module structure theorem over this DVR decomposes it into \(D/\pi^vD\), \(1\le v\le bn\). On each summand the dimension over the residue field of \(2^{j-1}M/2^jM\) equals
\[
  \min\{n,\max(0,v-(j-1)n)\}.
\]
It is nonincreasing in \(j\). The full module is free over \(\mathcal O/2^b\), so its dimensions at \(j=1\) and \(j=b\) are both \(h\). Equality must hold on each nonzero summand, which for \(b\ge2\) forces \(v=bn\). Each summand is therefore \(D/2^bD\); in the power basis multiplication by \(X\) is the claimed shift. Conversely those shift blocks realize the relation. In particular no unramified scalar Witt coordinate gives a primitive negacyclic evaluation at precision four for \(n\ge2\).

If the operator is only additive, the same argument over \(\mathbb Z_2\) forces \(n\mid fh\) and describes the underlying additive shift blocks. At precision one smaller nilpotent blocks do occur, as in the binary recursion above. If truncated Witt or derivative data take values in a nonfree module, the conjugacy assertion need not apply, but a purely dyadic finite image with a marked additive map out of one coefficient lane still has kernel \(\pi^eR\). The capped algorithm depends on this kernel, independently of how carries are encoded. Conditions whose zero set fails to be additive and marked need a separate construction to define a lattice.

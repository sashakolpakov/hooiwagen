# Matching two projected energy caps at the true affine cube minimum

Alexander Kolpakov

On the ordinary coefficient cube over \(R=\mathbb Z[X]/(X^n+1)\), \(n\) a power of two, unconstrained affine CVP is coordinate rounding. Given an affine center and complementary rational orthogonal marked subspaces, consider a different question. Does one residual of the translated cube have both projected squared energies at most half the known affine minimum? Since the two energies add to the total, any such residual is a nearest one.

**This decision is NP-complete in fixed ring rank four, with an inverse-polynomial additive gap. Each named common residue class can be checked on both sides in deterministic polynomial bit time, and both marginal caps are individually attainable.** The physical Gram is the identity. The centers have coefficients zero or \(1/2\). The subspaces are specified by a field-linear graph over the dyadic field with polynomial-size integer data. A separate rank-two version uses the same diagonal and antidiagonal subspaces in every degree and has an exact-arithmetic distinction.

This tests an intermediate operation a recursion might request on shifted subproblems. On every instance in this note the homogeneous cube has the signed axes for its complete first shell. Its ordinary affine minimum is known as well. The hardness concerns selection among true nearest words using the two caps. [Earlier hard affine congruence at the rounding floor](../lee-local-density/FIXED_MODULUS_COUPLED_CVP.md) · [Earlier homogeneous conductor distinction](AFFINE_SIGNED_DOMINANCE_LIMIT.md)

## The sign constraint

Start with a signed NAE-3SAT instance with \(v\) variables and \(m>0\) clauses of three distinct variables. The monotone restriction on triples is already NP-complete. Use sites \(a_i=i+2v i^2\), \(1\le i\le v\), and \(L=a_v\). Nonzero ordered differences \(a_k-a_i\) are distinct. For positive difference, reduction modulo \(2v\) determines \(k-i\), then the difference determines \(k+i\). Put \(b_j=j(2L+1)\) and
\[
    H=\sum_{j=1}^{m}\sum_{i\text{ in clause }j} s_{ji}X^{b_j-a_i},
       \qquad A=[-H,\ 1],
\]
where \(s_{ji}=\pm1\) is the literal sign. Use dyadic \(n>b_m+L\), enlarged if necessary, so there is no wrap. Let \(\mathcal X=\{a_i\}\) and let \(\mathcal Y\) consist of all \(b_j+a_k-a_i\) with \(i\) in clause \(j\) and \(1\le k\le v\). In each disjoint clause band the central site has three contributions and each other occupied site has one. Write \(h=|\mathcal X|+|\mathcal Y|\le2n\). The degree and all numerical site positions are polynomial in the formula size. The signed convolution encoding has a direct predecessor in the fixed-modulus affine construction. [NAE-3SAT source](https://arxiv.org/abs/1908.04198) · [Clause sums from a convolution](../lee-local-density/FIXED_MODULUS_COUPLED_CVP.md)

Write \(z=(x,y)\in t+R^2\), where \(t\) has half coefficients at \(\mathcal X\) and \(\mathcal Y\) in the corresponding tracks, and zero elsewhere. In the nearest shell each half site gives a free sign times \(1/2\), and every other coefficient vanishes. At \(b_j\) the coefficient of \(Hx\) has size \(1/2\) exactly when the signed triple is nonmonochromatic. Every other occupied \(y\)-site can match its sole contribution. Therefore a nearest \(z\) has \(Az=0\) exactly when the chosen signs solve the formula (and the \(y\)-signs match). Also \(Az\in R\) on the entire translate, since the coefficient parities of \(H(2x)\) and \(2y\) agree.

## Two marked subspaces with cheap tests for every named class

Use the ambient translate \((z,w)\in(t+R^2)\times R^2\), with its original squared coefficient norm. Its true minimum is \(\mu=h/4\). Nearest words have \(w=0\), and every other grade is at least \(\mu+1\). Write \(i=X^{n/2}\), choose an even \(Q\) with \(d=Q^2+1>16n\) of polynomial size, and set
\[
       g=Q+i,\qquad B=I+d A^*A,\qquad M=(g/\bar g)\,B .
\]
Here the adjoint combines conjugation and transpose. The two orthogonal subspaces are the graph of \(M\) and its orthogonal complement in the four tracks. Both are full field subspaces of ring rank two. Coefficient multiplication by \(g/\bar g\) is unitary. At \(w=0\) the graph's squared projection is \(\langle z,(I+B^2)^{-1}z\rangle\), by least squares. It is at most \(\|z\|^2/2\), with equality exactly on \(\ker A\). Thus equal caps \(\mu/2\) on both projections accept exactly when there is a satisfying assignment.

For a nearest \(z\) with \(Az\ne0\), integrality gives \(\|Az\|\ge1\). Let \(u\) be the orthogonal projection of \(z\) onto \((\ker A)^\perp\). Then \(\|u\|^2\ge1/(1+\|H\|_1^2)\). The nonzero singular values of \(A\) are at least one because \(AA^*=I+HH^*\). On this row space the eigenvalues of \(B\) are at least \(1+d\). The complementary projected energy exceeds \(\mu/2\) by at least \(\|u\|^2/4\). A non-nearest ambient word has maximum of its two energies at least \((\mu+1)/2\). In particular on NO instances the optimum maximum exceeds the cap by at least \(1/[4(1+9m^2)]\). In the exact decision, nearest signs are polynomial-size witnesses and rational projection arithmetic verifies either cap in polynomial time. Both the caps and the margin are in the original coefficient squared norm.

A common class is an ambient representative modulo the sum of the two pure integral sublattices. Smith coordinates give a representative by normal form. The pure lattices have explicit coefficient bases
\[
       u\longmapsto(\bar g u,g B u),\qquad
       v\longmapsto(-\bar g B v,g v),\qquad u,v\in R^2 .
\]
Indeed \(g,\bar g\) are coprime in the Gaussian integers since common divisors divide \(2i\) and their norms are odd. Their Bézout identity holds in \(R\). Also \(B\equiv I\bmod g,\bar g\). Hence \(M z\) is integral precisely when \(z\in\bar gR^2\), and \(M^*w\) is integral precisely when \(w\in gR^2\). Each displayed basis has least singular value at least \(\sqrt d\) from its scalar block. For a named class, project its affine representative onto each arm and express the result in that arm's basis. If some translate is within radius \(\sqrt{\mu/2}\), all its basis coefficients have absolute value below \(1/2\), since \(d>16n\). Centered coefficient rounding returns the unique affordable point, and an exact norm check rejects an empty arm. The two recovered points sum to a common affine lift because their changes belong to the two pure lattices.

The graph cap alone is attained by every nearest ambient word. For the complementary cap, use the residual row \(\bar g w-g B z\). Its integral image on the unshifted cube is all of \(R^2\) by the same Bézout congruence. In the affine image, coefficient rounding gives a residual of squared norm at most \(n/2\), with an integral preimage by normal form. The distance from \((z,w)\) to the graph is at most \(\|w-Mz\|\), so this word has complementary energy at most \(n/(2d)<\mu/2\). These two marginal affirmative answers hold on NO instances as well. The second witness can have large energy on the opposite side.

The construction can fix the convolution and cut at each source variable count. Include every possible signed clause on triples of the original variables. Give each such clause two private variables and include five taps, three signed originals and two positive private taps. Use a Sidon set for all variables. An input formula activates both private half sites for each absent clause and leaves them at the unique nearest value zero for a present clause. An absent clause with any three fixed signs can always pick two extra signs so the five-sign sum is \(+1\) or \(-1\). The present clauses still impose NAE. Set the \(y\) half sites by the parity of the forward convolution on the active \(x\) sites. The central multiplicity is three or five, and all off-center terms occur singly. Choose the padded degree and Gaussian integer for the entire family at that source size. Only the affine center and its directly computed threshold change with the formula. Use the actual \(\|H\|_1\) in the margin for this larger convolution.

## A single total energy with an inverse-polynomial gap

Let \(E_+\) and \(E_-\) be the graph and complementary squared energies. Use the rational marked Gram with energy
\[
       q_\epsilon=(1-\epsilon)E_+ +(1+\epsilon)E_-,
       \qquad \epsilon=1/[4(n+1)] .
\]
The spectral condition number of this Gram is \((1+\epsilon)/(1-\epsilon)=1+O(1/n)\). In the fixed-convolution version the Gram is fixed at each source variable count. Its rational entries can be computed by polynomial-bit linear algebra.

On the ordinary nearest shell \(q_\epsilon=\mu+2\epsilon(E_--\mu/2)\). The YES minimum is exactly \(\mu\). On NO inputs every nearest word costs at least \(\mu+\epsilon/[2(1+\|H\|_1^2)]\). Outside that shell the cost is at least \((1-\epsilon)(\mu+1)\ge\mu+3/4\), using \(\mu\le n/2\). Thus a single affine closest-vector value distinguishes the two cases at inverse-polynomial additive precision. In a named class, every word through total cap \(\mu+1/2\) has each unweighted arm energy at most \((\mu+1/2)/(1-\epsilon)<d/4\). Rounding in both pure bases recovers the word and the tilted Gram verifies it. On the homogeneous direction lattice, every nonaxis costs at least \(2(1-\epsilon)>1+\epsilon\). Testing the signed axes therefore gives its entire first shell in polynomial time.

## Fixed diagonal split and exact precision

An exact NP-complete test already occurs in two tracks with the degree-independent splitting rule \(U_\pm=\{(u,\pm u)\}\). A named parity vector separates the arms into two independent translates of \(2\mathbb Z^n\) in sum and difference coordinates. Rounding evaluates both minima. At a nearest cube point the projected energies are
\[
       \frac{\mu}{2}\ \pm\ \sum_i x_i y_i .
\]
Reduce from monotone NAE-3SAT with each variable occurring four times. Give every clause its own slack sign, so its four-sign sum can be zero exactly when the original triple is nonmonochromatic. Assign distinct polynomial-size primes \(p_j>16\) to the clauses. For each original or private variable \(i\), take \(w_i=\sum_{j\ni i}1/p_j\). Its reduced numerator and denominator are individually polynomially bounded by the fixed occurrence bound. Use one site with nearest \(x_i=\pm 1/2\) and unique nearest \(y_i=w_i<1/2\). Both caps at \(\mu/2\) hold exactly when the signed sum of the \(w_i\) vanishes. After multiplication by \(\prod_jp_j\), reduction modulo \(p_j\) forces the four-sign sum for clause \(j\) to vanish since its magnitude is at most four. The converse follows by summation. [Bounded-occurrence monotone source](https://arxiv.org/abs/1908.04198)

The energy threshold can have small denominator as well. For each \(w_i=a_i/d_i>0\), add sites with \(x=0\) and unique nearest \(y\)-values whose squares sum to \(1/4-w_i^2\). Expand \(d_i^2-4a_i^2\) in binary, represent each even exponent by one square and each odd exponent by two equal squares, and divide the square roots by \(2d_i\). All values are strictly below \(1/2\). Each variable contributes \(1/2\) in total and the equal caps are quarter-integers. Pad unused sites to dyadic degree with zeros. The centers have individually polynomial numerators and denominators, though their common denominator can be large. Each marginal cap is attained by choosing the signs to make the sum nonpositive or nonnegative respectively.

For arbitrary rational centers on this fixed cut, the nearest-shell imbalance \(\sum_i x_i y_i\) equals a known constant plus a signed sum of independent weights of size at most \(1/4\). A site with a tied coordinate gives one free sign for the product, or zero. If neither coordinate ties, the product is fixed. For \(0<\eta\le1\), round each weight to a multiple of \(\eta/n\) and use signed subset-sum dynamic programming with predecessor recovery. There are \(O(1+n^2/\eta)\) integer grid positions per layer. Every true sum moves by at most \(\eta/2\), so minimizing the rounded distance to the desired value gives a genuine nearest word with imbalance error at most the optimum plus \(\eta\). This prices inverse-polynomial tolerance on the fixed diagonal cut. The four-track construction has hardness at inverse-polynomial tolerance for a cut that can depend on the source size.

## Which affine children can contain a homogeneous minimum

For a shortest vector \(w\) of a homogeneous parent lattice \(L\), project onto a rational subspace \(U\) with nonzero pure direction lattice \(K=L\cap U\). Put \(u=\pi_Uw\) and \(v=w-u\). Translating \(w\) by \(K\) proves that \(u\) is closest to zero in \(u+K\) when \(v\ne0\). The squared affine distance \(\rho^2=\operatorname{dist}(u,K)^2\) satisfies
\[
                \rho^2\le\|u\|^2\le\lambda_1(L)^2\le\lambda_1(K)^2 .
\]
If \(u+K\) has exact additive order two, then \(2u\in K\) and \(2v=2w-2u\) is a nonzero parent word. Hence \(\|v\|^2\ge\lambda_1(L)^2/4\) and \(\rho^2\le3\lambda_1(L)^2/4\).

For an ordinary one-dimensional tag the last constant is sharp. If \(2t\in K\), the extension generated by \(K\times0\) and \((t,\tau)\), with \(a=\|\tau\|^2>0\) in the orthogonal complement, has squared minimum \(\min\{\lambda_1(K)^2,4a,a+\operatorname{dist}(t,K)^2\}\). Separate the zero, nonzero even and odd tag coefficients. Some positive \(a\) makes a tag-one point shortest for an exact order-two class precisely when \(\rho^2\le3\lambda_1(K)^2/4\). A strict win over both other sectors requires strict inequality.

The translated cube above has \(\rho^2=h/4\) and direction minimum one. Even imposing \(Az=0\) before tagging leaves the pure vector \((1,H)\), of cost \(1+3m\). There are \(3v-2\) occupied \(y\)-sites per clause and \(h=v+m(3v-2)\). For \(v\ge5\), the affine rounding floor exceeds this pure cost. The same strict comparison holds when the two tracks have any positive scalar weights. The tilted instance likewise has affine cost at least \(h/4\) and direction minimum at most \(1+\epsilon\). These comparisons exclude an isometric transfer of the whole hard child into a minimum-bearing homogeneous fiber. A different construction would have to change the direction lattice or the relative costs. The scalar mark here preserves the direction lattice and both subspaces. An affine translate may move under the mark. [Earlier tagged embedding audit](../lee-local-density/AFFINE_CVP_EMBEDDING_AUDIT.md)

There is a direct search at the parent cap when the child is a written coefficient cube with \(m_0 I\preceq G\preceq M_0 I\). Center the target by coordinate rounding to \(e\), with \(|e_j|\le1/2\). For a word through \(B\le\lambda_1(K)^2\le M_0\), the integer correction \(z\) has \(\sum_j z_j^2\le4\|e+z\|^2\le4B/m_0\). The first inequality follows coordinate by coordinate from \(|z_j|\le2|e_j+z_j|\). Enumerating sums of at most \(\lfloor4B/m_0\rfloor\) signed axes and repricing in \(G\) gives every affordable lift. At fixed spectral ratio this costs polynomial time in the dimension and bit length. [General rounded-pairing search](../../PAIRING_SEARCH.md)

## Finite checks

At degree eight, exhaustive enumeration of all 1,024 ordinary nearest words gave six simultaneous matches. Ten translated class representatives returned the expected witnesses or cap failures by rational arm projection and rounding. At degree 32 all eight assignments to the three input signs forced a coefficient of magnitude \(3/2\) in the uniquely required output \(Hx\). For the fixed diagonal split, six Fano-plane clauses gave ten matching sign assignments out of 8,192 and the full seven gave zero out of 16,384. [Exact replay](../../../code/research-audits/dyadic-single-row/check_common_affine_cube_caps.py)

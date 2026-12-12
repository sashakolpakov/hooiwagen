# Isolating one shortest scalar orbit from a residue modulo \(1+i\)

Let \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic, and \(L\) a torsion-free marked \(R\)-module of ring rank \(r\). Its squared length \(q\) is positive, integral, and invariant under its scalar action \(J\). Write \(N=rn\), \(m=1+i\), and \(\mu=\min_{x\ne0}q(x)\). Multiplication by \(m\) is a similarity of squared scale two, since \(i=J^{n/2}\) is orthogonal, with transpose \(-i\). On the auxiliary ring \(R\) use the standard power-coefficient squared norm \(q_0\).

**Residue-list theorem.** Suppose we have a list in \(L/mL\) containing the residue of some shortest vector up to signed scalar rotation. Exact search and value reduce to a numerical oracle guaranteed correct on lattices with a **single shortest signed scalar orbit**. The queries have ring rank \(r+1\), the original conductor, and integral positive invariant Gram matrices. Work and calls outside the oracle are polynomial in the input length and list size. On queries outside its promise an oracle's arbitrary outputs have no power to create a false witness. The theorem charges acquiring or listing the residue classes separately. There are \(2^{N/2}\) classes in all. Exact-grade packing also permits individual promised queries to be transferred to [one prime check](EXACT_GRADE_ONE_CHECK.md), using a known incumbent to set the packing cutoff.

### Balanced affine query

For nonzero candidate residue \(t\), pick any representative and form the ordinary full-rank lattice
\[
 \Gamma_t=\{(x,u)\in L\oplus R:x\equiv ut\pmod {mL}\}.
\]
A shortest source vector has nonzero residue since every nonzero word in \(mL\) has energy at least \(2\mu\). Rotation of a shortest vector allows its residue to equal an advertised \(t\). At auxiliary scale \(a>0\) the pure payload words have energy at least \(2\mu\); the pure auxiliary words cost at least \(2a\), since no signed monomial annihilates a nonzero residue. Every mixed word costs at least \(\mu+a\). At \(a=\mu\) any desired \((x,1)\) ties at this common bound. A cross term can move it strictly below all the pure words. The following construction finds a sufficient scale for a threshold test even when \(\mu\) is unknown and the gap to the threshold is small.

For integer cutoff \(B\ge1\) put \(b=B+1/2\) and \(P=8192N^2\). Try positive rational scales \(a<b\) on a mesh graded toward both ends of this interval. For example take \(z_j=(1/4)(1+1/P)^j\) through the first \(z_j\ge b/2\) and retain \(z_j,b-z_j\) strictly between zero and \(b\), as well as \(b/2\). If \(\mu\le B\) then \(s=\min(\mu,b-\mu)\ge1/2\). Take the largest \(z_j\le s\), and use \(a=z_j\) or \(a=b-z_j\) on the appropriate end. This gives \(|a-\mu|\le s_a/P\), where \(s_a=\min(a,b-a)\). The grid has \(O(P\log(2B))\) entries and polynomial bit size.

Rational Gram–Schmidt on a basis of \(L\) gives orthogonal vectors which we divide by powers of two to obtain rational \(g_1,\ldots,g_N\) of lengths between \(1/2\) and one. For every \(x\) some choice of \(g\), with a choice of sign, has \(\langle x,g\rangle\ge\sqrt{q(x)}/(2\sqrt N)\). Write \(u=\sum_k u_k\zeta^k\) and define the scalar-invariant cross term
\[
  F_g(x,u)=\sum_{k=0}^{n-1}u_k\langle x,J^k g\rangle.
\]
The two cyclic sign factors agree at the seam, so simultaneous scalar rotation fixes the sum. Choose a power of two \(d_a\) between \(\sqrt a\) and \(2\sqrt a\) and use the positive invariant metric
\[
 Q(x,u)=q(x)+a q_0(u)-\epsilon F_g(x,u),\qquad
 \epsilon=\frac{s_a}{64N d_a}.
\]
Indeed \(|F_g|\le\sqrt{nq(x)q_0(u)}\), so the perturbation magnitude is at most \(s_a(q(x)+a q_0(u))/(128a)\).

Consider the good trial and the signed direction for a shortest \(x\) in the selected class. The test word \((x,1)\) gains at least \(s_a/(512N^{3/2})>|a-\mu|\). It lies strictly below \(\min(2\mu,2a)\), forcing every winner to be mixed. Write \(k=q_0(u)\). Before perturbation, its cost obeys
\[
 q(x)+ak < \frac{2a}{1-s_a/(128a)}
           \le 2a+2s_a/127.
\]
Since \(q(x)\ge\mu\ge a-s_a/P\), we have \(k=1\), and \(q(x)<a+2s_a/127<b\). Every winner has an auxiliary signed monomial and yields a genuine payload through the integer cutoff \(B\).

Clear rational denominators, then apply [positional Hermitian tie-breaking](INVARIANT_SEARCH_TO_VALUE.md) to this metric. It selects one common outer product for all its remaining minimizers and preserves their previous optimality. For a mixed word with \(q_0(u)=1\), the cross block of the outer product gives \(x\bar u\), exactly the payload with its auxiliary coordinate rotated to one. Thus this cross block identifies the entire scalar orbit and the query really has a unique shortest orbit. From its numerical answer, decode the packed cross block and check the proposed nonzero vector directly in \(L\) and against \(q\le B\). Malformed answers can be rejected without processing excess bits beyond the honest polynomial bound. Try both signs and all directions, scales and proposed classes. Binary search and a final threshold trial give exact value and search. When the oracle has bounded error, amplify the good trial; all positive certificates on other trials remain verifiable.

### What a Hermitian perturbation already separates

If a perturbed source metric has a single outer product \(H\) on its minimum set, congruence modulo \(mL\) separates its distinct scalar orbits. Indeed let nonantipodal minima \(x,y\) be congruent. Then \((x\pm y)/m\) both belong to \(L\) because \(m\mid2\). Their energies average to the minimum by the parallelogram law, so both have outer product \(H=xx^*=yy^*\). Write \(y=cx\) on the common field line, with \(c\bar c=1\). The outer product of \((x+y)/m\) implies \(c+\bar c=0\), hence \(c=\pm i\). The same applies after rotating a representative to align the two residue classes. Acquiring one such class is a separate problem.

### A two-orbit shell that coincides on shallow ramified affine classes

In degree \(16\), put \(p=97\), \(w=19\), \(w^{16}=-1\bmod p\), and use in the ordinary coefficient frame the fractional ideal
\[
   J=\mathbb Z^{16}+\frac1p\mathbb Z(1,w,\ldots,w^{15}).
\]
The last generator is multiplied by \(w^{-1}\) modulo integral coordinates under signed cyclic shift, giving the asserted ideal. In each of the 96 nonintegral cosets modulo \(R\), choose the unique vector whose numerator coordinates lie in \([-48,48]\). It minimizes the coefficient norm in that coset. The smallest numerator squared norm is \(97^2\), attained in 32 cosets. Their representatives are exactly the signed scalar rotations of \(u\), where
\[
 97u=(4,-21,-11,-15,6,17,32,26,9,-23,48,39,-35,14,-25,10).
\]
All nontrivial autocorrelations of \(u\) vanish and its squared coefficient norm is one. Thus \(u\bar u=1\). The integral unit shell consists of the 32 roots. These give exactly two shortest scalar orbits, and both have the same outer product. These finite assertions are checked by [the standard-library replay](../code/experiments/ramified_phase_twins.py).

Write \(\pi_0=1-\zeta_{32}\). For the 32 phases of \(u\), the values \(v_{\pi_0}(\zeta_{32}^j u-1)\) are \(1,2,4,6\) with multiplicities \(16,8,4,4\), respectively. The replay computes each valuation by exact division by \(1-X\) of the integral numerator. A division exists exactly when the sum of its coefficients is even; 97 is a unit at \(\pi_0\).

For arbitrary dyadic \(e\ge1\), extend this ideal to degree \(n=16e\) by sending \(\zeta_{32}\) to \(\zeta_{2n}^e\). Each of its \(e\) coefficient blocks belongs independently to \(J\). Orthogonality of these blocks proves the extended minimum is one, still in exactly two root orbits, with \(4n\) words in all and outer product one on both. Put \(\pi=1-\zeta_{2n}\). The extended ideal is locally the full ring at \(\pi\). Total ramification multiplies the recorded valuations by \(e\). Consequently the images of the two entire scalar orbits modulo \(\pi^k JR\) **coincide for every \(k\le6e=3n/8\)**. No new phase outside the old field improves this bound: relative to an aligning old phase, \(v_\pi(1-\zeta_{2n}^j)=2^{v_2(j)}<e\) if \(e\nmid j\). The ultrametric inequality gives the exact bound. These quotient tests therefore require linear depth to distinguish even these two orbits. At the first separating depth, a uniform right side hits either orbit with probability at most \(4n/2^{6e+1}\).

This is a bound on uniform target acquisition at this ramified quotient. An informed target can be much cheaper: for instance the integral root class is apparent in the stated coefficient presentation. Odd-prime hashes and adaptive inference about the displayed ideal require their own analysis.

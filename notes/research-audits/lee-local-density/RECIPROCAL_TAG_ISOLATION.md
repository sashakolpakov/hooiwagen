# A polynomial certificate for unwanted tags

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) dyadic. Take a dyadic divisor \(d\mid n\), \(d\ge8\), and \(k=a=3d/8\). Suppose a prime \(p\equiv-1\bmod 2n\) is given. Let \(\omega\in\mathbb F_{p^2}\) have order \(2n\), and write \(E(z)_j=z(\omega^{2j-1})\) for \(1\le j\le k\). Let \(D(z)\) be reduction in \(\mathbb F_2[X]/(X^d-1)\), and put \(v=1+\cdots+X^{d-1}\). For a syndrome \(s\in\mathbb F_{p^2}^k\), define the integral module and its base quadratic form by
\[
       D(x)=vD(y),\qquad E(x)=s E(y),\qquad
       q(x,y)=\|x\|_2^2+a\|y\|_2^2 .
\]
Products of field tuples are coordinatewise. The constraints are homogeneous over \(R\), with full ring rank two since they have finite index in \(R^2\). Integer kernel and Hermite normal form give a basis and the marked scalar action in polynomial bit time. Freeness is unnecessary.

**Tag test.** In deterministic polynomial time on \((n,d,p,\omega,s)\), one can certify that the nonzero ball through \(d+a\) consists precisely of signed monomial multiples of \((x,1)\) with \(E(x)=s\) and one signed coefficient per residue class modulo \(d\). For uniform \(s\), the test accepts except with probability at most
\[
         2n^2(2n+1)^{5d/8}/p^{3d/4}.
\]
This tends to zero as \(d\to\infty\), uniformly in \(p\ge2n-1\).

Indeed \(Xv=v\), so an odd tag requires all \(d\) parity blocks of \(x\) to be odd, giving \(\|x\|^2\ge d\). The only affordable odd tags are signed monomials, and equality then requires exactly one signed coefficient in each block. A zero tag requires total parity even. The reciprocal Lee theorem gives \(\|x\|^2\ge4k+2>d+a\) for a nonzero such word with \(E(x)=0\). An affordable nonzero even tag must have \(\|y\|^2=2\), since \(4a>d+a\) and \(\|y\|^2\) has the parity of its coefficient sum. Thus \(y=\pm X^i\pm X^j\), \(0\le i<j<n\). Every component of \(E(y)\) is nonzero because \(\omega^{2l-1}\) has order \(2n\) and \(0<j-i<n\). For each tag apply the reciprocal algorithm with parity zero and syndrome \(sE(y)\). Every possible \(x\) has Lee weight at most \(\|x\|^2\le d-a<2k\), so the decoder returns the only possible candidate. Check its squared cost and \(D(x)=0\). Reject iff one of the fewer than \(2n^2\) tags passes. For each tag its field syndrome is uniform, and at most \((2n+1)^{d-a}\) words have Lee weight at most \(d-a\), by padded signed-unit encodings. This proves the estimate and prices all failed trials. [Reciprocal Lee algorithm and kernel bound](../../../manuscripts/dyadic-decoding/reciprocal-lee.tex)

One may instead plant the syndrome using independent signed choices in the blocks. If at least \(2k\) blocks each have at least \(H\) equiprobable choices, condition on the others. Parity is fixed, and the map from the remaining choices to their syndrome is injective by unique Lee decoding at weight \(2k\). Thus the maximum probability of a syndrome is at most \(H^{-2k}\). The bad-label count gives failure at most \(2n^2(2n+1)^{d-a}H^{-2k}\), without any upper bound on \(p\). Covering a prescribed set of payloads also requires that their permitted completions can attain the chosen syndrome.

## Conditional hardness with an invariant metric

Suppose there is a polynomial-time way, on input a vertex count \(s_0\), to produce dyadic \(d\ge32s_0\) and \(n\ge d^{100}\) with \(n=\operatorname{poly}(s_0)\), and \(p\equiv-1\bmod 2n\), \(p\le Cn\) for fixed \(C\). Then independent set has a polynomial-time one-sided randomized many-one reduction to exact first-minimum decision for integral ring-rank-two modules with supplied dyadic action. The input graph enters the output metric. The close-prime supply over suitable polynomial-size degrees is a hypothesis. Merely finding a prime of size \(n^{O(1)}\) in the progression does not give the estimate below. Given suitable \(n\), there are \(O_C(1)\) candidates for \(p\); finite-field arithmetic and even a direct search for \(\omega\) take polynomial time under \(p=O(n)\).

Give each vertex \(1\le i\le s_0\) its own parity block and two permitted positive positions \(i+d b_{2i-1}\) and \(i+d b_{2i}\) (false and true), where \(b_j=j+4s_0 j^2\). To check uniqueness of lags, first orient a pair by its \(b\)-index \(u>v\); the physical difference is positive since the within-block residual difference has magnitude \(<s_0<d/2\). From the centered residue of the physical lag modulo \(d\) recover that difference, hence recover \(b_u-b_v\) exactly without a carry. Reducing the latter modulo \(4s_0\) gives \(u-v\) as a positive integer \(<2s_0\). Dividing by \(u-v\) gives \(1+4s_0(u+v)\), so both indices are determined. The maximum lag \(K\) is \(O(ds_0^3)\).

Give each remaining block a separate interval in the first half of the degree-\(n\) vector, of length \(\lfloor n/(8d)\rfloor\), farther than \(K\) from the payload and from all other intervals. Start beyond the payload and leave a gap of \(K+1\) between intervals; the total fits for large \(d\). Permitted positions in a filler block are the positions of its residue class in its interval, all with positive sign. Each block has at least \(c n/d^2\) choices consecutive in its own arithmetic progression.

### Mixing in the filler blocks

Fix any payload choices. Choose independent uniform allowed positions in all filler blocks. Their total field syndrome, including the fixed payload, has total variation distance from uniform at most
\[
       \tfrac12 p^k
       \left(\frac{C' k d^2\sqrt p\,\log(2n)}{n}\right)^{d-s_0}
\]
for an absolute \(C'\). For a nontrivial additive character of the tuple, the phase at one slot \(z=\omega^j\) is \(\operatorname{Tr}_{p^2/p}\sum_i c_i z^{2i-1}\) for some \(c_i\) not all zero. Over the algebraic closure of the norm-one torus this phase is the Laurent polynomial \(\sum_i(c_i z^{2i-1}+c_i^p z^{-(2i-1)})\). At zero and infinity its poles have order equal to the highest occupied odd degree, strictly smaller than \(p\). Thus its Artin–Schreier character is geometrically nontrivial. A torus-character twist is tame at zero and infinity, and leaves both Swan conductors unchanged. The complete mixed character sum over the norm-one group has magnitude \(O(k\sqrt p)\) by the Weil bound (equivalently the rank-one trace formula on this twice-punctured projective line). To see this twist intrinsically, the Lang isogeny of the norm-one torus has degree \(p+1\), prime to \(p\), and realizes the characters of its finite group of rational points. [Li, *Character sums over norm groups*](https://doi.org/10.1016/j.ffa.2004.06.006)

A fixed block runs over a coset of the subgroup generated by \(\omega^d\). Extend any character of the subgroup to the full cyclic group and expand the coset indicator by the characters of the quotient. Their normalized average gives the same complete-sum bound on the coset. An interval of consecutive powers costs an additional \(O(\log(2n))\) by character completion: the normalized \(\ell_1\) norm of an interval's discrete Fourier transform on a cyclic group of order \(N\) is \(O(1+\log N)\), by bounding the geometric sums at frequencies \(j\) by \(\min(N,N/(2\min(j,N-j)))\). Divide by the number of allowed locations to bound one block's bias, then multiply over independent blocks. Plancherel and Cauchy–Schwarz on the group of order \(p^{2k}\) give the displayed bound.

For \(p=O(n)\), \(d\le n^{1/100}\), this is \(n^{-\Omega(d)}\), since \(k=3d/8\), \(d-s_0\ge31d/32\), and the single-block bound is \(n^{-0.47+o(1)}\). The fraction of uniform syndromes absent from the support for a fixed payload is at most this distance. A union bound over all \(2^{s_0}\) payloads still leaves \(1-n^{-\Omega(d)}\) good syndromes. The reduction samples a uniform syndrome and performs the tag test, outputting a fixed NO instance on failure. It needs no filler and no solution to construct the query.

### Comparing the surviving words in the original metric

Let \(A\) be the permitted positions, \(B\) the true positions, and \(\mathcal L\) the positive lags between true positions of vertex pairs forming an input edge. Write \(P\) for the signed cyclic shift. Use the invariant rational quadratic perturbation
\[
 D_1(x,y)=-W\langle x,\mathbf1_A y\rangle
           -\langle x,\mathbf1_B y\rangle
           +2\sum_{l\in\mathcal L}\langle x,P^l x\rangle .
\]
The two indicator vectors act by multiplication in \(R\). All terms are invariant under simultaneous signed rotation; each root tag can be normalized to \(y=1\).

In the normalized slice, a signed one-per-block word has \(\langle x,\mathbf1_A\rangle\le d\), with equality precisely for fully permitted positive choices. On every signed one-per-block word the last two terms have total absolute value at most \(D_0=d(1+2|\mathcal L|)\), by the Lee bound for the linear term and Cauchy–Schwarz for the shifts. Set \(W=2D_0+2\). An invalid word then has \(D_1>-Wd+D_0\). On valid positive words the interval and lag choices give
\[
                D_1=-Wd-|U|+2\,|E_{\rm graph}(U)| ,
\]
where \(U\) is the set of true vertices. No wrap contributes between two permitted positions in the first half, and different filler intervals are too far apart to contribute a tested lag. When all assignments are present the optimum is \(-Wd-\alpha\), where \(\alpha\) is the independence number: deleting an endpoint of a present edge strictly decreases \(-|U|+2|E_{\rm graph}(U)|\). The same quantity \(-Wd-\alpha\) lower-bounds every valid cost even when assignments are missing.

Finally \(|D_1(x,y)|\le B_0 q(x,y)\) on the entire real space, where \(B_0=(W+1)n+2|\mathcal L|+1\), by the coefficient \(\ell_1\)-bound on the two multiplication operators, \(a\ge1\), and \(2\|x\|\|y\|\le\|x\|^2+\|y\|^2\). Set \(\epsilon=1/[4B_0(d+a+1)]\). Then \(q+\epsilon D_1\) is positive definite. A word of integral base cost at least \(d+a+1\) has perturbed cost at least \((1-\epsilon B_0)(d+a+1)>d+a\), uniformly even for arbitrarily large coordinates. At the accepted floor the comparison against \(d+a-\epsilon(Wd+b)\), for the requested positive independence bound \(b\le s_0\), is exactly the desired decision. Multiplying the Gram and threshold by twice the denominator of \(\epsilon\) makes the data integral with polynomial bit lengths. Conditional on the stated degree and prime supply, all accepted NO instances are sound and YES succeeds with probability \(1-n^{-\Omega(d)}\). The finitely many small input sizes can be treated directly.

### Finite checks

At \(n=16,d=8,p=31\), the replay enumerated all 513 possible even-block \(x\) of squared cost at most five and all 480 norm-two tags. Exactly 6,785 of \(31^6=887,503,681\) field syndromes have such a competitor. Among the 65,536 signed floor words, every syndrome was distinct and 1,024 were rejected. This small input does not exhibit multiple surviving lifts in one syndrome.

At \(n=262144,d=16,p=524287\), a separate location check encoded the three-vertex path with payload sites \(209,801,1778,3138,4883,7011\). The 15 pairwise lags were distinct. The edge lags were \(2337,3873\); every filler block had 128 permitted positions, and the last permitted position was \(122063<n/2\). At both extreme filler choices, all eight payload assignments had the exact predicted scores, with minimum \(-2\). A common signed rotation crossing the seam preserved every lag pairing. This tests the indexing and metric identities; it does not measure asymptotic Fourier mixing or enumerate that degree's ball. [Exact standard Python replay](../../../code/research-audits/lee-local-density/check_reciprocal_tags.py)

# Searching all leaf assignments in repeated modular comparisons

For the [single split-prime problem](MODULAR_SYMMETRY_SEARCH.md), let each [comparison tree](REPEATED_MODULAR_CUTS.md) have a root and at most one additional vertex with children. Each leaf can choose either parent. At \(k=O(\log^\ast n)\) updates, we can cover **all** these assignments, changes of root and field parameters in \(n^{O(k+1)}\operatorname{poly}(S)\) total time. The hypotheses are polynomial output energy and a polynomial menu of companions expressible in sufficiently few small integral features. Below we construct such a menu from the input. Choosing one that covers a minimum on every input remains open.

Using the children's shortest vectors as new inputs permits \(O(\log n\,\log^\ast n)\) adaptive rounds in the target time, including initialization. A degree-16 replay reaches the original minimum in the second round. [Adaptive search and its remaining coverage condition](ADAPTIVE_AGREEMENT_SEARCH.md)

## Computing children from local agreement

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(p=1\bmod 2n\) a prime. The original ideal is \(P=(p,X-\omega)\) with \(\omega\) of order \(2n\). The automorphism \(\sigma(\zeta)=\zeta^5\) has order \(m=n/2\), fixed field \(\mathbb Q(i)\), and two cycles on the primitive roots modulo \(p\). A window of length \(W\le m\) at \(\rho\) consists of \(\rho,\rho^5,\ldots,\rho^{5^{W-1}}\). Reduction of \(\sigma^j u\) at \(\rho\) gives the value of \(u\) at position \(j\).

Supply integral features \(g_1,\ldots,g_r\), an integer squared-energy cap \(B\ge1\), and \(1\le r<W\le m\). A window qualifies for \(f\) if on some \(r+1\) of its positions
\[
                 f(v)=\sum_{i=1}^r c_i g_i(v)\pmod p
\]
for a common vector \(c\in\mathbb F_p^r\). Both the positions and \(c\) may change between windows. Put
\[
 H_f=\lceil\sqrt{nB}\rceil,\qquad H_i=\max(1,\|g_i\|_1),\qquad
 U=(r+1)!\,H_f\prod_i H_i .
\]
If at least \(N\) distinct starts qualify, the sufficient lifting test is
\[
                p^{\lceil N/\binom W{r+1}\rceil}>U^n.                 \tag{1}
\]
This is an integer comparison. Neither the agreeing roots nor their modular coefficients are supplied.

For each set \(J\) of \(r+1\) offsets form \(M=(\sigma^j g_i)_{j\in J,i\le r}\) over \(K\). Choose a nonzero row \((a_j)\) in its left kernel. Compute the rational matrix of \(A_J(x)=\sum_{j\in J}a_j\sigma^j(x)\). HNF or Smith form gives the full integer lattice
\[
             L_J=\ker A_J\cap R\cap\{x:x(\omega)=0\bmod p\}.
\]
On each positive-dimensional child solve exact SVP with the inherited coefficient norm. Keep the least energy and its word. One may subtract the minimum offset from \(J\): applying the inverse common automorphism to both \(M\) and the augmented column preserves the rank inclusion proved next. Only \(\binom{W-1}{r}\) normalized patterns need searches; (1) uses the original pattern count.

To prove coverage, choose one witnessing pattern at each qualifying start. One fixed \(J\) occurs at least \(\lceil N/\binom W{r+1}\rceil\) times. Put \(d=\operatorname{rank}_K M\). At each of these roots the \(f\)-column belongs to the modular span of \(M\). All \((d+1)\)-minors of the augmentation vanish there, including at primes where \(M\) loses rank. Any nonzero such minor would contain the \(f\)-column and have absolute value at most \(U\) at every complex embedding, by determinant expansion and Cauchy–Schwarz. Its norm would be divisible by \(p\) once per distinct witnessing prime, contradicting (1). Thus the augmented rank equals \(d\) already over \(K\). **Every** left relation annihilates \(f\). No full-rank hypothesis on the features is needed.

The kernel of a nonzero difference operator of order \(s<m\) has dimension at most \(s\) over \(\mathbb Q(i)\). Induct on its largest exponent. If there is a nonzero root \(u\), substitute \(x=uy\); the new coefficients sum to zero. Using \(\sigma^j y-y=\sum_{i<j}\sigma^i(\sigma y-y)\) gives an operator of order \(s-1\) on \(\sigma y-y\), with nonzero leading coefficient. The latter difference map has a one-dimensional kernel over the fixed field. The order-zero case is nonzero scalar multiplication. It follows that \(\operatorname{rank}_{\mathbb Z}L_J\le2(W-1)\).

Field elimination and integer kernels cost polynomial bit time in the expanded inputs. In a child of dimension \(D\), exact \(3/4\)-LLL followed by sphere enumeration up to the first reduced basis length costs \(2^{O(D^2)}\operatorname{poly}(S)\). Every squared Gram–Schmidt length is at least \(2^{1-D}\) times the squared first length. Hence the total for a supplied feature list is
\[
               \binom{W-1}{r}\,2^{O(W^2)}\operatorname{poly}(S).      \tag{2}
\]
If a qualifying word has energy at most \(B\), a child returns a nonzero original vector of at most its energy. In particular a covered global minimum is recovered exactly. The children can also contain valid words outside the modular comparison family.

## Repeated trees

At one regular update write \(g,h\) for the current direction and the companion, \(b\) for the normalizing root, and \(t\) for the common parameter. For all children \(w\) of a fixed parent \(v\),
\[
 S_w=1+S_v\left((1-t)\frac{g(w)-g(b)}{g(v)}
                        +t\frac{h(w)-h(b)}{h(v)}\right).
\]
This is one affine function of \(g(w),h(w)\) throughout that parent's children. At children of the root the function is \((1-t)g(w)/g(b)+th(w)/h(b)\), which holds at \(b\) too. A common output scale preserves the conclusion.

Take the cycle avoiding \(\omega\). Suppose the seed and chosen companions there lie in the modular span of \(r\) supplied features including \(1\). With at most two parents per update, after \(k\) steps at most \(L=2^k\) linear combinations of the **same** features suffice. Each new parent choice refines the old partition, and one substitutes the old linear combination in the new affine formula. No intermediate lift needs to be small. The companions are chosen from the supplied menu; ordinary depth-two trees can have many more than two parents.

With \(W=rL+1\), every window on the cycle contains \(r+1\) positions from one part, giving \(N=m\) in (1). One can also use a smaller bound on the number of parts per window. If a single combination holds on a fraction \(\delta\) of a cycle with unrestricted complement, \(W\ge2(r+1)/\delta\) gives at least \(\delta m/2\) qualifying windows: sum their occupancy counts over all starts. In both cases the algorithm uses the features and the width, with no need to locate any particular part.

For \(p=2^{n/4+O(1)}\), \(B=n^{O(1)}\), features of polynomial numerical coefficient size, \(r=O(k+1)\) and \(k=O(\log^\ast n)\), test (1) passes for sufficiently large \(n\). Indeed \(\log U=O((r+1)\log n)\), \(W=O((k+1)2^k)\), and \(\binom W{r+1}=\exp(O((k+1)^2))\). The number of repeated starts eventually exceeds the permissible zero count for a nonzero minor. Both factors preceding \(\operatorname{poly}(S)\) in (2) are then polynomial in \(n\). Selecting \(k+1\) words from a polynomial menu costs \(n^{O(k+1)}\) overall. For \(k=O(\log\log n)\) the same estimates give quasipolynomial total cost and (1) still passes. These bounds include every leaf partition and all regular field trajectories through it.

For the [threshold menus](REPEATED_MODULAR_CUTS.md#an-instance-requiring-a-change-of-tree), all splits use one fixed order of the residues. The \(k\) thresholds make at most \(k+1\) intervals. Each update can additionally single out its two parent vertices, so \(L\le3k+1\) suffices on the cycle. With a bounded number of distinct features this keeps (1) valid and (2) quasipolynomial even at \(k=O(\log n)\).

## Prime-dependent starting words

The anchor coefficients may be large when their evaluations on the working cycle come from small features. For example, form the \(O(\log p)\) binary digit planes of the vector \((\omega^{-j}\bmod p)_{0\le j<n}\), using representatives in \([0,p)\). Each plane gives an integral polynomial \(d\) of energy at most \(n\). Choose \(a\in\{0,\ldots,n\}\) with \(d(\rho)+a\ne0\) at every root \(\rho\ne\omega\); at most \(n-1\) scalars are forbidden. With \(e_\omega=n^{-1}\sum_j\omega^{-j}X^j\bmod p\), take the centered integer lift of
\[
                 h=d+a-(d(\omega)+a)e_\omega\pmod p.
\]
It belongs to \(P\) and is regular at every other root. On the working cycle the small features \(1,d\) represent its evaluations. Polynomial bit work thus supplies a genuinely prime-dependent menu inside the stated time bound. Duplicate directions can be discarded. This proves regularity and pays for preparation. It gives no guarantee of sufficient agreement with a minimum.

Another option is a bounded generating menu, charging the released Theorem B(b) at its own bounded-error quasipolynomial cost. Rank-one semistability gives \(\eta_{\det}(P)=p^{1/n}=O(1)\) in the native range. The independent columns from B(b) have polynomial length. Append the original HNF columns after reducing them into the centered parallelepiped of these independent columns. The resulting words all have polynomial energy and together generate \(P\). Their evaluations span the non-forbidden root coordinates modulo \(p\). Choose a linear combination \(g\) with coefficients in \(\{0,\ldots,n\}\) regular at every non-forbidden root: assign the coefficients in turn, keeping each evaluation a nonzero affine polynomial in the remaining coefficients. Each root forbids at most one scalar when assigning its last variable. For every generator \(v\), some \(t\in\{0,\ldots,n\}\) also makes \(v+tg\) regular. These words together with \(g\) form the claimed menu. This alternative does not inherit the cheaper preparation cost of the digit menu. [Independent-column interface and height](TOTAL_COOLING_BOUND.md#2-a-coherent-warm-gaussian-with-polynomial-width-relative-to-b)

### Features taken directly from the dual of the prime ideal

The same search can use a fractional feature with a pole at one split prime. For \(c\in\mathbb F_p\) put
\[
       u_c=\frac1p\sum_{j=0}^{n-1}\operatorname{center}(c\omega^j)\zeta^j.
\]
It has \(q(u_c)\le n/4\) and lies in \(\bar P^{-1}\). Indeed the numerator modulo \(p\) vanishes at every primitive root except possibly \(\omega^{-1}\), by a geometric sum. Let \(D=\bar P\) be the prime at that exceptional root. At every other root \(\rho\), lift \(\rho\) to a root of \(X^n+1\) modulo \(p^2\), evaluate the numerator there, divide by \(p\), and reduce modulo \(p\). This computes the actual residue of \(u_c\) in polynomial bit time. A polynomial list of \(c\)'s, for instance powers of two with exponents through \(\lceil\log_2 p\rceil\), is affordable. One may shift each evaluation by a common scalar from \(\{0,\ldots,n\}\) to ensure regularity, set the native value at \(\omega\) to zero, fill the pole with a nonzero value, and interpolate an integral modular anchor. Away from these two exceptional roots its features are \(1,u_c\).

If all features are in \(D^{-1}\), omit windows meeting exceptional roots. One may use the cycle containing \(\omega\), which avoids \(\omega^{-1}\), and omit at most \(W\) starts. For any pattern \(J\), every augmented minor \(z\) satisfies
\[
                (z)\prod_{j\in J}\sigma^j D \ \subseteq\ R .
\]
Each determinant term uses at most one entry from each row, so the norm of the displayed denominator ideal is \(p^{r+1}\), even with several fractional features. A nonzero minor of complex size at most \(U\) can now have at most \(r+1+n\log U/\log p\) zeros away from these poles. Replace (1) by \(p^{\lceil N/\binom W{r+1}\rceil}>p^{r+1}U^n\); (2) and the native asymptotic rates are unchanged. This uses the one-prime denominator directly. Clearing every physical coefficient denominator by \(p\) would lose the lifting bound.

More generally take any integral ideal \(D\) clearing all the features. Compute its norm from its index, and the forbidden roots by evaluating its ideal basis modulo \(p\). Each forbidden root removes at most \(W\) starts. Use \(\operatorname{Norm}(D)^{r+1}U^n\) on the right of (1) by the same row argument. For example a known short nonzero \(g\) supplies the phase \(g/\bar g\), with absolute value one at every complex embedding and \(D=(\bar g)\) of norm at most \(q(g)^{n/2}\). The window test explicitly charges both the omitted roots and this denominator. Thus an artificial isometry computed from a short vector can supply a feature even when its coefficient denominators are large.

## A limit of the standard HNF anchors

For \(X^j-\operatorname{center}(\omega^j)\), use the features \(1,X^j\). For any tuple of these anchors its features, offset patterns, deterministically chosen left relations, and rational kernels are independent of \(p\). For the following count take each whole integer kernel before imposing \(P\). A subspace of dimension at most \(2W\) contains at most \((1+2\sqrt B)^{2W}\) integral points in the ball of squared radius \(B\), by packing disjoint radius-\(1/2\) balls in that subspace. At \(B=n\), each nonzero word accounts for \(O(\log n)\) primes in the native interval since \(p\mid N(f)\) and \(0<|N(f)|\le n^{n/2}\).

Union over \(n^{O(k+1)}\) feature tuples and the normalized patterns. At \(k=O(\log^\ast n)\) only quasipolynomially many primes can have **any** represented nonzero word of energy at most \(n\), even with arbitrary two-parent leaf assignments and unbounded intermediates. The native interval has exponentially many split primes and every one has a word through this cap by a collision of binary coefficient vectors. HNF-only starting words and companions therefore cannot give uniform coverage at this depth. With bounded feature count the same exclusion holds through \(k=O(\log n)\) for the one-order threshold menus. The count uses a prime-independent feature dictionary; neither the digit menu nor the general short-basis menu has that property. [Native prime count and energy cap](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

There is also a per-input count for a proposed ellipsoid-style progress argument. At the initial cap \(B=n\), the largest evaluation fiber among the \(2^n\) binary coefficient words has at least \(2^n/p\) members. Subtract one of them from all the others to obtain at least \(2^n/p-1\) distinct nonzero original words through the cap. Even **prime-dependent** children of rank at most \(2W\) contain at most \((1+2\sqrt n)^{2W}\) words apiece. At the short depth above, their entire union can cover only an exponentially small fraction of that ball. Thus the number of bounded words removed by ruling out these children cannot by itself supply constant-fraction progress at the initial cap. A guarantee aimed specifically at a minimizer or at a thinner shell remains possible.

The cross-prime count applies to represented paths and to candidates inside the window kernels. Extra candidates produced outside those kernels by a different search would require a separate analysis.

## An artificial comparison modulus for the original fixed-rank problem

The child construction also works directly on a supplied nonfree lattice \(\Lambda\subset K^s\) with its original positive definite rational metric \(G\). Here \(G\) is written in a supplied integral lattice basis. Clear a common denominator in its ambient power-basis coordinates, and in the supplied comparison features, so the compared components are integral. Apply the transformations below to those integral coordinates and retain the original metric on lattice-basis coefficients. For \(u^\top Gu\le B\), each integral basis coordinate satisfies \(|u_i|\le\sqrt{B(G^{-1})_{ii}}\). The triangle inequality in the supplied coordinate matrix gives explicit bounds on the complex absolute values of every compared component. All these bounds have polynomial encoding length, even for large metric height. The energy of a supplied nonzero basis column gives a cap containing a minimum.

Compute an integer \(U\) bounding every possible relevant augmented minor in absolute value at every embedding, by the same determinant expansion as above. Choose an even integer \(a>U\) and put
\[
                                Q=a^n+1.
\]
Its bit length is polynomial in the expanded input and the cap bit length. For each odd \(e\bmod 2n\), \(\zeta\mapsto a^e\) is a surjection \(R\to\mathbb Z/Q\mathbb Z\). At every prime dividing \(Q\), \(a\) has exact order \(2n\): its \(n\)-th power is \(-1\), the prime is odd and \(2n\) is a power of two. Hence distinct roots have unit differences modulo \(Q\). If one wants nonzero supplied anchor elements to evaluate to units, choose \(a\) also divisible by their absolute integral norms. Then \(Q\) is coprime to those norms at no additional asymptotic bit cost. All computations are deterministic and require no factorization.

If a nonzero integral minor \(z\) vanishes at even **one** such root modulo \(Q\), \((z)\) lies inside an additive kernel of index \(Q\), so \(Q\mid |N_K(z)|\). But \(|N_K(z)|\le U^n<Q\). Thus a single qualifying window forces the characteristic-zero rank inclusion. Over the composite modulus this follows by multilinearity: at the chosen root the target column is a linear combination of the feature columns, and every pure \((d+1)\)-minor of a characteristic-zero rank-\(d\) feature matrix is identically zero. This avoids using a field-rank argument over a ring with zero divisors.

Use a separate feature matrix and difference operator for each of the \(s\) components. The windows and their patterns may be different. Intersect the product of the rational kernels with **the supplied** \(\Lambda\), by solving the equations in its integral lattice basis. The child has integer rank at most \(2s(W-1)\). For at most \(r\) features per component (pad by zero if needed), all child minima cost
\[
           \binom{W-1}{r}^{s}\,2^{O(s^2W^2)}\operatorname{poly}(S).
\]
This includes exact optimization and recovery in the original metric. In particular \(k\) two-parent updates componentwise, with at most \(r=O(k+1)\) features for each chosen tuple, have \(W=r2^k+1\); for fixed \(s\) and \(k=O(\log^\ast n)\) the cost including polynomial-size input menus is \(n^{O_s(k+1)}\operatorname{poly}(S)\). If \(W>n/2\), direct exact SVP in rank \(sn\) fits the displayed exponential-in-\(s^2W^2\) budget. Clearing denominators during a modular update requires unit denominators on the trajectory; the underlying linear-agreement cut uses no divisions. The large auxiliary modulus makes the agreement test stringent. This extension covers words satisfying those comparisons and supplies no reason a global minimum must satisfy them.

For fixed integral features the rational kernels are independent of the large comparison modulus. One may make \(a\) divisible by the common clearing denominator as well to keep it invertible modulo \(Q\). Feature height bounds must be chosen before \(a\).

## Exact finite checks

Take \(n=32,\ \omega=132,\ p=132^{32}+1\), a split prime. Supply the features \(1+\theta\zeta,\zeta\) with \(\theta=\zeta^8\). The word \(f=\zeta-132\) agrees with a linear combination of the two features whose scalars depend only on \(\theta\) at the evaluation root, since \(1=(1+\theta\zeta)-\theta\zeta\). On each \(5\)-cycle the value of \(\theta\) alternates between two values. Every length-five window therefore qualifies. With \(B=132^2+1\), \(U=12\lceil\sqrt{32B}\rceil\) suffices, and (1) passes.

The replay takes the prime, root, features and cap as inputs to the search. It constructs saturated children for all six normalized patterns and enumerates their reduced Gram forms using exact rational arithmetic. Consecutive offsets \((0,1,2)\) give no word through the cap. Offsets \((0,2,4)\) recover squared length \(17425\). Independently \(P=(\zeta-132)\) since both ideals have index \(p\). AM–GM on the embeddings gives \(q(y)\ge p^{2/32}>132^2\) for every nonzero \(y\in P\), proving the integer optimum. This example checks the arithmetic cut; its prime lies outside the asymptotic native interval. [Executable PARI/GP replay](../code/experiments/agreement_window.gp)

At degree four a separate replay uses \(Q=444^4+1\), divisible by \(17^2\). On \(\Lambda=\{(x,y):y-\zeta x\in2R\}\) with \(q(x,y)=\|x\|^2+\|y\|^2+\|y-\zeta x\|^2\), the two component kernels retain four of the eight original minimizers of squared length two, including \((1,\zeta)\). It checks unit root differences, norm divisibility and 264 component comparisons over the composite ring. [Coupled-lattice replay](../code/experiments/composite_agreement.py)

There is a negative coverage test on the [degree-64 native instance](../code/experiments/native_cofactor.py). Use the first eight fractional binary digits of \((\omega^j\bmod p)/p\), applying the same regular shift and idempotent correction. Two updates with at most two parents each would put a minimizing word on at most four affine graphs in three of these features. Some graph would contain at least 16 of the 63 non-forbidden roots. For each of the 56 feature triples the replay partitions the roots into five blocks and verifies that every quadruple in each block determines a unique affine graph. Any 16 matches include four in one block. It fits these quadruples against all 64 rotations of the known minimum; negation just negates the affine coefficients. None of the 11,235,840 fits reaches 16. Thus even changing the trees, scalars and digit companion and allowing unbounded intermediate energies fails to reach any of the 128 minima in two steps for these eight features. This is an instance and menu restriction. [Exhaustive two-step coverage check](../code/experiments/digit_agreement.py)

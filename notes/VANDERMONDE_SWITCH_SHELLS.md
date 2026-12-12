# A common shortest shell for independently switched negacyclic checks

Let \(p\equiv1\bmod 2n\) be prime and \(n\) a power of two. Start with the consecutive half-set of checks at a primitive \(2n\)-th root \(\omega\). Fix a dyadic \(m\mid n\), \(m,e=n/m\ge2\), and a primitive \(2m\)-th root \(\beta\). Independently switch or keep the check in each reciprocal pair above \(\beta,\beta^{-1}\). All choices give Euclidean self-dual negacyclic codes of rate one half. Write \(J\) for the integer coefficient lattice, and \(a\) for the original half-set generator, with \(a\bar a=p\). In \(R_m=\mathbb Z[\zeta_{2m}]\) put
\[
  D=(p,\zeta_{2m}-\beta)(p,\zeta_{2m}-\beta^{-1}),\qquad E=\min_{0\ne f\in D}q(f),
\]
where \(q\) is the squared coefficient norm. [Jacobi generator and self-duality](HALF_RATE_CONJUGATE_SWITCHES.md)

**Theorem.** Fix \(L>0\) and a dyadic integer \(m>8L\), and take \(p\le n^L\). For all sufficiently large \(n\) the following hold.

1. One can prescribe \(2E=o(n)\) switches, leaving \(n/m-2E\) switches unrestricted, so that **every** resulting lattice has squared minimum \(pE\) and complete shortest shell
\[
              \{\,a\zeta_{2n}^{\,j} f:\ 0\le j<e,\ f\in\operatorname{Min}(D)\,\}.
\]
   A directly checkable sufficient condition is that the added checks contain \(E\) consecutive geometric lifts on each of the two eligible halves specified below. These explicit inputs admit deterministic polynomial-time exact SVP, including all ties.
2. If all \(e\) switches are independent fair bits, the same shell formula holds with probability at least \(1-\exp(-\Omega_{m,L}(n^{1-4L/m}))\). Computing the displayed shell is deterministic and polynomial in the input length. The probability of correctness is over the checks. This assertion does not certify an individual mask that fails the sufficient condition.

**The normalized minimum grows as a power of the dimension.** Every nonzero \(f\in D\) has \(|N(f)|\ge p^2\). Hence \(p^{4/m}\le E\le m\lceil p^{2/m}\rceil^2\), by AM–GM and the collision bound below. The determinant scale of the lifted code is \(p\). Thus all instances covered by the shell formula have normalized squared minimum \(\Theta_m(p^{4/m})=\Omega_m(n^{4/m})\). The positive power matters here because an algorithm that enumerates a coefficient ball in time \(n^{O(E)}\) gives no quasipolynomial guarantee at this radius.

The \(n/m\) available switches comprise a fraction \(2/m\) of all reciprocal pairs in the ring. The choice of the lower pair is part of this ensemble.

## Why the lower ideal controls the answer

Divide by \(a\) and put \(U=J/(a)\). Its valuations are \(+1\) at added checks and \(-1\) at removed checks, with zero elsewhere. Thus \(DR_n\subseteq U\subseteq D^{-1}R_n\). Write \(x=\sum_{j=0}^{e-1}\zeta_{2n}^j x_j\) with \(x_j\in D^{-1}\). The block norms add. A nonzero block has squared norm at least \(p^{-4/m}\) by AM–GM and \(ND=p^2\). Any \(q(x)\le E\) therefore has at most \(Ep^{4/m}\) nonzero blocks. Counting coefficient words with digits from zero through \(\lceil p^{2/m}\rceil\) modulo \(D\) gives \(E\le m\lceil p^{2/m}\rceil^2\). For fixed \(m>8L\), \(Ep^{4/m}=O_m(n^{8L/m})=o(e)\).

Every \(x\in U\) through this cap is integral, for every switch mask. Let \(y=px\), an integral polynomial. Write the lifts of \(\beta\) as \(r_i=r_0\theta^i\) with \(r_0=\omega^u,\ 0<u<2m\) odd and \(\theta=\omega^{2m}\) of order \(e\). The old checks in this fiber have \(0\le i<e/2\). Only these slots can acquire a negative valuation, so \(y(r_i)=0\bmod p\) for \(e/2\le i<e\). For the other fiber use \(\omega^{2m-u}\) and the same ordering. The same half is protected there. At all roots outside these fibers \(y\) vanishes modulo \(p\).

In one fiber the sequence is
\[
              y(r_i)=\sum_{j=0}^{e-1}r_0^j y_j(\beta)(\theta^j)^i
                        \pmod p.
\]
A sequence with \(t>0\) nonzero terms cannot vanish at \(t\) consecutive indices. The square Vandermonde matrix on the distinct \(\theta^j\) is invertible, including a diagonal factor for the starting index. This is the usual argument for the BCH bound. We have at most \(Ep^{4/m}\le e/2\) active terms. The protected half forces the sequence to vanish throughout both fibers. Hence \(y\in pR_n\) by complete splitting, and \(x\in R_n\). [Classical BCH bound, Theorem 2.1](https://cse.hkust.edu.hk/faculty/cding/JOURNALS/dm241.pdf#page=2)

Now at most \(E\) integer blocks of \(x\) are nonzero. In the eligible half \(e/2\le i<e\), an actual switch adds a positive check, so \(x(r_i)=0\bmod p\). If \(E\) consecutive such checks occur in each fiber, the same Vandermonde argument gives \(x_j(\beta)=x_j(\beta^{-1})=0\) for every \(j\). Thus all blocks lie in \(D\). Conversely every blockwise word in \(D\) belongs to \(U\). Orthogonality shows that the nonzero words through \(E\) consist precisely of one occupied block containing a shortest word of \(D\). The two runs concern different reciprocal pairs. In finite degrees it suffices that \(\lfloor Ep^{4/m}\rfloor\le e/2\) and the stated runs occur.

At fixed \(m\) the ideal \(D\) and its shortest shell are computable in polynomial bit time by exact lattice algorithms in dimension \(m\). For full enumeration find the minimum, then check all nonzero classes modulo \(2D\) by closest-vector search. Any class containing a shortest vector contains just its antipodal pair at that length by the parallelogram identity. The Jacobi generator is computable in polynomial time because \(p\le n^L\). Multiplication by it scales squared lengths by \(p\). [Exact lattice algorithms](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

## The probability calculation

Fix one fiber and a nonzero vector of residue coefficients in \(\mathbb F_p^e\) with support size \(t\le E\). On each disjoint interval of \(t\) eligible indices the Vandermonde argument guarantees at least one nonzero evaluation. There are at least \(\lfloor e/(2E)\rfloor\) such slots. Each is selected as an added check by an independent fair switch. Thus the probability this vector satisfies every selected check is at most \(2^{-\lfloor e/(2E)\rfloor}\). There are at most \((1+ep)^E\) vectors of support at most \(E\), by recording each as a padded list of position–coefficient pairs. A union bound over both fibers bounds the probability of an additional short word by
\[
                 2(1+ep)^E\,2^{-\lfloor e/(2E)\rfloor}.
\]
Here \(E=O_m(n^{4L/m})\), so \(E\log(ep)=o(e/E)\) since \(m>8L\). This proves the probability estimate without requiring either run to occur.

For any fixed \(K\ge1\), use \(T=\lfloor KE\rfloor\) in the same proof. The lattices \(U\) and the orthogonal sum of \(e\) copies of \(D\) have identical balls through \(KE\) if each eligible half contains \(T\) consecutively added checks and \(\lfloor KEp^{4/m}\rfloor\le e/2\). This second inequality holds eventually. The same high-probability conclusion follows for fair switches, with constants depending on \(K\). In the sum of copies of \(D\), every such word occupies at most \(\lfloor K\rfloor\) blocks. Packing gives at most \((1+2\sqrt K)^m\) choices per block. Fixed-dimensional enumeration lists the local ball in polynomial time; one can also enumerate all coefficient vectors through \(KE\) in dimension \(m\), using \(E\le n^{O_m(L)}\). Thus several shells and their multiplicities are available.

## A prescribed fraction of all pairs

The same theorem holds simultaneously in \(b\) distinct lower reciprocal pairs for any fixed \(b,m,L\) with \(m>8bL\). Now \(D\) is the product of the \(2b\) lower primes, so \(ND=p^{2b}\). There are \(be\) independent switches, a fraction \(\delta=2b/m\) of all reciprocal pairs. Take \(E=\mu(D)\). The estimates become
\[
     p^{4b/m}\le E\le m\lceil p^{2b/m}\rceil^2,\qquad
     E p^{4b/m}=o(e).
\]
Each of the \(2b\) fibers has the same protected half. The integrality proof applies at each, and \(E\) consecutively added checks on each enforce the entire lower ideal on every short block. This gives a deterministic family after prescribing \(2bE=o(n)\) switches. With independent fair switches the union bound acquires the factor \(2b\) in place of 2, giving failure probability at most \(\exp(-\Omega_{m,b,L}(n^{1-4bL/m}))\). No independence between fibers is required for that union bound.

Thus any fixed dyadic fraction \(\delta<1/(4L)\) can be used, by choosing \(m,b\) appropriately. The squared minimum divided by the determinant scale is \(\Theta_m(p^{2\delta})\). This describes coding instances at eligible split primes. It makes no distributional claim about keys of a cryptographic scheme.

## How many different lattices this includes

In fact **all** the guarded masks give different marked classes. Every candidate ideal contains the same nonempty finite set of shortest words of the extended lower ideal. If a unitary scalar takes one good ideal to another candidate, it takes the first shortest shell onto a set containing the common set, with the same cardinality. It therefore permutes that set and is a root of unity. This identifies the literal check ideal. Every nonempty good mask is ordinarily indecomposable. The denominator calculation below gives a second proof on a smaller family. [Finite-shell argument](GALOIS_SWITCH_RELATIONS.md) · [Indecomposability and search equivalence](VANDERMONDE_SHELL_RIGIDITY.md)

The deterministic prescription covers \(2^{e-2E}\) different check sets. To count classes that can be proved distinct, keep the two runs and change exactly
\[
                    r=\left\lfloor\frac{n\log_2(1.23)}{4\log_2p}\right\rfloor
\]
additional pairs. Distinct masks in this subfamily give a nontrivial unitary ideal quotient with denominator norm at most \(p^{2r}<1.23^n\). If principal it would have a unitary generator by the positive-unit theorem in this dyadic field. The odd-denominator shell bound forces that generator to be a root of unity, a contradiction. The quotient of a mask by its top involute is also nontrivial, since the allowed switch signs at antipodal indices are opposite. Its denominator norm is at most \(p^{2(2E+r)}<1.23^n\) for large \(n\), since \(E=o(n/\log p)\). As in the earlier decomposition argument, an ordinary orthogonal decomposition would supply a unitary generator for that quotient. Thus this subfamily consists of indecomposable Euclidean lattices in pairwise distinct marked ideal classes. Its size \(\binom{e-2E}{r}\) is at least \(\exp(\Omega_{m,L}(n\log\log n/\log n))\). [Decomposition and class argument](HALF_RATE_CONJUGATE_SWITCHES.md) · [Odd-denominator bound](DENOMINATOR_SHELL_REFINEMENT.md)

**Hidden numerical minimum.** Suppose \(p,m\) are known and the Gram matrix is given in any basis and at any positive rational squared scale. Under the deterministic run promise its numerical minimum is \(g_{\rm in}E\) with \(g_{\rm in}=(\det G)^{1/n}\). The unscaled check ideal has index \(p^{n/2}\) and squared minimum \(pE\). All primitive lower roots \(\beta\) are Galois conjugate, and these automorphisms act as signed permutations in the coefficient basis, so \(E\) depends only on \(m,p\). The same formula succeeds with the displayed probability in the fair-switch ensemble. This gives the value in the hidden metric. The search algorithm above returns vectors in the public coefficient chart. A separate hidden-vector theorem applies when the lower degree grows at least logarithmically with the modulus. [Hidden search theorem](HIDDEN_SIGNED_IDEAL_SVP.md)

## Hidden shortest-vector search at polynomially growing normalized minimum

The deterministic family also gives a hidden **search** theorem at this large minimum. Fix the lower pair, prescribe the two runs, and select a pool of
\[
                         s=\left\lfloor\frac{n}{16\lceil\log_2 p\rceil}\right\rfloor
\]
other reciprocal pairs in that fiber. Keep the original checks outside the runs and pool. The \(s\) pool choices are independent and unknown. The pool may be supplied or specified without any input advice, for example as the first \(s\) unused pairs ordered by old-check exponent. There are enough pairs for large \(n\), since \(2E=o(n/\log n)\) and \(e=n/m\) for fixed \(m\).

Impose the prescribed checks at all fixed positions and **both** checks at all pool positions to get the reference ideal \(F\). For each true check ideal \(J\), the ratio \(F/J\) is an integral ideal of norm \(p^s\). Its normalized norm factor is \(p^{2s/n}\le 2^{1/8}<2\). The reference-ideal lemma therefore recovers a coefficient chart in bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(S)\) time from the Gram and scalar action, even at unknown rational scale. Verify each model against the pool and prescribed checks by ideal equality, compute the shell in its public coordinates, and transport it back. For a canonically chosen pool one can try all eligible \(p\le n^L\), roots and lower pairs in polynomial time. On the true parameters one returned chart suffices. This gives all shortest vectors in the **written basis**. [Reference-ideal lemma and verified charts](HIDDEN_SIGNED_IDEAL_SVP.md)

Every one of these \(2^s\) choices gives an indecomposable lattice, and distinct choices give distinct marked ideal classes. The class and semilinear arguments above use denominator norms at most \(p^s\) and \(p^{2(2E+s)}\), respectively. Since \(2s\log_2 p\le n/8\), both are below \(1.23^n\) for sufficiently large \(n\). Every choice has switches because the two runs are present. Consequently hidden exact SVP is unconditionally quasipolynomial on \(2^{\Theta_L(n/\log n)}\) such marked classes with normalized squared minimum \(\Theta_m(p^{4/m})=\Omega_m(n^{4/m})\). For example Linnik's theorem allows \(p\le n^6\) for every sufficiently large dyadic \(n\). Taking \(m=64>8\cdot6\) gives an unconditional infinite family with normalized squared minimum at least \(p^{1/16}\ge (2n)^{1/16}\). The same construction works with the fixed collection of lower pairs in the previous section, giving normalized minimum \(\Theta_m(p^{2\delta})\). [Linnik's theorem](https://arxiv.org/abs/0906.2749)

A tower of relative ideal norms recovers the unknown locations even when their union is linear in the degree, under the promise of one switch per specified region. A quasipolynomial list of static coordinate pools of the size above covers a vanishing fraction of this family. [Adaptive location theorem and hidden-coordinate replay](ADAPTIVE_SWITCH_LOCATION.md)

## A certificate in dimension 4,096

Take \(n=4096,\ m=e=64,\ p=114689,\ \omega=80720,\ \beta=13298\). Exact enumeration gives \(E=6\) and 384 shortest words of \(D\). One is \(1+Y-Y^7-Y^{19}+Y^{25}+Y^{26}\). The fractional block count is at most 12, below the protected run of 32. Requiring six consecutive added checks in each eligible half leaves 52 independent switches. All \(2^{52}\) resulting lattices consequently have squared minimum **688,134** and **24,576** shortest vectors. The replay certifies the lower ideal's entire shell and verifies a Jacobi-lifted shortest word against all 2,048 checks of a 41-switch example. The count over all completions follows from the proof. [Exact classical replay](../code/experiments/vandermonde_switch_shell.py)

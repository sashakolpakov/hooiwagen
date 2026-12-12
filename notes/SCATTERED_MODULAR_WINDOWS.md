# Recovering a short word from scattered modular evaluations

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(P=(p,\zeta_{2n}-\omega)\) for a prime \(p\) at which \(\omega\) has order \(2n\). Give \(R\) its power-basis coefficient squared norm \(q\). Write \(\sigma(\zeta)=\zeta^5\) and \(D=n/2\). On either \(D\)-cycle of primitive roots, index the sites by \(\rho_{i+1}=\rho_i^5\).

Suppose a matrix \(A\in\mathbb F_p^{D\times r}\) is given. We seek the nonzero words \(f\in P\), \(q(f)\le B\), for which some unknown \(t\in\mathbb F_p^r\) satisfies

\[
                      f(\rho_i)=(At)_i
\]

on at least \(\beta D\) sites. The matrix can depend arbitrarily on \(p\). Its entries, a density lower bound and the energy cap suffice. The decoder can return the entire list under the finite conditions below. In particular it can recover a shortest vector if a supplied matrix covers one. The construction combines a counting argument on the cycle with the canonical filtration for cyclotomic module lattices. [Folded lattice construction](FOLDED_RESIDUE_WINDOWS.md) and [quantum filtration theorem, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

## Finding enough correct local equations

Set \(b=r+1\), \(L=\lceil 2b/\beta\rceil\), and let \(T\) be the least positive integer with

\[
                         p^{2T}>(bB)^{nb}.
\]

Use \(L\le D\) for the window construction. Let \(S\) be any agreement set of density at least \(\beta\). For the \(D\) cyclic intervals of length \(L\), the average number of elements of \(S\) is at least \(\beta L\). The function \(j\mapsto {j\choose b}\) is convex on the nonnegative integers, as seen by taking two forward differences. Double counting pairs of a start and a selected \(b\)-subset of agreeing offsets gives some
\(J=\{e_1,\ldots,e_b\}\subseteq[0,L-1]\) with at least

\[
 D\frac{\binom{\lfloor\beta L\rfloor}{b}}{\binom Lb}
 \ \ge\ D(\beta/2)^b
\]

starts \(i\) for which \(i+J\subseteq S\). The lower bound follows from \(\lfloor\beta L\rfloor-b+1\ge\beta L-b\ge\beta L/2\). Normalizing \(\min J=0\) translates the starts and preserves their count.

Write \(\delta=(\beta/2)^b\). A sufficient finite condition is \(\delta D\ge T\). The search tries the \(\binom{L-1}{b-1}\) normalized patterns. For each pattern try every cyclic interval of \(W=\lceil T/\delta\rceil\le D\) starts and every \(T\)-subset of that interval. Averaging shows that one such interval contains at least \(T\) correct starts. This costs at most

\[
                  {\binom{L-1}{b-1}} D\binom WT
\]

branches, including unsuccessful ones. For fixed \(r,\beta\) on the native prime range this is polynomially many filtration calls because \(T=O(\log(bB))\). The same search is valid with any better instance-specific lower bound on the number of correct starts. If \(L>D\), the small-dimension pricing described below can instead be done directly in the original \(n=2D\) coordinates.

## Pricing a branch

For selected starts \(I\), construct the following lattice in \(R^b\) with the sum coefficient metric. At \(\rho_i\), require the vector of ordinary evaluations to lie in the column span of the rows \(A_{i+e_j,:}\), taken as a \(b\)-by-\(r\) matrix. Each span is proper. The constraints are \(R\)-linear, and CRT gives their exact index \(p^c\), where \(c\) is the sum of their codimensions. This uses distinct **base** primes, allowing the offset sets in physical site coordinates to overlap. We use the full ring \(R\) in every copy so ordinary evaluation at \(\omega\) is legitimate. Membership in \(P\) is imposed on the physical word at the end.

Compute the canonical-filtration subspace \(H\) through normalized determinant \(\sqrt{bB}\). It is proper since \(\operatorname{covol}(M)^{2}=p^{2c}\ge p^{2T}>(bB)^{nb}\). On the branch of correct starts it contains the signal \((\sigma^{e_j}f)_{j=1}^b\). Indeed the signal has squared length at most \(bB\). If it survived in the quotient beyond the cutoff, its \(n\) root rotations there would be independent and have lengths at most \(\sqrt{bB}\). Their determinant would contradict the least normalized determinant of that quotient.

Choose any nonzero \(K\)-linear functional annihilating \(H\). Its coefficients \(c_j\) impose the exact equation \(\sum_j c_j\sigma^{e_j}f=0\). A nonzero skew operator of order \(a<D\) has kernel of dimension at most \(a\) over \(\mathbb Q(i)\). For a nonzero solution \(u\), substituting \(f=uv\) makes the new coefficients sum to zero. Expressing every \(\sigma^jv-v\) as a sum of shifts of \(\sigma v-v\) reduces the order by one, and \(\sigma-1\) has a one-dimensional kernel over the fixed field. The order-zero case is scalar multiplication. Thus the physical rational kernel has dimension at most \(2(L-1)\). [Skew kernel proof](AGREEMENT_WINDOW_SEARCH.md)

Choose that many or fewer independent physical coordinate rows of a rational basis of the kernel. Enumerate their integer values within \([-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\), reconstruct by exact linear algebra, and test integrality, energy and the original prime. To check the common-scalar agreement for a candidate word, enumerate at most \(r\) independent rows of \(A\), solve their equations for \(t\), and count all the site equations implied by each consistent system. A basis of the rows on a true matching set occurs in this enumeration. This also covers zero rows and the empty basis. Deduplicate candidates across branches. For the narrower objective of recovering a global minimum known to be covered, exact SVP on each kernel intersected with \(P\) suffices because every returned nonzero vector is feasible in the original problem.

For fixed \(r\), \(B=\operatorname{poly}(n)\), \(p\ge2^{n/4}\), and inverse density bounded by a fixed power of \(\log n\), the pattern search, filtration calls, pivot enumeration and verification have quasipolynomial total cost. The finite count condition holds for all sufficiently large \(n\) with these fixed parameter bounds. The filtration is the quantum step. The other operations are classical. The same argument applied to \(y=f^k\) uses \(q(y)\le n^{k-1}B^k\), which follows from convolution and \(\|f\|_1\le\sqrt{nB}\). Enumerate the bounded \(y\)'s on the small leaves and factor \(Z^k-y\) over \(K\). The finite threshold and the cost of the enumeration use this larger cap. In this variant \(y\in P\) for positive \(k\), and every root must pass the original tests on \(f\).

## A stronger two-site cut for sparse agreement

For \(r=1\) one can try every nonzero lag \(e\), even if it is nearly as long as the cycle. A resulting two-term relation has either zero kernel or a one-dimensional kernel over \(K^{\sigma^e}\), by dividing two nonzero solutions. This is a physical dimension bound of \(2\gcd(e,D)\). It can be two at a very long lag.

Fix any dyadic \(h\mid D\), \(h\ge2\). Suppose a word agrees on \(s\) positions and \(s_j\) of these lie in residue class \(j\bmod h\). There are exactly \(s^2-\sum_j s_j^2\) ordered pairs of agreeing sites with lag indivisible by \(h\). If

\[
             s^2-\sum_{j=0}^{h-1}s_j^2>(D-D/h)(T-1),
\]

some such lag occurs at least \(T\) times. Trying its \(T\)-subsets of starts costs at most \(D\binom DT\) trials across all lags. Every resulting nonzero kernel has physical dimension at most \(h\), since \(\gcd(e,D)\le h/2\). No agreeing indices or counts \(s_j\) are required as inputs. For \(h=2\), as few as \(O(\sqrt{D T})\) sufficiently evenly distributed agreements therefore suffice for a Gaussian line. More precisely, the condition is \(4s_0s_1>D(T-1)\).

There is also information in failure. If this search through a fixed cap returns no qualifying word, an eligible rank-one fit outside its coverage can only have

\[
                \max_j s_j\ \ge\
                s-\frac{(D-D/h)(T-1)}s .
\]

This follows from \(\sum s_j^2\le s\max s_j\). Thus an unresolved large agreement set must concentrate in one congruence class. Restricting the same table to that class can leave the remaining field component free. Turning this concentration into a sequence of cuts requires a further argument.

## What a supplied torus gives

On an input multiplicative coset each nonzero evaluation is a written offset times a coordinate character. Equality of two characters can be checked on the supplied generators. For any \(r\) chosen character classes, form \(A\) from their offset vectors, supported on their own sites. If those classes cover a sufficiently large part of the cycle, the theorem prices every bounded word in the coset, irrespective of the characters on the omitted sites. Check the original coset after recovery when that stronger membership statement is needed. This condition is computable from the window itself. It also applies to classes after taking a positive power, with the corresponding energy cost. [Joint character windows](JOINT_TORUS_WINDOWS.md)

For an arbitrary learned or supplied matrix, the agreement of a shortest word still needs proof or a costed source. A full-rank table may assign a different independent parameter to every site, and a rank-one fit supported on a single sparse subcycle can leave its scalar-field ambiguity. These cases are part of the remaining worst-case coverage question.

### How much does copying the guaranteed zero buy?

Suppose the only available equation is \(f(\omega)=0\). In the folded product it supplies one zero evaluation for each coordinate at its transported prime. The resulting module is exactly \(\prod_{j=1}^b \sigma^{e_j}P\). Each coordinate alone contains \(n\) independent rotations of a conjugate minimum, all of squared length \(\mu(P)\). Consequently any linear subspace retaining **all** product-lattice vectors of energy at most \(\mu(P)\) is already the whole space. The canonical cutoff at \(\sqrt{bB}\) is therefore full for \(B\ge\mu(P)\). This is an unconditional failure of that particular cut even with arbitrarily many copies.

The external tensor product has the corresponding property for independent choices in the factors. At product energy cap \(\mu(P)^b\), the simple tensors of those rotation bases span the full rational tensor space. Keeping the promise that all factors come from the **same** unknown word can change the linear span. It is precisely extra joint information, such as a proper local table on several images of that word, that the decoder above uses. The span calculation gives no lower bound for algorithms which keep that promise.

## Exact arithmetic on alternating sites

At \(n=16,p=65537,\omega=2,B=5\), construct a rank-one table on the cycle beginning at \(\omega^3\). Its even-indexed entries are \((\rho-2)(1+\rho^4)\). The odd-indexed entries come from a fixed pseudorandom seed. This design deliberately puts \(X-2\) among the possible matches. The decoder receives the table and threshold four, with no agreeing positions or common scalar. For each lag from one through three it tries all 70 four-start subsets.

One of the 210 trials produces a classical LLL certificate in the dual lattice. At lag two and starts \(\{0,2,4,6\}\) the relation has coefficients \(c_0=2+X^9\) and \(c_2=-2+X\). Their combined squared norm is ten. At each agreeing start the value \(c_0 f+c_2\sigma^2 f\) vanishes modulo the corresponding prime. Embedding-wise Cauchy–Schwarz and the geometric-mean bound give \(|N(c_0 f+c_2\sigma^2 f)|^2\le(10\cdot2B)^{16}<65537^8\), forcing exact vanishing there as a field element. The rational kernel has dimension four. Checking 221 physical-coordinate search nodes recovers eight energy-five words. Independent enumeration finds 32 native words through the cap, exactly eight of which meet the four-site requirement. The other 209 LLL tests are inconclusive. This finite test uses the dual norm certificate on the successful branch and independently checks its coverage of this designed table. [Reproduce the complete search](../code/experiments/scattered_modular_windows.py)

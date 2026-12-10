# Closed radius-one list decoding in an integral lattice

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** An integral lattice can have several points at distance at most one from a rational target. We give a quantum algorithm that returns only valid points on every run and returns the complete list with a prescribed probability. The construction includes the boundary of the ball. It uses the supplied-advice summand circuit proved in the [integral decoder chapter](INTEGRAL_DECODER.md) and the advice acquisition proved in the [Fourier/bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md). We reproduce the new rounding, cyclic extensions and boundary-covering argument in full.

Write \(b\) for a positive definite integral bilinear form on a rank-\(m\) lattice \(\Lambda\), where \(m\geq1\). Norms throughout this chapter are those of \(b\), and \(\Lambda^\#\) is its dual. A rational target is given in the submitted lattice basis. We use base-two logarithms. For \(0\leq\tau\leq1/2\), put
\[
 E_\tau(t)=\{z\in t+\Lambda:\|z\|\leq1-\tau\}.
 \tag{1}
\]
The corresponding lattice points are \(t-z\). Both membership and the final squared-norm inequality are checked exactly.

## 1. The previously proved quantum input

We use the following precise contract. Given an integral rank-\(r\) lattice \(J\) and \(r\) independent vectors of \(J^\#\) with squared norms at most a rational \(R\geq2\), the summand circuit returns pairwise orthogonal nonzero unimodular summands. Every returned summand is valid. With probability at least \(3/4\), the output is exactly the set of all indecomposable unimodular summands. Its cost is
\[
 \mathcal N(r,R)\operatorname{poly}(\beta),
 \qquad \log\mathcal N(r,R)=O(\log^2(4rR)),
 \tag{2}
\]
where \(\beta\) bounds the written input height and the polynomial exponent is absolute. All summands are given in actual integer bases. In particular, an integral rank-one unimodular summand has two generators, each of squared norm one, and every unit vector spans such a summand. These facts, including always-valid extraction from an unsuccessful quantum run, were proved in the preceding chapters.

For completeness, the numerical function in (2) is the one already used there: with
\(\lambda=\lceil\log(4rR)\rceil\), \(d=16\lambda^2\), \(\kappa\) the least integer satisfying \(2^\kappa\geq2dR\), \(w=r^2+1\), and \(\mu=r^2+\lceil\log(16\kappa(r+1))\rceil\), it is \(\mathcal N=2\mu w^{\kappa-2}\). We do not assume a new summand oracle.

In an integral lattice, two distinct unit lines are orthogonal. Indeed, the pairing of unit vectors is an integer of absolute value at most one; equality in Cauchy--Schwarz makes their lines identical. There are therefore at most \(r\) unit lines in rank \(r\). The proof below uses this bound to control actual output size.

## 2. Rounding and the cyclic integral extensions

First suppose an independent dual frame \(\chi_1,\ldots,\chi_m\in\Lambda^\#\) is supplied, with lengths at most \(R_1>0\), and \(R_1^2\in\mathbb Q\). Fix rational \(0<\tau\leq1/2\). Define
\[
 q=\min\{n\in\mathbb Z_{>0}:n^2\tau^2\geq4mR_1^2\},
 \qquad R=\max\{1/\tau,\ R_1^2+1/(4\tau)\}.
 \tag{3}
\]
Here \(R\geq2\), and both parameters are acquired by exact rational comparisons. The numerical factor \(q\) will be charged explicitly.

Reduce the coordinates of \(t\) modulo \(\mathbb Z\), if convenient; this leaves its coset unchanged. Let \(\widetilde\chi_i\) be the rational Gram--Schmidt vectors of the dual frame. Nearest-plane rounding in the basis \((\chi_i/q)\) gives \(t'\in q^{-1}\sum_i\mathbb Z\chi_i\) such that
\[
 t-t'=q^{-1}\sum_i a_i\widetilde\chi_i,
 \quad |a_i|\leq\tfrac12,
 \qquad \|t-t'\|\leq\frac{\sqrt mR_1}{2q}\leq\frac\tau4.
 \tag{4}
\]
This is an exact rational algorithm: in reverse order, round the residual coefficient along \(\widetilde\chi_i/q\) to an integer and subtract that integer multiple of the original vector \(\chi_i/q\). The final error has the displayed Gram--Schmidt coefficients. Orthogonality gives (4), since \(\|\widetilde\chi_i\|\leq\|\chi_i\|\).

Acquire the actual sublattice
\[
 \Lambda'=\{y\in\Lambda:b(y,t')\in\mathbb Z\}.
 \tag{5}
\]
Because \(qt'\in\Lambda^\#\), the image of \(y\mapsto b(y,t')\bmod\mathbb Z\) lies in \(q^{-1}\mathbb Z/\mathbb Z\). Integer normal forms compute its kernel and a vector \(v\in\Lambda\) generating the image. Its order divides \(q\). Consequently the \(q\) cosets
\[
 x_j+\Lambda',\qquad x_j=t'-jv,\quad 0\leq j<q,
 \tag{6}
\]
cover \(t'+\Lambda\); repetitions are harmless. Every \(x_j\) belongs to \(\Lambda'^\#\), and the original dual frame also belongs to this dual lattice.

For each \(j\), choose the unique rational \(\vartheta_j\in[\tau,1+\tau)\) such that \(b(x_j,x_j)+\vartheta_j\) is an integer. Introduce a rational orthogonal direction \(e_0\) of squared norm \(\vartheta_j\), and form the rank-\(m+1\) lattice
\[
 J_j=\Lambda'\oplus\mathbb Z(x_j+e_0).
 \tag{7}
\]
The direct sum in (7) is a statement about abelian groups. Its Gram on the displayed actual basis is integral: the mixed entries are \(b(y,x_j)\in\mathbb Z\), and its final diagonal is integral by construction. Its metric is positive definite because \(\vartheta_j>0\).

The required dual advice is explicit. Put \(\chi_0=e_0/\vartheta_j\), choose an integer \(n_i\) nearest to \(b(\chi_i,x_j)\), and set
\[
 \chi_i'=\chi_i+(n_i-b(\chi_i,x_j))\chi_0.
 \tag{8}
\]
For \(y\in\Lambda'\) and \(a\in\mathbb Z\), the pairings of \(\chi_0\) and \(\chi_i'\) with \(y+a(x_j+e_0)\) are respectively \(a\) and \(b(\chi_i,y)+an_i\), hence integers. These vectors are independent, and orthogonality gives
\[
 \|\chi_0\|^2=1/\vartheta_j\leq1/\tau,
 \qquad \|\chi_i'\|^2\leq R_1^2+1/(4\tau)\leq R.
 \tag{9}
\]
Thus (2) applies to every \(J_j\) with exactly the declared parameter \(R\).

## 3. The complete list inside radius \(1-\tau\)

For each \(j<q\), make
\[
 a=\left\lceil\tfrac12\log(q/\epsilon)\right\rceil
 \tag{10}
\]
independent summand-circuit calls, where \(0<\epsilon\leq1/2\). For each rank-one summand returned, inspect both signs of its unit generator. Keep a sign only if its coefficient along \(e_0\) is exactly one. It then has the form \(x+e_0\), where \(x\in x_j+\Lambda'\). Compute
\[
 z=x+t-t'
 \tag{11}
\]
and retain it only if \(b(z,z)\leq(1-\tau)^2\). Sort all retained vectors and remove repetitions. Equation (6) proves membership in \(t+\Lambda\) on every run, and the final test proves the radius condition. Unsuccessful quantum calls can omit answers but cannot create a false accepted answer.

Conversely let \(z\in E_\tau(t)\). Then \(z_+=z+t'-t\) belongs to one of the cosets (6), and
\[
 \|z_+\|\leq1-3\tau/4,
 \qquad
 \tau\leq\tfrac32\tau-\tfrac9{16}\tau^2
 \leq1-\|z_+\|^2\leq1<1+\tau.
 \tag{12}
\]
Since \(z_+-x_j\in\Lambda'\) and \(x_j\in\Lambda'^\#\), the difference \(\|z_+\|^2-\|x_j\|^2\) is an integer. Therefore \(1-\|z_+\|^2\) and \(\vartheta_j\) differ by an integer. They both lie in the same half-open interval \([\tau,1+\tau)\), so they are equal. This proves that \(z_++e_0\in J_j\) has norm one. A complete summand output for this \(j\) returns its line, and the sign test and (11) return \(z\).

For fixed \(j\), there are at most \(m+1\) unit vectors with vertical coefficient one: no two are opposite, so they belong to distinct unit lines. Consequently
\[
 |E_\tau(t)|\leq q(m+1).
 \tag{13}
\]
For each \(j\), the probability that all \(a\) independent calls are incomplete is at most \(4^{-a}\leq\epsilon/q\). A union bound over the \(q\) indices proves completeness probability at least \(1-\epsilon\). Sorting is performed on a padded list of at most \(aq(m+1)\) entries, so its cost is also charged.

All auxiliary arithmetic has polynomial original bit height. Rational Gram--Schmidt and nearest-plane coefficients are bounded by minors of the written frame and Gram. Equations (5)--(9) use normal forms, rational inverses and integers of polynomial bit length in the original data and \(\log q\). The height of \(R\) is polynomial in that of \(R_1^2,\tau\). Unit vectors of an acquired Gram have coordinate lengths bounded by its inverse Gram, so their output coordinates also have polynomial height. These observations apply independently to each \(j\); the numerical number of indices is not hidden in the bit bound.

**Theorem 1.** With supplied dual advice as above, the algorithm lists \(E_\tau(t)\), always soundly and completely with probability at least \(1-\epsilon\), at cost
\[
 q\,\mathcal N(m+1,R)\operatorname{poly}(\beta,\log(1/\epsilon)).
 \tag{14}
\]
Here \(\beta\) includes the original Gram, frame, target, \(\tau\) and \(R_1^2\). Loops and lists are padded to their declared bounds, so this is a uniform circuit family.

## 4. Rational shifts covering the closed unit ball

Set \(\tau=1/(10m)\). Let \(\widetilde e_i\) be the Gram--Schmidt vectors of the submitted basis of \(\Lambda\), and write \(\ell_i=\|\widetilde e_i\|^2>0\). Define rational shifts by
\[
 D_i=8\lceil4m\ell_i\rceil,
 \quad k_i=\min\{k\in\mathbb Z_{>0}:4mk^2\ell_i\geq D_i^2\},
 \quad w_i=(k_i/D_i)\widetilde e_i.
 \tag{15}
\]
These are exact rational constructions. The elementary inequality \(\lceil x\rceil\geq\sqrt x\) for \(x>0\) gives \(D_i/\sqrt{4m\ell_i}\geq8\). Rounding this last quantity upward to \(k_i\) changes it by a factor at most \(9/8\). Hence
\[
 \frac1{4m}\leq\|w_i\|^2
 \leq\frac{(9/8)^2}{4m}<\frac1{3m}.
 \tag{16}
\]

We claim that every \(z\in E_0(t)\) has \(z+w\in E_\tau(t+w)\) for some \(w\in\{0,\pm w_1,\ldots,\pm w_m\}\). If \(\|z\|\leq1/2\), use \(w=0\). Otherwise orthogonality and
\(\sum_i b(z,\widetilde e_i)^2/\ell_i=\|z\|^2\)
give an index and sign for which
\[
 b(z,w)\leq-\|z\|\|w\|/\sqrt m
 \leq-\|w\|/(2\sqrt m).
\]
Put \(\gamma=\sqrt m\|w\|\). By (16), \(1/2\leq\gamma\leq1/\sqrt3<3/5\), so \(\gamma(1-\gamma)>1/5\). It follows that
\[
 \|z+w\|^2\leq1-\gamma(1-\gamma)/m
 <1-1/(5m)<(1-1/(10m))^2.
 \tag{17}
\]
This proves the covering claim, including points with \(\|z\|=1\).

Run Theorem 1 for each of the \(2m+1\) targets \(t+w\), with failure allowance \(\epsilon/(2m+1)\). For each returned \(z'\), form \(z=z'-w\), check \(b(z,z)\leq1\), and sort and deduplicate. The result is sound on every run. The covering claim and a union bound prove completeness with probability at least \(1-\epsilon\). The shifts have polynomial original height by (15) and rational Gram--Schmidt; there is no irrational center or square-root rounding assumption.

**Theorem 2.** Closed radius-one decoding with the supplied frame costs
\[
 (2m+1)q\,\mathcal N(m+1,R)
 \operatorname{poly}(\beta,\log(1/\epsilon)),
 \tag{18}
\]
where (3) uses \(\tau=1/(10m)\). Every output is a subset of \(E_0(t)\), and it is the entire set with probability at least \(1-\epsilon\).

In particular, a frame of lengths at most \(12m\) gives
\[
 q=\lceil240m^{5/2}\rceil,
 \qquad R=\max\{10m,144m^2+5m/2\}\leq147m^2.
 \tag{19}
\]
Formula (2) then makes (18) \(\exp(O(\log^2(4m)))\operatorname{poly}(\beta,\log(1/\epsilon))\), with a fixed exponent on original bit height. The integer \(q\) is found by squared comparisons, not numerical evaluation of \(m^{5/2}\).

## 5. Acquired advice, list size and affine applications

The bootstrap chapter supplies a bounded-time, explicitly verified full \(12m\) dual frame from the original integral Gram, or signals failure with any prescribed probability. Its cost has the same quasi-polynomial dimensional bound and fixed polynomial dependence on original height. Allocate failure \(\epsilon/2\) to this acquisition and \(\epsilon/2\) to Theorem 2. On a signaled advice failure return the empty list. This remains sound, and gives the complete list with probability at least \(1-\epsilon\). Advice can be acquired once and reused for a finite family of rational targets on the same lattice; the failure allowances for their completeness are summed explicitly. The bootstrap uses only the earlier strict half-radius decoder, so this use introduces no circular dependency.

A dimension-only output bound is also elementary:
\[
 |E_0(t)|\leq\binom{m+5}{4}.
 \tag{20}
\]
Indeed, for distinct \(v,w\in E_0(t)\), their difference is a nonzero lattice vector of squared norm in \(\{1,2,3,4\}\). For each \(v\) form
\(f_v(y)=\prod_{j=1}^4(\|y\|^2-2b(v,y)+\|v\|^2-j)\).
Its value at \(v\) is \(24\), and at every other \(w\) is zero. These evaluation functions are linearly independent. Each is a polynomial of degree at most four in the \(m+1\) formal variables \((\|y\|^2,y_1,\ldots,y_m)\), a vector space of dimension \(\binom{m+5}{4}\). Possible algebraic relations among those formal variables can only reduce the dimension. This proves (20), independently of the covering construction.

We finally record the scaling needed for a rational affine lattice application. Let \(K\) be an acquired integer lattice in a rational vector space with positive rational form \(Q\). Its content \(c>0\) is the positive rational generator of the group generated by all entries of its Gram; equivalently, if \(DQ\) is integral on an actual basis with entry gcd \(g\), then \(c=g/D\). The form \(Q/c\) is integral. Theorem 2 therefore lists exactly the lattice points within squared \(Q\)-distance \(c\) of any rational center, on its completeness event.

For an affine lattice \(H_*+K\) and ambient rational reference \(H_0\), compute the \(Q\)-orthogonal projection \(t\) of \(H_0-H_*\) onto \(K_{\mathbb Q}\), and the perpendicular squared distance \(\delta^2\). For \(k\in K\),
\[
 Q(H_*+k-H_0)=Q(k-t)+\delta^2.
 \tag{21}
\]
Decode the kernel lattice at \(t\) in \(Q/c\), and filter by the exact total-distance condition desired. In particular, all completions of total squared distance at most \(c\) are found; the perpendicular term cannot be discarded. If \(\delta^2>c\), there are none in that ball. Rank zero is a direct test of the sole affine point. Further conditions, such as a prescribed polynomial coefficient identity or positive definiteness of a Gram matrix, are exact classical tests on each output. Their truth is not inferred from the decoder's probabilistic completeness.

## Sources and scope

This chapter gives the complete radius extension in primary Proposition 27.1 and Corollary 27.2, together with an elementary list-size bound and the explicit affine-radius accounting used in Gram completion. The integral extension and supplied-advice summand contract originate in primary Lemma 6.1 and Theorem 5.2, whose proofs are already developed in [INTEGRAL_DECODER.md](INTEGRAL_DECODER.md). Advice acquisition is proved in [DUAL_GAUSSIAN_BOOTSTRAP.md](DUAL_GAUSSIAN_BOOTSTRAP.md). All relevant operative primary passages and the entire decoder chapter were freshly read; the bootstrap's advice-acquisition and original-height arguments were freshly refreshed against its retained full review.

The primary is pinned at [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), with readable extraction SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The decoder and bootstrap dependencies are the published versions with SHA256 9b32395dc4144a0a305aee9a4ae3234757f2545ab402de0eec4b1bcd33146ee2 and 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a, respectively.

The result is a complete bounded-radius list procedure for an ordinary integral metric. It does not assert that a chosen metric family contains a useful original-word metric on every input. No mathematical program, experiment, test or build was used.

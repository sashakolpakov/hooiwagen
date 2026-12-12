# First-shell probes along ordinary neighbor walks

Alexander Kolpakov

Let \(L\) be positive definite even unimodular, of ordinary rank \(D=2k\) divisible by eight. Use \(Q(v)=\|v\|^2/2\), \(\mu(L)=\min_{v\ne0}\|v\|^2\), and \(\theta_L(z)=\sum_{v\in L}\exp(2\pi i zQ(v))\). Fix \(\alpha>0\) and assume \(\mu(L)\ge\alpha D\). At each step take a uniform ordinary Kneser neighbor of the current lattice for the designated odd prime, counting actual neighbors before quotient by isometry. Write \(L'\) for the endpoint. The primes may repeat or be chosen in advance as a function of the starting Gram.

**Theorem.** For any fixed \(h>0\), uniformly in the number of steps, the prescribed prime sequence and its numerical magnitudes,
\[
     \Pr\{\mu(L')\le(\log D)^h\}\le\exp[-\Omega_{\alpha,h}(D\log D)] .
\]
For a sufficiently small constant \(c_\alpha>0\), the probability of \(\mu(L')\le c_\alpha D\) is at most \(\exp[-\Omega_\alpha(D)]\). The same estimates bound the expected number of nonzero words through the respective caps.

There are polynomial-bit free dyadic marked rank-two examples of the same marked genus, each with linearly growing minimum, whose first occupied grades differ by a linear amount. The theorem applies to both even when their distinct Grams prescribe different prime sequences. A zero or nonzero shell observation at a random endpoint thus very rarely detects a low-energy word. An exactly evaluated Hecke aggregate can retain a nonzero rational contribution from these rare endpoints. [Level-one inputs with separated minima](../../EVEN_RANK_TWO_GRAPH.md#locally-isometric-even-rank-two-lattices-with-linearly-separated-minima)

## Counting one step

At odd \(p\), \(L/pL\) is split of dimension \(2k\) since its determinant is 1 and \(k\) is even. An isotropic line determines exactly one neighbor. Choose a representative \(s\) with \(Q(s)=0\bmod p^2\), adjusting a lift by \(pL\) using nonsingularity. The neighbor is the sum of \(\mathbb Zs/p\) and the inverse image in \(L\) of the line's perpendicular. A different isotropic lift of the same generator differs by \(p\) times a vector perpendicular to the line modulo \(p\), giving the same neighbor. [Kneser's method of neighbors](https://jvoight.github.io/articles/kneser-033024.pdf)

The number \(d\) of isotropic lines and the number \(d_0\) in a nonisotropic vector's perpendicular are
\[
 d=\frac{(p^{k-1}+1)(p^k-1)}{p-1},\qquad d_0=\frac{p^{2k-2}-1}{p-1}.
\]
For the first count, use split coordinates of quadratic form \(x\cdot y\), count zeros separately at \(x=0\) and \(x\ne0\), discard the zero vector and divide by \(p-1\). An odd-dimensional nonsingular form has \(p^{m-1}\) zeros in dimension \(m\), by quadratic-character orthogonality: the nontrivial Gaussian sums cancel when their scalar multiplier varies. The perpendicular of a nonzero isotropic vector has radical one and split quotient of dimension \(2k-2\). Its line count is \(1+p\,d_{2k-2}=d_0+p^{k-1}\), using \(d_{2k-2}\) for the split-space count. For the zero vector the count is \(d=d_0+p^{k-1}+p^{2k-2}\).

Write \(a_t=[q^t]\theta_L\) and \(a_u=0\) for positive nonintegral \(u\). Sum grade-\(t>0\) counts over the neighbors. Each new word \(v/p\notin L\) of that grade determines the unique line \(\mathbb F_p(v\bmod p)\) and lies in its neighbor. This contributes \(a_{p^2t}-a_t\). The old words contribute
\[
                 d_0a_t+{\bf1}_{p\mid t}p^{k-1}a_t+p^{2k-2}a_{t/p^2}
\]
by the three perpendicular counts. Consequently the ordinary neighbor average on theta is
\[
 K_p\theta=\frac{T_{p^2}\theta+(d_0-1)\theta}{d},\qquad
 a_t(T_mF)=\sum_{e\mid(m,t)}e^{k-1}a_{mt/e^2}(F).                 \tag{1}
\]
The constants agree since \(a_0(T_mF)=\sigma_{k-1}(m)a_0(F)\) and \(d=\sigma_{k-1}(p^2)+d_0-1\). This is the degree-one Eichler commutation relation in the stated Hecke normalization. [Hecke operators on theta series](https://people.maths.bris.ac.uk/~malhw/theta1.pdf)

Put \(H_m=T_m/\sigma_{k-1}(m)\). Each step is a convex combination of \(H_{p^2}\) and the identity. The multiplication law \(T_aT_b=\sum_{e\mid(a,b)}e^{k-1}T_{ab/e^2}\) has positive coefficients, which after normalization sum to one by applying it to the normalized Eisenstein series \(E_k\). If \(a,b\) are squares, then \(ab/e^2\) is a square. By conditional expectation the mean theta series at the endpoint of every fixed sequence is a convex combination of \(H_{v^2}\theta_L\). This includes backtracking and all repeated-prime terms.

## A bound uniform in the Hecke index

For \(1\le t\le D\) consider \(a_t(H_{v^2}\theta_L)\). When \(v\le D^C\), elementary packing gives
\[
 a_t(H_{v^2}\theta_L)\le 2v^2\left(3\sqrt{2t/\mu(L)}\right)^D.       \tag{2}
\]
Indeed a positive-index term \(a_{v^2t/e^2}\) in (1) is zero unless \(v/e\ge\sqrt{\mu(L)/(2t)}\). Otherwise the number of points in the ball of radius \(v\sqrt{2t}/e\) is at most \((1+2v\sqrt{2t/\mu(L)}/e)^D\), by disjoint balls at half the minimum length. The parenthesis is at most \(3v\sqrt{2t/\mu(L)}/e\). Divide by \(\sigma_{k-1}(v^2)\ge v^{2k-2}\) and sum \(e^{k-1-D}\), which gives a factor below two.

For large \(v\), write \(F=\theta_L-E_k\). This is a level-one cusp form. There is an absolute constant \(C_0\) such that
\[
                 \|F\|_{\rm Pet}\le \exp(C_0D\log D).
\]
Here the Petersson normalization is the integral on the usual fundamental domain with density \(y^{k-2}\,dx\,dy\). For \(y\ge\sqrt3/2\), packing using \(\mu(L)\ge2\) gives \(a_j(\theta_L)\le(1+2\sqrt{j})^D\). The Eisenstein coefficients are \((2\pi)^k\sigma_{k-1}(j)/[(k-1)!\zeta(k)]\) since \(4\mid k\); use \(\sigma_{k-1}(j)\le2j^{k-1}\). In the two Fourier tails, extract \(e^{-\pi y}\) and sum the remaining powers of \(j\) against \(e^{-c j}\) for an absolute \(c>0\). Their sum is at most \(\exp(O(D\log D))\), for example by the gamma integral. Integrating \(e^{-2\pi y}y^{k-2}\) gives the asserted norm bound. For any cusp form \(W\) of this weight and \(t\le D\), integration of its squared Fourier expansion over \(-1/2\le x\le1/2,\ 1\le y\le2\) gives \(|a_t(W)|\le e^{4\pi D}\|W\|_{\rm Pet}\).

The classical Hecke operators are self-adjoint on the cusp space. Deligne's bound on each simultaneous normalized eigenform gives \(\|H_{v^2}F\|_{\rm Pet}\le \tau(v^2)v^{-(k-1)}\|F\|_{\rm Pet}\), where \(\tau\) counts positive divisors. Also \(H_{v^2}E_k=E_k\). Thus
\[
 a_t(H_{v^2}\theta_L)\le
 \frac{2(2\pi)^k t^{k-1}}{(k-1)!}
       +\exp(O(D\log D))\,\tau(v^2)v^{-(k-1)}.                    \tag{3}
\]
The implied constant is absolute. [Deligne, *La conjecture de Weil I*, §8](https://numdam.org/articles/10.1007/BF02684373/) · [Classical level-one Hecke conventions, Chapter VII](https://www.math.purdue.edu/~jlipman/MA598/Serre-Course%20in%20Arithmetic.pdf)

Choose a sufficiently large fixed \(C\). At every \(v>D^C\) the second term of (3) is \(\exp[-\Omega(D\log D)]\), using even the crude bound \(\tau(v^2)\le2v\). By Stirling the first term is at most \(\operatorname{poly}(D)(2\pi e t/k)^k\). For \(2t\le(\log D)^h\), this term and (2) for \(v\le D^C\) are \(\exp[-\Omega_{\alpha,h}(D\log D)]\). For \(2t\le c_\alpha D\), take \(c_\alpha\) small enough that \(3\sqrt{c_\alpha/\alpha}<1\) and \(2\pi e c_\alpha<1\). Both ranges then give \(\exp[-\Omega_\alpha(D)]\). Sum over the positive grades through the cap, use the convex combination, and bound the probability by the expected number of words.

## What an observation costs

The endpoint bound is independent of the number of moves. A search observing \(N\) visited states of a prescribed schedule pays a factor \(N\) by a union bound; the events need not be independent. Randomizing the schedule before taking neighbors also preserves the bound. If the only path-dependent feedback is previous empty/nonempty low-shell tests, couple up to the first hit with the schedule on which every test is empty, conditioning on the schedule designer's coins. More generally, an adaptive search selecting among a fixed finite library of prime-sequence prefixes can union-bound over the library. The probability of a given hit on a chosen prefix is at most the hit probability on the corresponding precommitted path, by retaining only those trajectories on which the adaptive decisions match. This pays for every possible tested prefix. Unrestricted prime choices from intermediate Grams, arithmetic class readouts, and deliberate selection of an incident isotropic line have different costs and probability laws.

A short word already in the source is retained by a fresh \(p\)-neighbor with probability at least \(d_0/d\). Thus, given a low-shell **enumerator** for endpoints, a small prime can occasionally preserve a source witness, which can be checked in the source. Conversely a new short word in an endpoint need not be a source word. For example, if one can identify a primitive \(v\bmod p\) with \(Q(v)=p^2\) in the source, the line of \(v\bmod p\) selects a neighbor containing a vector of squared length two, irrespective of the source minimum. This mechanism deliberately biases the choice of line. Numerical evaluation of the target-specific Hecke sum is also stronger than sampling an endpoint. The theorem concerns low-shell observations under the specified probability law.

There is a complementary deterministic statement when every path respects the cyclotomic mark. For fixed \(C\), choose the separated pair in the first section via the simultaneous overideal gap for the unary inputs \(U_i\), using extension factor sufficiently large to retain the linear separation. More explicitly choose \(U_1\) from the simultaneous gap at budget \(C+\log2\), with \(\mu(U_1)>cn\), then fix a dyadic \(t>8/c\) and extend \(U_2\) from degree \(n/t\) using the budget \(t(C+\log2)\). Both overideal gaps remain a positive constant times \(n\), while \(\mu(E(U_1))\ge cn/2\) and \(\mu(E(U_2))\le2n/t\). For a marked endpoint \(M\) in the same rational space, let \(H=[M:M\cap E(U_i)]\). The annihilator ideal \(\mathfrak a\) of this finite quotient has \(N\mathfrak a\le H\): at each prime its valuation is the largest elementary-divisor exponent, bounded by the sum. Consequently
\[
 M\subseteq\mathfrak a^{-1}E(U_i)
       \subseteq(2\mathfrak a)^{-1}(U_i\oplus\bar U_i).
\]
When \(H\le e^{Cn}\) the simultaneous gap, also applied at the conjugate of \(\mathfrak a\), gives \(\mu(M)>a_C n\) on both inputs. This holds for every such endpoint. For a path the incoming index of the endpoint is bounded by the product of the incoming step indices, by intersecting all lattices in turn or using the directed index triangle inequality. Thus total incoming log index at most \(Cn\) suffices even for adaptively chosen marked paths. The all-local isometries of the two starting inputs match their marked local neighbor counts as well. [Simultaneous overideal gap and extension](../../THETA_LOCAL_DATA_GAP.md) · [Construction of the marked even unimodular lattice](../../EVEN_RANK_TWO_GRAPH.md#locally-isometric-even-rank-two-lattices-with-linearly-separated-minima)

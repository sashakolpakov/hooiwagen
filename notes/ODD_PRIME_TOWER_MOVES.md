# Recovering unknown binomial amplitudes on tower cuts

Let \(F=\mathbb Q(Y)\), where \(Y\) has order \(2m\) and \(m\) is a power of two. Write \(E\subseteq F\) for a lower field of degree \(k\). The search chooses the integer coefficients of additional binomial moves from the energy bound. For one unknown coefficient pair it covers arbitrary repetitions and inverses. In the degree-eight replay it finds a shortest vector missed by every dyadic-binomial direction from the same anchors.

The additional moves are integral binomials
\[
 h_\rho=A+C\rho,\qquad \rho\in\langle Y\rangle,\quad
 \operatorname{ord}(\rho)\ge4,\quad AC\ne0,\quad
 \gcd(A,C)=1,\quad U=\max(|A|,|C|)\ge2 .
\]
Both coefficients and the root may be unknown. In addition allow the products, inverses and roots of unity from the circular-move search. Those moves have zero valuation at every odd prime of \(F\). A chart also allows an arbitrary multiplier in \(E^\times\). The results below give finite searches for nonzero targets represented in the stated families. Each recovered chart is priced with the original congruence and metric. [Circular moves](CIRCULAR_TOWER_MOVES.md) and [tower cuts](MULTIPLICATIVE_TOWER_CUTS.md)

Write \(N_{\rm odd}(h)\) for the odd part of the positive absolute norm of an integral element. With \(M=\operatorname{ord}(\rho)/2\), the minimal polynomial of \(\rho\) is \(T^M+1\) and \(M\) is even. Thus
\[
 |N_F h_\rho|=(A^M+C^M)^{m/M},\qquad
 N_{\rm odd}(h_\rho)^{1/m}
   =[(A^M+C^M)/2^{\epsilon}]^{1/M}
   \ge \max(2,\ U/\sqrt2),
 \tag{1}
\]
where \(\epsilon=1\) if both coefficients are odd and zero otherwise. Indeed two odd even powers sum to 2 modulo 4. If \(U=2\), at least one coefficient is even. When both are odd, \(U\ge3\) and \(3/\sqrt2>2\).

There is an immediate integral case. If an integral coefficient word \(x\ne0\) of squared energy at most \(B\) is a product of nonnegative powers of such binomials and a nonzero integral residual factor, then the product of all amplitudes with multiplicity is at most \(\sqrt B\). This follows from the full norm in (1) and \(|N_Fx|^{1/m}\le\sqrt B\) by arithmetic–geometric mean and Fourier orthogonality. Hence every amplitude is at most \(\sqrt B\), and at most \(\frac12\log_2 B\) factors occur. Recovering the word by the algorithm below requires that the residual factor belong to the families being searched. A general integral factor meets the norm estimate alone.

## A single unknown amplitude pair with signed exponents

Suppose the noncircular moves share an unordered pair of absolute coprime coefficients. Either order, either sign, repetitions and inverses are allowed. Absorb overall signs and powers of \(Y\) into the circular moves, using \(C+A\rho=\rho(A+C\rho^{-1})\) when interchanging the coefficients. For one normalized pair write a representation as
\[
 z=e c\prod_{\rho}(A+C\rho)^{b_\rho},
 \qquad e\in E^\times,qquad b_\rho\in\mathbb Z ,
 \tag{2}
\]
with missing exponents set to zero and \(c\) an allowed circular move product. For each orbit \(O\) of \(G=\operatorname{Gal}(F/E)\) on the signed roots, \(\prod_{\rho\in O}(A+C\rho)\in E^\times\). Subtracting one common integer from an orbit's exponents preserves its chart.

At an odd prime \(Q\) at most one distinct factor \(A+C\rho\) can vanish. If \(Q\mid C\), coprimality excludes all roots. Otherwise two vanishing factors imply \(Q\mid\rho-\rho'\); a difference of distinct roots of two-power order has only dyadic prime divisors. For each odd prime \(q\) of \(E\), the primes above it are conjugate. If any factor vanishes there, exactly one root orbit contributes, and its root labels occur equally often across these primes. The nonzero valuation of the factor with the corresponding root label is the same positive integer throughout, even at labels whose exponent is zero. All the primes over \(q\) have the same norm, and the extension is unramified there.

For an integral target \(z\) of energy at most \(B\), subtract the minimum exponent on each orbit. The remaining exponents are nonnegative. There is a prime above each odd \(q\) where the residual product has valuation zero, since each orbit has a zero exponent. Integrality of \(z\) gives \(v_q(e)\ge0\) after the subtraction. Hence the odd norm of the entire residual product is at most \(|N_F z|\). By (1) the sum of the remaining exponents is at most \(\frac12\log_2 B\), and each surviving amplitude is at most \(\sqrt{2B}\). If the residual product is empty the circular search alone covers the chart.

For a fractional target of absolute logarithmic Weil height \(h(z)\le H\), instead subtract an integer median of each orbit's exponents. The valuation multiset of the residual product over each odd \(q\) now has median zero. Adding the common valuation of \(e\) cannot reduce its sum of absolute values. The product formula then gives
\[
 \sum_{\rho}|b_\rho^{\rm red}|\log N_{\rm odd}(A+C\rho)
 \le \sum_{Q\nmid 2}|v_Q(z)|\log NQ\le 2mH .
 \tag{3}
\]
The first sum is exact for the residual product because at most one root contributes at each odd prime. Thus its total signed multiplicity is at most \(2H/\log 2\), and any surviving amplitude is at most \(\sqrt2\,e^{2H}\). This covers an unbounded initial set of signed exponents without an assumed bound on the denominator of the lower-field scalar.

## Several amplitude pairs with positive powers

Now allow unrelated unknown coefficients in the distinct factors \(h_i=A_i+C_i\rho_i\), each with arbitrary **positive** multiplicity. Let \(t\) bound the number of distinct rooted factor types. At a chosen lower field \(E'\), absorb every factor with \(\rho_i\in E'\) into its scalar. For each remaining type put \(d_i=[E'(\rho_i):E']\). Above a fixed odd \(q\) of \(E'\), the fraction of primes dividing \(h_i\) is at most \(1/d_i\). To see this, fix one prime above \(q\) and act by a uniform element of \(\operatorname{Gal}(F/E')\). The conjugate root is uniform on its \(d_i\)-element orbit, and at most one orbit value can vanish at the fixed prime.

Enlarge along the standard dyadic cyclotomic tower. For a standard starting field of degree \(k\), let \(a_\ell\) count the types whose root field first enters after \(\ell\) degree doublings. After \(j\) doublings the union of the remaining prime supports above any odd \(q\) has relative size at most
\[
 S_j=\sum_{\ell>j}a_\ell 2^{j-\ell},
 \qquad
 \sum_{j\ge0} S_j=\sum_{\ell\ge1}a_\ell(1-2^{-\ell})<t
 \tag{4}
\]
for \(t>0\). Use \(S_j=0\) on reaching the full field. If the starting \(E\) is a nonstandard subfield, first include it in the standard subfield of degree at most \(2k\). Indeed its fixing group contains the \(k\)-th powers in the abelian Galois group. For conductor at least \(4k\), the subgroup generated by \(5^k\) is the kernel of reduction modulo \(4k\); otherwise use \(F\). For \(t=0\) one uses the circular family directly.

For integral \(z\), some \(j<t\) has \(S_j<1\), leaving at least one uncovered prime over every odd \(q\). Integrality again forces the absorbed scalar to be integral at all odd primes. The first bound following (2) applies to the remaining positive factors with their different amplitudes. The final field degree is at most \(2^t k\), including a possible initial enlargement.

For fractional \(z\) of height at most \(H\), some \(j<2t\) has \(S_j\le1/2\). Write \(w_Q\ge0\) for the valuation of the remaining product at primes above an odd \(q\). At least half of these values are zero. For every integer \(b\), \(\sum_{Q\mid q}|w_Q+b|\ge\sum_{Q\mid q}w_Q\): on its support the loss is at most \(|b|\) per prime, and the zeros contribute \(|b|\) each. With \(b\) the valuation of the free scalar, summing with the common local norm weights proves (3) for the remaining positive multiplicities. Their total is at most \(2H/\log2\), every remaining amplitude is at most \(\sqrt2 e^{2H}\), and the enlarged degree is at most \(4^t k\). Trying the indicated fields charges the search for the successful level. No prime ideals or supports need be computed to choose it.

## Recovering the original word

For a physical target \(r\) relative to a known nonzero anchor \(a\), use the above fractional estimates on \(z=r/a\). A valid bound is \(H=h(r)+h(a)\). In particular a full-field slope \(r=x/y\) of two nonzero integral physical blocks of squared energies at most \(B\) has \(h(r)\le\log(1+B)\). An anchor of large height can increase the cost through \(H\).

For each permitted lower field, enumerate the empty product and all residual rooted-factor lists up to the proved length and amplitude caps. A list of length at most \(L\) with maximum amplitude \(D\) costs at most \([C_0(m+1)(D+1)^2]^{L+1}\) trials for an absolute constant \(C_0\), including signs of exponents in the single-pair case. Enforce the shared amplitude pair there. One may use rational upper bounds on the integer cutoffs. The written products and inverses have polynomial bit height for the polylogarithmic parameters below, by field arithmetic and the norm bound for a denominator. For a product \(H_0\), multiply the known anchor by \(H_0\) and run the circular signature search with this new base. Its bound on the target signatures uses \(2h(r)\). For \(h(r)=O(\log(1+B))\), its cost per block is \(m^{O((1+\log(1+B))^2\log^7(2m))}\operatorname{poly}(S)\), where \(S\) includes the written input. Each consistent signature gives a rational line over its chosen lower field. [Circular signature search](CIRCULAR_TOWER_MOVES.md)

For \(b\) physical blocks, combine the resulting lines, including the zero-block choices, and intersect with the **original** lattice or affine class by integer normal forms. If the block field degrees are at most \(k'\), the intersection rank is at most \(bk'\). In the coefficient model one can enumerate at most \((2\lfloor\sqrt B\rfloor+1)^{bk'}\) integral assignments to independent physical pivot coordinates, recover each complete point and verify the original conditions. Alternatively use the companion exact rank-\(bk'\) SVP/CVP step with its \(2^{O(bk')}\operatorname{poly}(S)\) cost. Keep the least verified energy.

In the slope version, a recovered line must still be searched for its actual slopes of height at most \(\log(1+B)\). Charge the companion bound \(2^{O(k'^2)}[m(1+B)]^{O(k')}\operatorname{poly}(S)\) per line. Recurse on the retained physical pivot, include pure children, and multiply the branching and pricing costs at all conductor levels through \(\log_2 n\). On the covered path the pivots remain subsequences of the original physical word, so the same bound on the actual slope heights applies at every level. The companion height checks on spurious slopes keep the written data controlled. Allocate the error probability across the attempted factorization and slope calls. [Original intersection and slope reconstruction](MULTIPLICATIVE_TOWER_CUTS.md)

For fixed block count, polynomial \(B\), polylogarithmic \(H,k\), and \(t=O(\log\log S)\) in the several-pair case, all these costs are quasipolynomial, including the unsuccessful trials. With a covered minimizing tuple, or a covered minimizing slope path, the output is an original minimum. General unrelated inverse factors can cancel at the same odd primes. A separate source of cancellation is a complete Galois orbit. For instance \((A+Y)(A-Y)=A^2-Y^2\) can be absorbed by the scalar whenever \(Y^2\in E\). The integral product estimate alone does not justify bounds on an arbitrarily chosen representation with a fractional scalar. Coverage on every native input is open.

There is a necessary qualification on the starting data. If the anchors are fixed independently of the native prime, the finite product menus and circular signature lists above can also be generated independently of it. At polynomial cap and polylogarithmic line dimension, all their original-coordinate subspaces together contain only quasipolynomially many bounded integer words, by projection to pivot coordinates. Each nonzero word of energy at most \(n\) has field norm at most \(n^{n/2}\), with only \(O(\log n)\) prime divisors in the interval \([2^{n/4},2^{n/4+1})\). Every split prime there has a nonzero word through energy \(n\) for large \(n\), by collision of two binary words modulo that prime. Most such primes therefore escape a fixed collection of these block directions. Input-dependent anchors or a further operation responding to the original congruence are essential for the full theorem. [Native prime count](RAMIFIED_BLOCK_TRANSFER.md) · [Subspace counting argument](MULTIPLICATIVE_TOWER_CUTS.md)

## Centering at a written base of high height

Let an explicit list of nonzero integral multipliers \(b_1,\ldots,b_s\) be permuted by the Galois group of \(F/E\). For each column let \(D_j\) retain the entire valuation of \((b_j)\) at the odd primes dividing no other column. Assume \(\log ND_j\ge m/L\) for every column, where \(m=[F:\mathbf Q]\). A large known base \(a\) can be handled before enumerating exponents. For a Galois generator \(\sigma\) a covered signature has the form
\[
 u=\sigma(r)/r=u_0 c\prod_j b_j^{d_j},\qquad u_0=\sigma(a)/a ,
\]
where \(c\) belongs to the circular unit group. Choose an integer \(s_j\) minimizing \(F_j(z)=\sum_{Q\mid D_j}|v_Q(u_0)+zv_Q(b_j)|\log NQ\). At the correct \(d_j\) only column \(j\) contributes on this support. The triangle inequality and minimality give
\[
 \sum_j |d_j-s_j|\log ND_j\le 2\sum_j F_j(d_j)\le4m h(u).
\]
Thus at most \(4Lh(u)\) signed unit corrections in total recover the exponent vector. Try all such corrections and use the circular signature search on each resulting coset. Combine the lists for the at most two Galois generators and solve the simultaneous linear equations as in the tower selector. For polylogarithmic \(L,h(u),[E:\mathbf Q]\), polynomially many written multipliers and a fixed number of physical blocks, this takes quasipolynomial time even when the known base has polynomial logarithmic height. For one specified primitive pair \((A,C)\), the odd parts computed above give the required columns after rational moves are omitted.

The centers use integer ideal arithmetic. To remove all prime powers supported on \(J\) from an integral ideal \(I\), repeatedly divide \(I\) by the ideal sum \(I+J\) until the sum is the unit ideal. Each nontrivial division reduces the norm by at least two. Apply this with \(J=(2)\prod_{i\ne j}(b_i)\) to compute \(D_j\). For a trial \(z\) form the coprime integral numerator and denominator ideals of \((u_0)b_j^z\). From their product retain the complementary part supported on \(D_j\). Its norm is the integer \(\exp F_j(z)\), so costs can be compared exactly. An integer minimizer lies between the extreme breakpoints \(-v_Q(u_0)/v_Q(b_j)\) rounded outward. Their absolute values are at most one plus the base-two log norm of the product of the numerator and denominator ideals of \(u_0\). A scan of this range costs polynomial time in the written data, and all updated base elements have polynomial bit length. This procedure requires no prime factorization.

## An exact native separation

At \(n=8,p=4049,\omega=2168\), take the unit anchor and the Gaussian lower field in each half. The minimum with all signed powers and products of dyadic binomials \(1\pm Y^j\) is **21**. Adding the unit-anchored directions \(2\pm Y^j\), \(1\le j\le3\), finds the original minimum **10**, using at most one such factor per half. One returned word is \((-2,-2,0,0,0,0,1,-1)\), with field norm \(8098=2p\).

The replay attains 21 using at most two dyadic moves per half. Independently, if a nonzero half \(w\) lies on any dyadic-move Gaussian line, \(w/\tau w\) is a unit for \(\tau(Y)=-Y\). The Gaussian scalar cancels, all moves are supported at the unique dyadic prime, and that prime is fixed by \(\tau\). Joining all physical half-words through energy 21 showed the first native word satisfying this necessary unit test in both halves has energy 21. The same enumeration counted all 16 native minimizers at energy 10. In **each half of every minimizer**, two conjugate primes above 17 have different vanishing behavior, which obstructs every dyadic-only direction. For the displayed word, evaluations at \(Y=8,-8\pmod {17}\) are \((0,13)\) and \((13,0)\) in the respective halves. The independent audit used 2,297 half-words and 17,477 residue lookups. This example was selected by factoring norms of trial odd-binomial words. The replay takes only the prime and root, prices the two menus, and then runs the independent audit. [Exact replay](../code/experiments/odd_prime_tower_replay.py)

A separate search uses sites from reduced basis rows to acquire a shorter native word without supplying its magnitudes. An empty support search excludes every rotation of that support. [Exact support cuts and sign recovery](NATIVE_SUPPORT_ANNIHILATORS.md)

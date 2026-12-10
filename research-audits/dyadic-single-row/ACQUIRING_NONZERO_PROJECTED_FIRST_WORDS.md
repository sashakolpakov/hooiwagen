# Acquiring nonzero projected first words on a split prime

Let \(n\ge4\) be dyadic, \(R=\mathbb Z[\zeta]\) for a primitive \(2n\)-th root, and \(P=(p,\zeta-a)\) a split prime. Write \(q_0\) for squared coefficient length, equal to the mean squared absolute value over the field embeddings. For fixed \(r\ge2\), the input is \(n,p,a,c\), with \(c_r=1\). The lattice \(H_P\) consists of the integral words satisfying \(\sum_i c_i w_i(a)=0\bmod p\), with the sum of their lane costs. Its squared determinant scale is \(p^{2/(rn)}\).

There are such inputs of normalized minimum \(\Theta_r(n^{(1/2+\delta)/r})\), for an absolute \(\delta>0\), on which a deterministic polynomial-bit algorithm acquires all first words. **Every first word has a nonzero image under every projective lift of the check row to a proper subfield, even after independent root rotations of the lanes.** For a specified such lift the algorithm returns its complete set of winning projected values, of size at most \(2n(r-1)\). This includes the rational row used in coefficientwise exact minimization. The construction uses the certified bare-prime lower bound and radix row from the earlier cofactor result. A two-term full-field multiplier changes which projected values can win. [Using recovered cofactors to solve the check row](USING_RECOVERED_COFACTORS_TO_SOLVE_THE_CHECK_ROW.md) · [Small-subfield projected values and exact completions](RECOVERING_SUBFIELD_ROWS_ON_A_SPLIT_PRIME_CHECK.md)

## A certified original minimum

Use any certified rational \(L\le\mu(P)\). The input-only procedure in the cofactor result produces such bounds on verified branches. Take \(\theta=m(2+\zeta)\) with a positive integer \(m\ge2\). If \(2+a\ne0\bmod p\), use the least nonnegative residue of \(c_{r-1}/(2+a)\) as \(m\), in one-based indexing. Require \(m\ge2\), and check
\[
 c_i=\theta(a)^{r-i}\bmod p\quad(1\le i\le r),\qquad
 B\sum_{j=0}^{r-1}(3m)^{2j}<L,\qquad B=1+5m^2.                   \tag{1}
\]
Each comparison has polynomial written cost. Any passing branch proves the following assertion on its actual input.

For each word \(w\in H_P\), the value \(v=\sum_i\theta^{r-i}w_i\) belongs to \(P\). At every embedding, \(|\sigma\theta|\le3m\). Cauchy–Schwarz there and averaging give \(q_0(v)\le q_0(w)\sum_{j<r}(3m)^{2j}\). Thus every word through \(B\) satisfies the exact equation \(v=0\).

For each nonzero \(t\in R\),
\[
 q_0((2+\zeta)t)=q_0(t)+2q_0((1+\zeta)t)\ge5.                   \tag{2}
\]
Indeed \(1+\zeta\) is nonzero in \(R\) and belongs to its unique dyadic prime, since \(\zeta=1\) in the residue field. A nonzero integral word of grade one is a signed coefficient unit. No such unit belongs to this prime, so \(q_0((1+\zeta)t)\ge2\). Equality in (2) requires \(q_0(t)=1\), and every signed coefficient unit attains equality.

In a nonzero exact relation, take the occupied digit at the lowest power of \(\theta\). After canceling that power, the digit is a nonzero multiple of \(\theta\). Its cost is at least \(5m^2\), and the relation needs a second digit. At grade \(B\) the first digit is \(\theta\) times a signed root and the other digit is a signed root. They are adjacent since \(|N\theta|>1\). Conversely every such carry occurs. In the given lane order the complete first shell is
\[
       \eta(e_i-\theta e_{i+1}),\qquad 1\le i<r,\quad\eta\in\langle\zeta\rangle .
                                                                    \tag{3}
\]
Here \(e_i\) denotes a coordinate lane and the order-\(2n\) root group includes both signs. There are exactly \(2n(r-1)\) original words. The cutoff applies before restricting the support or the coefficient size of a competitor. Earlier binomial packet computations likewise compare the exact energy of a root with competitors in the original coefficient metric. [Binomial towers and shortest words](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md)

For existence, take the cofactor family with \(L/p^{2/n}=\Theta(n^{1/2+\delta})\). Its two cofactor searches and its recognized unary bottom have deterministic polynomial written cost, including failed trials. Prime sampling enters the construction of the family. Choose \(p>2^n+1\) in its final sampler, so \(2+a\ne0\bmod p\). Set \(m=\lfloor(L/(10\cdot9^{r-1}))^{1/(2r)}\rfloor\). At sufficiently tall \(p\), \(2\le m<p\). For \(m\ge2\), the left side of (1) is at most \(6\cdot9^{r-1}m^{2r}<L\). The value of \(B/p^{2/(rn)}\) has the claimed order. The same indexing primes have a recovered subideal generator and a nonprincipal class with trivial Galois stabilizer. A passing row and lower bound are required by this solver. [Cofactor chain and bare minimum certificate](USING_RECOVERED_COFACTORS_TO_SOLVE_THE_CHECK_ROW.md#transporting-a-certified-lower-bound)

## Winning values of the proper-subfield readings

For any integer \(k\), the element \(\zeta^k(2+\zeta)\) generates \(K=\mathbb Q(\zeta)\). Its two nonzero power-basis coefficients have distinct absolute values \(2\) and \(1\). An automorphism \(\zeta\mapsto\zeta^e\) fixing the element must therefore fix the signed monomials \(\zeta^k\) and \(\zeta^{k+1}\) separately. The exponents agree modulo \(2n\), including their signs. Subtraction gives \(e=1\bmod 2n\).

Let \(b\) be a projective lift of \(c\) from one proper subfield \(E\), allowing independent roots in different lanes. Its entries, up to a common field factor, belong to \(\eta_iE\) for respective roots \(\eta_i\). Each entry is nonzero since \(c\) has full nonzero support on the exhibited family. If \(b_i-\theta b_{i+1}=0\), a root multiple of \(2+\zeta\) lies in \(E\), contrary to the preceding calculation. Applying \(b\) to (3) yields precisely the winning labels
\[
             \{\eta(b_i-\theta b_{i+1}):i<r,\ \eta\in\langle\zeta\rangle\},
                                                                    \tag{4}
\]
all nonzero. Duplicates can be removed from (4) while retaining their actual winning preimages.

In rank two, for a primitive integer reading \((u,v)\) with \(u\ne0\), set \(C=u^2+v^2\). At coefficient value \(k=ux+vy\), the second rotated coordinate \(-vx+uy\) lies in one specified residue class modulo \(C\), and its least absolute representative gives a cheapest lift at that coordinate. For the reading \((m_0,1)\) the exact squared cost is \((k^2+\operatorname{center}_C(m_0k)^2)/C\). The integral value polynomial must still belong to \(P\). Formula (4) selects the values attaining the minimum of this merged cost. All tied coefficient lifts remain covered by (3). This selection uses the verified additional relation with \(\theta\). [Exact symmetric pair of readings](USING_RECOVERED_COFACTORS_TO_SOLVE_THE_CHECK_ROW.md#a-rank-two-test-near-the-boundary)

## Recognizing an arbitrary coefficient from the row

There is a template-free rank-two version. For \(c=(c_1,1)\), seek \(f\in R\) congruent to \(c_1\bmod P\). Put \(s_0=1+q_0(f)\) and verify
\[
                 s_0\max_\sigma(1+|\sigma f|^2)<L.                \tag{5}
\]
This is an exact totally positive comparison in \(K^+\). As in (1), every original word through \(s_0\) then has \(y=-fx\). A signed root \(x\) already attains \(s_0\).

If \(L\ge2^{2(n+1)}\), any \(f\) passing (5) is recovered in deterministic polynomial bit time by ordinary \(3/4\)-LLL and Babai nearest plane on the coset \(c_1+P\). Indeed \(q_0(f)<\sqrt L\), so \(\|f\|<L^{1/4}\le2^{-(n+1)/2}\lambda_1(P)\). Each Gram–Schmidt length in the reduced basis of \(P\) is at least \(2^{-(n-1)/2}\lambda_1(P)\). Nearest plane therefore finds the required \(f\) by decoding the integer representative of \(c_1\) against \(P\). This discovery works for a dense coefficient vector with binary entries of any height. Exact checks (5) and the kernel test below apply on the returned candidate. [Earlier physical Babai recovery](RECOVERING_A_PRIME_TWIST_FROM_ONE_SHORTEST_WORD_RESIDUE.md)

At any prime height a candidate supported on at most two coefficient sites can instead be recovered by trying the \(O(n^2)\) coordinate planes. In each plane solve the affine linear congruence for its two integer coefficients and obtain one minimum-length representative by ordinary rank-two CVP. At the true pair of sites a returned candidate \(f'\) has \(q_0(f')\le q_0(f)\). A difference would be nonzero in \(P\) with \(q_0(f-f')\le4q_0(f)\le(1+q_0(f))^2<L\), a contradiction. Single-site support is covered by a containing plane. The same argument on at most \(k\) sites costs \(n^{O(k)}2^{O(k)}\operatorname{poly}(\beta)\), where \(\beta\) is the written size. Failed planes are charged.

Expand the acquired real element uniquely as
\[
      1+f\bar f=s_0+\sum_{1\le j<n/2}s_j(\zeta^j+\bar\zeta^j),\qquad
      t=s_0-2\sum_{1\le j<n/2}|s_j|.
\]
The middle coefficient vanishes by conjugation. For \(t\ge0\) the kernel cost on \(x\ne0\) is
\[
    t\,q_0(x)+\sum_{s_j\ne0}|s_j|\,q_0\big((1+\operatorname{sign}(s_j)\zeta^j)x\big)
          \ \ge\ t+2\sum_j|s_j|=s_0.                              \tag{6}
\]
The factors here are nonzero dyadic nonunits, and each has grade two on a signed root. If \(t>0\), equality requires \(x\) to be such a root. If \(t=0\), choose any active \(j\), enumerate the \(O(n^2)\) integer vectors of squared length two, divide each by the corresponding factor, and test integrality and the exact cost. Every tie must attain two in this term. At least one term is active since \(s_0>0\). This gives a deterministic polynomial-bit first-shell test for arbitrary recovered \(f\) with (5) and \(t\ge0\). The nonvanishing assertion for all proper subfields uses the full-conductor property proved above. [Signed difference energies and integral minima](SIGNED_DOMINANCE_PRIOR.md)

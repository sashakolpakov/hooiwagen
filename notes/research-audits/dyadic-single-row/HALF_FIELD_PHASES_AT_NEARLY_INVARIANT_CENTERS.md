# Phase descent at nearly invariant ideal centers

Alexander Kolpakov

Let \(K=K_n=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\). For a fractional ideal \(U\) and \(x\ne0\) write
\[
 H_U(x)=\sum_{\mathfrak P}|v_{\mathfrak P}(x)-v_{\mathfrak P}(U)|
                  \log N\mathfrak P.
\]
Use the same notation with a fractional ideal in place of \(x\). A phase is an element \(\theta\) with \(\theta\bar\theta=1\). Set \(T=184/125\) and \(b_0=153/100\). The inequalities \(4/\mathrm e<T<b_0\) leave room both for phase descent and for recovery of large Hermitian values.

**Theorem.** Given a fractional ideal \(I\), set \(U=I/\bar I\). Starting at \(e=n\), repeat the following test while \(e>2\). Among the automorphisms \(\sigma\) of \(K\) which send \(\zeta_{2e}\) to \(-\zeta_{2e}\), check whether some \(\sigma\) satisfies
\[
      T\exp\!\big(H_R(U/\sigma U)/(2n)\big)<b_0 .                    \tag{1}
\]
On success replace \(e\) by \(e/2\), and otherwise stop. Let \(d\) be the stopping degree. Every phase of height \(H_U(\theta)\le n\log T\) is a root of unity times a member of \(K_d\). Listing all these phases costs \(2^{O(d)}\operatorname{poly}(\beta,n)\) expected quantum time, where \(\beta\) includes the binary ideal input. For every fixed rational \(1<C<2\), the entire nonzero ball of an arbitrary positive invariant unary Gram through \(C g(I)\) can then be listed in bounded-error quantum time
\[
                  2^{O_C(d+\log^2(2n))}\operatorname{poly}(\beta).
\]
Here \(g(I)\) is the squared normalized determinant. In particular this is quasipolynomial whenever \(d=O(\log^2 n)\), including when \(U\) extends from a standard field of that degree. The metric can vary independently of the subfield. The test uses the actual ideal at each step and can be run before the metric search.

## A dyadic congruence improves the denominator bound

Suppose \(x\in K^\times\) is a phase and \(x\equiv1\pmod{2}\) at the unique dyadic prime. If \(x\) is not a root of unity, then its integral denominator ideal \(D\) satisfies
\[
                              (ND)^{1/n}>b_0 .                        \tag{2}
\]
To see the factor gained from the congruence, form the real element
\[
          A=(1-x)(1-\bar x)/4,\qquad
          1-A=(1+x)(1+\bar x)/4 .
\]
Both are integral at the dyadic prime, and \(A D\bar D\) is integral at every odd prime. At all embeddings \(0<A<1\), and \(A=1/2\) would give \(x^2=-1\). For \(P(A)=A^2(1-A)^2(1-2A)\) the norm therefore satisfies
\[
     (ND)^{-10}\le |N_{K/\mathbb Q}P(A)|
                      \le (5^{-5/2})^n .
\]
The scalar supremum follows by maximizing \(y(1-y^2)^2/16\) on \([0,1]\). This already gives \((ND)^{1/n}\ge5^{1/4}>T\). For (2) use the degree-160 integer polynomial \(F_1(A)\) whose certified supremum on \([0,1]\) is less than \(b_0^{-320}\). Its additional zeros would put \(\sqrt5\) in \(K\), impossible since \(K\) is unramified at five. Hence \((ND)^{-320}\le |N F_1(A)|< b_0^{-320n}\), as claimed. The same computation applies inside every standard dyadic field. [Polynomial and integer supremum certificate](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md#an-explicit-separation-constant-above-153)

For a root of unity in \(K_e\), congruence to one modulo two at its dyadic prime leaves exactly \(1,-1\). Indeed for \(0<j<2e\) the valuation of \(1-\zeta_{2e}^j\), normalized at \(1-\zeta_{2e}\), is \(2^{v_2(j)}\), and \(v(2)=e\).

## Testing each half field on the original input

Suppose inductively that \(\theta=\omega v\) with \(\omega\) a root of unity and \(v\in K_e\). Then \(v\bar v=1\), \(v\) is a unit at the unique dyadic prime, and its ideal in \(K\) equals \((\theta)\). For a lift \(\sigma\) in (1) the quotient \(a=v/\sigma v\) is a phase in \(K_e\). On its local integers the restriction of \(\sigma\) acts trivially modulo two, by the integral power basis and \(\sigma\zeta_{2e}=-\zeta_{2e}\). Thus \(a\equiv1\pmod2\). The triangle inequality on valuations in the original field gives
\[
  2\log N_K\operatorname{den}(a)=H_R(a)
      \le 2H_U(\theta)+H_R(U/\sigma U).
\]
Here \(\operatorname{den}(a)\) is taken in \(K\). Its norm is the \([K:K_e]\)-th power of its norm in \(K_e\). Equations (1) and (2) therefore give \(a=\pm1\). The two eigenspaces of the half-field involution are \(K_{e/2}\) and \(\zeta_{2e}K_{e/2}\). This proves the next induction step. Estimate (1) always uses \(U\) in \(K\), so the allowed discrepancies at successive stages do not add.

The lifts are the \(n/e\) odd exponents congruent to \(1+e\bmod 2e\). Both ideal norms and the threshold in (1) can be compared by exact integer arithmetic. In particular \(U/\sigma U\) has ideal norm one and \(H_R(U/\sigma U)\) equals twice the logarithm of the norm of its reduced denominator. Fractional ideal sums, quotients and norms from HNF give that denominator without factoring. If \(U=V O_K\) for \(V\) in \(K_{d_0}\), all lifts at \(e\ge 2d_0\) fix \(U\), so \(d\le d_0\). At a single quadratic step, an exactly invariant \(U=I/\bar I\) is the extension of its contraction. Odd primes are unramified, and the unique prime above two has exponent zero in \(U\).

To list the remaining phases put \(F=K_d,\ m=[K:F]\). For each prime \(\mathfrak q\) in \(F\) average the original exponents as
\[
 t_{\mathfrak q}=m^{-1}\sum_{\mathfrak P\mid\mathfrak q}
                f(\mathfrak P/\mathfrak q)v_{\mathfrak P}(U).
\]
For a true \(v\) one has \(\sum |v_{\mathfrak q}(v)-t_{\mathfrak q}|\log N\mathfrak q\le d\log T\) by \(\sum ef=m\). Round the fractional parts of all \(t_{\mathfrak q}\) at a common threshold \(0,1/m,\ldots,(m-1)/m\). The expected distance to an integer is unchanged, so one of the resulting \(m\) centers \(V\) satisfies \(H_V(v)\le d\log T\). For each \(V\) enumerate \(V A/B\) with integral ideals \(A,B\) of norms at most \(T^d\). Enumerating primes through \(T^d\), decomposing them, and enumerating products under this norm limit costs \(2^{O(d)}\operatorname{poly}(\beta,n)\). For example the number of ideals is at most \(T^{2d}\zeta_F(2)\le T^{2d}\zeta(2)^d\). Factoring the written input ideal for the initial averages uses verified quantum factoring and polynomial-bit ideal arithmetic. [Simultaneous rounding at finite places](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md#one-threshold-for-all-finite-places)

For each candidate \(J=V A/B\) first test \(J\bar J=O_F\). The prescribed-generator algorithm then computes a norm-one generator if one exists. Try its root multiples in \(K\) and verify the original height. All norm-one generators of a fixed ideal differ by roots of unity, since their ratio is an algebraic integral unit of absolute value one at every embedding. Deduplication yields precisely the requested phases. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

For a word \(w\in I\setminus\{0\}\) in the metric \(q(w)=\operatorname{av}(\alpha w\bar w)\), write \(t=\operatorname{GM}(\alpha w\bar w)/g(I)\). Its phase has \(\exp(H_U(w/\bar w)/n)\le t\). For \(t\le T\) the list contains \(w/\bar w\). Intersect \(I\) with the resulting real line and apply the real-circle search there. For \(t>T\) the scalar Laguerre search at parameter one works for \(C<\sqrt{\mathrm e T}\). Our choice gives \(\mathrm e T>4\), and the prescribed-value decoder applies throughout the cap \(C<2\). These two computations preserve every tied word. [Real-line search and scalar completion](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#combining-the-two-branches)

## A twisted step acquired from the relative ideal

At \(e=n\) write \(\tau\zeta=-\zeta,\ V=U/\tau U\). The criterion can also use a nontrivial relative phase. Suppose a known phase \(a_0\equiv1\bmod2\) satisfies
\[
               T\exp\!\big(H_V(a_0)/(2n)\big)<b_0.                 \tag{3}
\]
For every qualifying \(\theta\), take \(a=\theta/\tau\theta\). The quotient \(a/a_0\) is congruent to one and satisfies \(H_R(a/a_0)\le2H_U(\theta)+H_V(a_0)\). Equation (2) gives \(a=\pm a_0\). If \(a_0\tau a_0\ne1\), this certifies that the phase list is empty. Otherwise the two linear equations \(v=\pm a_0\tau v\) give at most two named lines over \(K_{n/2}\), by quadratic Hilbert 90. They are interchanged by multiplication by \(\zeta\). An arbitrary representative of a returned line can have nonconstant absolute square. The following iteration works with an arbitrary nonzero representative of the physical line.

For an exact norm-one generator of \(V\), the prescribed-generator algorithm above applies directly since \(V\bar V=R\). Test the \(2n\) root multiples for \(a_0\equiv1\bmod2\) by clearing an odd denominator. This is a deterministic polynomial-bit acquisition including rejection of an unsuitable residue. To acquire approximate \(a_0\), list norm-one phases at center \(V\) through the fixed height allowance \((b_0/T)^2<\sqrt2\), then impose (3) and the same residue test. The general dyadic phase-list algorithm gives quasipolynomial quantum time. If neither acquisition succeeds, the unconditional descent still has the stopping-degree bound in the theorem. [Norm-one phase list on arbitrary centers](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

This acquisition can be repeated on twisted lines. Maintain a physical line \(zE\subset K\), with \(E=K_e\), such that every sought phase belongs to \(\mu_{2n}zE\). Multiplication by a root preserves the height and the norm-one condition, so it suffices to consider \(\theta=zv\in zE\). Take \(z\ne0\). On a nonempty line \(z\bar z\in E\), and \(j=-v_{\mathfrak p_K}(z)/[K:E]\) is an integer, equal to the valuation of \(v\) at the dyadic prime of \(E\). Failure of either condition proves emptiness. For any lift \(\sigma\) of the half-field involution \(\tau\) on \(E\), write \(\pi_E=1-\zeta_{2e}\). The quotient then satisfies
\[
          \theta/\sigma\theta\equiv r_\sigma
             =(z/\sigma z)(\pi_E/\tau\pi_E)^j\pmod{2O_{K,\mathfrak p_K}}.
\]
Indeed \(v/\pi_E^j\) is a local unit in \(E\), and \(\tau\) acts trivially modulo two there. Each displayed factor is locally a unit, so odd integer denominators suffice for this test. On an untwisted line taking \(z=1,\ j=0,\ a_0=1\) recovers (1).

For \(V_\sigma=U/\sigma U\) try the exact generators or the small-height list just described, replacing the residue one by \(r_\sigma\). If \(a_0\) passes (3) and this residue test, then \((\theta/\sigma\theta)/a_0\) is norm-one and congruent to one. Its height at the unit ideal is at most \(2H_U(\theta)+H_{V_\sigma}(a_0)\). Thus \(\theta/\sigma\theta=\pm a_0\). For \(c=a_0\sigma z/z\), a continuation requires \(c\in E\) and \(c\tau c=1\). Failure proves emptiness on the line and all its root multiples. On success the eigenspace equation \(v=c\tau v\) gives one physical \(E'=K_{e/2}\)-line after multiplication by \(z\). The negative sign gives its \(\zeta_{2e}\)-multiple. Retain just the first line with the outer \(\mu_{2n}\). All comparisons use \(U\) in \(K\), including at positive depth.

Try every available lift until one gives such a step, or stop at \(E\). At the stopping field round the averaged exponents of \(U/(z)\) in place of \(U\). Put \(h=1/(z\bar z)\). For each resulting trial ideal \(J\) check \(J\bar J=hO_E\) and apply the prescribed-generator algorithm to \((J,h)\). For a successful \(v\), check the original height of \(zv\) and all its root multiples. This completes the phase list on the twisted line.

The stronger test still costs \(2^{O(d+\log^2(2n))}\operatorname{poly}(\beta)\) for its measured stopping degree \(d\). There is a single tower path modulo roots and at most \(O(n)\) automorphism trials in all. At each node compute \(O_K\cap zE\) by rational linear algebra and HNF in the original coefficient coordinates. To control bit lengths even on empty branches, put \(B_0=N\operatorname{den}(U)\,2^n\). For any qualifying phase, \(b=N\operatorname{den}(\theta)\le N\operatorname{den}(U)T^n\le B_0\), and \(b\) clears \(\theta\). The \(e\) vectors \(b\theta\zeta_{2e}^i\), \(0\le i<e\), are integral and orthogonal of length \(b\) in the ordinary coefficient metric. Therefore the saturated lattice of a true line has covolume at most \(B_0^e\). Discard larger covolumes and reselect \(z\) from a reduced basis after each step. The integral lattice and this determinant bound keep the refreshed coordinates polynomial in binary length. This supplies the claimed cost including unsuccessful trials. The theorem gives no uniform upper bound on the stopping degree for a general ideal.

## Optional norm-one coordinates

At a CM node with \(z\bar z\in E^+\), solve \(\gamma\bar\gamma=1/(z\bar z)\) in \(E^\times\). Failure proves the line contains no phase. On success \(z_0=z\gamma\) has norm one and represents the same line. It may be fractional. A physical coordinate ideal \(J=\{b:zb\text{ belongs to the input lattice}\}\) becomes \(\gamma^{-1}J\), with the quadratic form evaluated at \(z_0(b/\gamma)=zb\). The field solver constructs \(\gamma\) in expected quantum polynomial time. [Norm equations with a prescribed positive target](NAMED_PROFILE_FIELD_REALIZATION.md)

At each prime \(\mathfrak q\) of \(E\) the averaged exponent of \(U/(z_0)\) is the old exponent minus \(v_{\mathfrak q}(\gamma)\), because \(\sum_{\mathfrak P\mid\mathfrak q}e_{\mathfrak P}f_{\mathfrak P}=[K:E]\). The coordinate \(b/\gamma\) has the same shift. All valuation errors are preserved and each rounded ideal becomes its old value divided by \((\gamma)\). The final height check still uses \(U\) in \(K\). On successive nodes use the determinant cutoff and original-coordinate refresh above. At a real leaf the corresponding norm equation is a square test.

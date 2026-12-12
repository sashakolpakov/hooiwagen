# Physical coefficient probes and the first graph minimum

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\) dyadic, and let \(L_H(Q)=\{(x,y):y=Hx\bmod QR\}\) in its ordinary coefficient metric, with \(H=1\bmod2R\). Two different issues arise when a finite Fourier computation counts the words on a specified physical shell. The first is assembling the count from coordinate projections of the graph. The second is constructing a sparse, pointwise-exact Fourier filter on its whole affordable ball.

## Identical low-site laws with different physical answers

Put \(q\) dyadic and write it for the child modulus, so \(Q=2q\). Take a binary \(S_0\in(1+X)(R/2R)\) whose systematic graph has dual Hamming distance \(d_\perp>n/32\), and use its literal \(0/1\) lift. Such choices have positive probability, by the finite entropy argument in the earlier binary-layer analysis. Set \(S_1=S_0+2h\) for an integer \(h\ge2n\), and choose \(q\ge32h^2\). Both child slopes lie in the residue maximal ideal. For a child slope \(S\), lift \(S/(1-S)\bmod qR\) arbitrarily and put \(H=1+2S/(1-S)\bmod 2qR\). Under \(x=u-v,\ y=u+v\), the child equation \(v=Su\bmod qR\) gives exactly the admissible parent graph and doubles all squared energies. [Fold and distance theorem](HALVING_AND_BINARY_TRELLIS.md)

For either child, a uniform pair modulo \(q\) projects uniformly to **any fewer than \(d_\perp\) individual scalar coefficients**. Indeed any such set of generator rows is independent modulo two and has a unit minor modulo \(q\). Choose independent lifts of all the high bits of the child pair to modulus \(2q\), then apply the displayed two-track map. This homomorphism has image the entire parent graph modulo \(2q\) and constant fiber size: mod two the parent tracks agree, so the divisions by two that invert the fold are always possible, and the equation modulo \(q\) is independent of the choice. It therefore samples the uniform parent graph. For any \(t\) original sites with \(2t<d_\perp\), all \(2t\) child coordinates at those sites have the same full uniform law in both models. The parent coordinates there are uniform on pairs agreeing modulo two at each common site. Joint-site dual distance, counting a site once even if both tracks are occupied, gives the sharper threshold \(t<d_{\rm site}\). These are statements at the depicted full precision, not just at the lowest binary digit.

In the first child the word \((1,S_0)\) costs at most \(n+1\). In the second, any word of energy at most \(h^2\) has \(|(v-S_1u)_j|\le\sqrt{1+\|S_1\|_2^2}\,h<q\) at each coordinate, so \(v=S_1u\) exactly. Multiplication by \(S_1\) has all singular values at least \(2h-\|S_0\|_1\ge h\), which excludes every such nonzero word. Thus an occupied physical sphere in the first parent, of squared radius \(2(1+\|S_0\|^2)\), is empty in the second. The conclusion holds for the ball excluding zero at that radius as well. The two graphs agree on every statistic formed by separately reading their low-site marginal laws, even if the other available input is the exact sphere. A mixed moment already summed over the actual intersection is different: its constant term is precisely the desired population.

**Finite check.** For \(n=16\) and coefficient bit mask \(S_0=\mathtt{0x9b52}\) of weight eight, enumerating all 65,535 nonzero binary inputs gives graph Hamming distance six (16 minimizing words) and joint-site distance five (32 minimizing words). Coordinate reversal and track exchange carry this binary graph to its dual. With \(h=32,\ q=2^{15}\), both original residue laws therefore agree on every choice of four full sites, whereas the physical sphere of squared radius 18 is occupied only in the first. Its displayed original word is \((1-S_0,1+S_0)\). The finite enumeration computes the two binary distances; the higher-modulus marginal equality and exclusion use the unit-minor and absolute-residual arguments above. To reproduce the census with standard Python:

~~~python
n, s = 16, 0x9b52
mask = (1 << n) - 1
products = [0] * (1 << n)
hamming, sites = [], []
for x in range(1, 1 << n):
    bit = x & -x
    j = bit.bit_length() - 1
    products[x] = products[x ^ bit] ^ (((s << j) | (s >> (n-j))) & mask)
    y = products[x]
    hamming.append(x.bit_count() + y.bit_count())
    sites.append((x | y).bit_count())
print([(min(v), v.count(min(v))) for v in (hamming, sites)])
~~~

## Arbitrarily chosen character directions and low-degree physical corrections

Let \(D=2n\), \(\phi(x,y)=y-Hx\bmod Q\), and \(T<\mu(L_H)\). Take any set \(B\subset\mathbb Z^D\) of squared diameter at most \(T\), of cardinality \(N\). The residues \(r_b=\phi(b)\) are pairwise distinct. Their off-diagonal differences all arise from actual nonzero physical words through \(T\).

* Suppose \(f\) is real positive definite on \((\mathbb Z/Q)^n\), \(f(0)=1\), and \(f(\phi(z))\le0\) for every nonzero physical \(z\) through \(T\). The Gram matrix \(G_{bc}=f(r_b-r_c)\) is positive semidefinite. Its diagonal is one and its off-diagonal entries are in \([-1,0]\). Hence \(\operatorname{tr}(G^2)\le 2N-\mathbf1^\mathsf T G\mathbf1\le2N\), and \(\operatorname{rank}G\ge N/2\). Each Fourier character contributes rank at most one. At least \(N/2\) distinct Fourier frequencies are needed, including for input-dependent choices. Exact vanishing requires \(N\) even without positive definiteness because \(G=I\).
* More generally consider \(F(z)=\sum_{a\in A}P_a(z)\chi_a(\phi(z))\), where the physical-coordinate polynomials may have arbitrary complex coefficients and total degree at most \(b\). Exact vanishing on the same punctured ball and \(F(0)=1\) give
\[
                 |A|\binom{D+b}{b}\ \ge N.
\]
Indeed \(F(u-v)\) is the identity matrix indexed by \(B\). For each fixed character, column \(v\) lies in the space of the character \(\chi_a(\phi(u))\) times evaluations of degree-\(b\) polynomials in \(u\). The sum of the dimensions bounds the rank. This permits angular moments in every coordinate and polynomial radial coefficients. At approximation error at most \(\eta\) per off-diagonal entry, the right side becomes \(N/(1+(N-1)\eta^2)\) by the trace, Frobenius norm and singular values.
* If \(k\) arbitrary linear projections to \(\mathbb Z/Q\) have a common kernel excluding all nonzero affordable words, their joint images must separate \(B\), giving \(Q^k\ge N\). This dimension statement is weaker than the explicit Fourier support bounds. A kernel test can have a short circuit despite dense spectrum.

For a concrete allowed input take \(Q=t^2\) with \(t\ge4\) dyadic and the scalar slope \(H=t-1\). Its exact squared minimum is \(1+(t-1)^2\). At this cap every residual coordinate has absolute value at most \(1+(t-1)^2<Q\), so vanishes and forces \(y=(t-1)x\). With \(T=\mu-1\) and \(B=\{0,\ldots,\lfloor\sqrt{T/D}\rfloor\}^{D}\), already \(N\ge(T/D)^{D/2}\). When \(Q\) is much larger than \(n\), this gives exponential or larger support requirements for the indicated filters. This simple slope has an elementary global solution. The lower bounds concern the specified representation of a certificate. An unrestricted signed sign test is easy: \(1-C\sum_j(1-\cos(2\pi r_j/Q))\) is negative at every nonzero residue for sufficiently large \(C\), but its constant Fourier coefficient is negative. A pointwise sign test on one proposed word still leaves the problem of counting or selecting words. Cancellations particular to one spherical sum, implicit dense transforms and other shortest-vector algorithms need separate analysis. [Two marked genera and the global finite-torus gap](TWO_MARKED_GENERA.md)

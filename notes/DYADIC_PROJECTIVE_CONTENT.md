# Dyadic content of a target direction and a primitive eighth-root pivot

Let \(F=\mathbb Q(Z)\), \(Z\) a primitive \(2m\)-th root with dyadic \(m\ge4\), \(S=\mathbb Z[Z]\), and \(\varpi=1-Z\). Normalize the unique dyadic valuation by \(v(\varpi)=1\), so \(v(2)=m\). Write \(t=Z^{m/4}\), \(i=t^2\), \(\delta=1-t\), and \(\beta=1+i\). Then \(v(\delta)=m/4\) and \(v(\beta)=m/2\). The following pivot applies to any invariant positive lattice; the later exact scalar bounds use the ordinary coefficient metric.

## A primitive pivot before choosing a minimum

Let \(L\) be an \(S\)-lattice with any positive definite quadratic form invariant under \(Z\), let \(\mu\) be its squared minimum, and set
\[
             a=\frac{1+t}{\beta},\qquad b=\frac{1-t}{\beta},\qquad u=a/b .
\]
Both \(a\) and \(b\) have valuation \(-m/4\) and are integral at every odd prime. Multiplication by \(\beta\) scales squared length by two. Consequently, on \(x\in\delta L\), both \(ax\) and \(bx\) are integral and their energies sum to \(2q(x)\). The cheaper of them has no greater energy and strictly lower \(\delta\)-divisibility. Every inhabited nonzero cap therefore contains a word outside \(\delta L\). One may impose this condition before acquiring any word. In a free eighth-root coordinate chart this gives some \(\delta\)-unit coordinate, permitting a projective pivot at the dyadic prime. Finite precision on the rest of its projective direction still requires a supplier.

At the minimum, **at least two thirds** of all signed words lie outside \(\delta L\). Indeed \(\delta^2 L=\beta L\) has minimum \(2\mu\). For any shortest \(x\in\delta L\), both \(ax,bx\) are shortest and both are outside \(\delta L\). The two injective maps have disjoint images on all these shortest vectors. To see this, \(c=t+\bar t\) obeys \(c^2=2\), and
\[
               u\bar u+(u\bar u)^{-1}
             =\frac{2+c}{2-c}+\frac{2-c}{2+c}=6 .
\]
Conjugation acts as the metric adjoint, giving \(q(uz)+q(u^{-1}z)=6q(z)\). If \(z=ax=by\) for shortest \(x,y\in\delta L\), then \(u^{-1}z=bx\) and \(uz=ay\) would also be shortest, a contradiction. This proves the claimed proportion. Counting entire scalar-rotation orbits gives the same proportion: divisibility is constant on each orbit and every nonzero orbit has the same size.

For \(\mu\le B<2\mu\), both images of each nonzero \(x\in\delta L\) through \(B\) are outside \(\delta L\) and through \(2B-\mu\). The images are still disjoint over both maps and all those \(x\). A shared \(z\) would give \(6q(z)\le4B-2\mu<6\mu\). Each \(x\) has at least one image through \(B\), so at least half of the nonzero cap through \(B\) is outside \(\delta L\). This is a bound on normalized physical word counts, conditional on the cap itself.

## Optimal universal shortening from a common dyadic factor

For an omitted tuple \(x\in S^s\) with coefficient energy \(q(x)=\sum_j q(x_j)\), consider possible shorter integral representatives of its rational line \(Fx\). If all entries have valuation at least \(v\ge0\), division by \(\beta^{\lfloor2v/m\rfloor}\) guarantees
\[
          \min_{0\ne y\in Fx\cap S^s}q(y)
               \ \le\ 2^{-\lfloor2v/m\rfloor}q(x).
\]
Thus if the right side is at most \(H\), blind enumeration of nonzero physical words through \(H\) in the omitted slots includes a generator of the correct rational line. It costs at most \((2ms+1)^{\lfloor H\rfloor+1}\) coefficient choices. After saturation and intersection with the original prime check the free multiplier can be priced on that line along with the retained coordinates. The list does not require the common valuation or any digit of the minimizing representative. [Homogeneous lower-field pricing](BOOLEAN_SWITCH_FIELD_CUT.md#restoring-the-smaller-ring-symmetry-after-the-cut)

The factor above is optimal from \(v\) alone, uniformly over all tuple lengths and energies. First, for \(1\le s\le m\), the least coefficient energy in \(\varpi^sS\) is two for \(s\le m/2\) and four for \(s>m/2\). An odd-energy small word has odd coefficient sum, so its dyadic valuation is zero. A word of energy two is a signed, shifted \(1\pm Z^j\) at two distinct sites and has valuation \(2^{v_2(j)}\le m/2\). The witnesses \(1+i\) and \(2\) attain the two bounds. It follows by scaling that the least coefficient energy in \(\varpi^{-v}S\) is precisely \(2^{-\lfloor2v/m\rfloor}\).

For attainment, write \(v=hm+r\) with \(0\le r<m\) and take
\[
      A=2^h\prod_{j:\ {\rm bit}_j(r)=1}(1-Z^{2^j}),\qquad
      x=(\sigma A)_{\sigma\in{\rm Gal}(F/\mathbb Q)} .
\]
Each factor generates the indicated pure dyadic ideal and the sum of its exponents is \(r<m\). Thus \(A\) generates \(\varpi^v S\) and \(q(A)=4^h\,2^{\mathrm{popcount}(r)}\). For every \(d\in F\), the full conjugate sum gives \(q(dx)=q(d)q(x)\) by Parseval and transitivity. The allowed multipliers of the tuple are exactly \(\varpi^{-v}S\). The stated factor is therefore attained even at polynomial energy for bounded \(h\). The example concerns information from the common valuation; other information about an actual native target can help.

## Residual divisibility and physical correlations

After removing the Gaussian power one has a residual valuation \(0\le r<m/2\). Take any shift \(H=Z^j\) with \(j\not\equiv0\bmod(m/2)\) and \(e=2^{v_2(j)}\ge m/2-r\). For all Gaussian units \(\varepsilon\), both \((1\pm\varepsilon H)x/\beta\) are then integral. Their mean energy equals \(q(x)\), while their smaller energy is
\[
             q(x)-|\operatorname{Re}\langle x,\varepsilon H x\rangle_{\mathbb Z[i]}|.
\]
Here the real part is the real coefficient scalar product. Maximizing over the units also tests the magnitude of the imaginary part. This can give a shorter generator of a projected line than the content-only bound. If the tuple is the entire original minimum and integrality implies native membership, all these correlations must vanish. The two corresponding images are then new minima of dyadic valuation \(r+e-m/2<r\). For the whole native ideal integrality suffices because every denominator is dyadic and the native place has odd characteristic.

There is also a known relative norm reading on a high-valuation native branch. With \(F\) the full original field and with the original coefficient metric, let \(k\) be the least power of two at least \(m/2-r\), and \(E=\mathbb Q(Z^k)\). For a shortest \(f\) on this valuation branch, all coefficients of \(f\bar f\) at nonzero multiples of \(k\) vanish. Indeed, they are the real scalar products just obtained, with the \(m/2\) lag zero by skew-adjointness. Thus before any word on this branch has been found one may impose
\[
         \frac1k\operatorname{Tr}_{F/E}(f\bar f)
               =\sum_{a=0}^{k-1} f_a\bar f_a=B,\qquad
         f=\sum_{a=0}^{k-1}Z^a f_a(Z^k).
\]
One may guess \(r\) in at most \(m/2\) trials. For \(k=1\) this identity rules out the branch at a native prime \(p>B\). For \(k=2\) it gives \(f(-\omega)\bar f(-\omega)=2B\bmod p\) at the opposite site, since \(f(\omega)=0\). These are scalar norm readings; decoding an unrestricted tuple from such a reading is a separate problem.

The valuation also forces a minimum Hamming weight. Set \(N=m/2\); reduce the \(N\) Gaussian coefficient pairs modulo \(1+i\). These bits form the polynomial \(H\) in \(\mathbb F_2[Z]/(1+Z)^N\), and its exact \((1+Z)\)-valuation is \(r<N\). A binary word of dyadic length \(M\) and exact multiplicity \(r<M\) has weight at least \(2^{\mathrm{popcount}(r)}\). Indeed, split it into equal halves \(A,C\). For \(r<M/2\), the length-\(M/2\) word \(A+C\) has the same multiplicity and no greater weight. For \(r\ge M/2\) the halves agree and division by \(1+Z^{M/2}\) leaves one copy with multiplicity \(r-M/2\); the original weight is doubled. Induction proves the bound. Every odd Gaussian slot costs at least one unit of energy. With \(1\le N-r\le k\), complementing the bits of \(N-r-1\) in the mask \(N-1\) gives
\[
         B\ge \mathrm{wt}(H)\ge 2^{\mathrm{popcount}(r)}
                      \ge \frac{N}{k}=\frac{m}{2k}.
\]
At the native asymptotic cap \(B\le.067310m\), this rules out \(k=1,2,4\) at every input. The opposite-site identity above remains relevant at larger normalized energies. Even \(k=8\) at the stated cap requires \(N-r=8\): every smaller positive deficit has at most two set bits in \(N-r-1\), forcing energy at least \(m/8\).

These are all the scalar filters of coefficient energy at most one available from \(r\) alone, up to rotations. Write \(d=w/2\), \(w\in\varpi^{m-r}S\). Energy at most one requires \(q(w)\le4\), and the preceding minimum computation leaves only energy four. Apart from a signed doubled monomial, \(w\) then has four coefficients in \(\{1,-1\}\). Modulo two, divisibility by \(\varpi^{m/2}\) pairs their support in positions differing by \(m/2\), since \(\varpi^{m/2}=1+Z^{m/2}\) in the binary ring. Thus \(w=\beta\) times two Gaussian-unit monomials in different Gaussian coordinates. Its valuation is at most \(m/2+m/4\), and division by two yields exactly the filters above up to a Gaussian unit and a monomial rotation. In particular when \(r<m/4\), only roots of unity attain coefficient energy one. For general invariant inputs the eighth-root primitiveness theorem cannot be extended indefinitely: on the integral ideal \(L=\varpi^{m-r}S\) with the coefficient metric, \(0<r<m/4\), the only minima are \(2\) times roots of unity, and their valuation relative to \(L\) is exactly \(r\).

## A size restriction on literal parity sources

On the hard split-prime interval \(2^{n/4}\le p<2^{1+n/4}\), consider the native degree-\(n\) coefficient ball through \(B\le.067310n\). In a pair of coefficients viewed as a Gaussian integer, the even Gaussian parity coset has theta sum \(E=\vartheta(z^2)^2\) and the odd coset has sum \(O=\vartheta(z)^2-E\), where \(\vartheta(z)=\sum_{a\in\mathbb Z}z^{a^2}\). At \(z=1/8\), \(O/E<.471\) and \(\log_2 E<.089\) by the rational tail bound \(\vartheta(z)\le1+2z/(1-z^3)\). The number of words through the cap at any fixed canonical parity mask is at most \(z^{-B} E^{n/2}<2^{.2465n}\). Even a fixed family of \(2^{.0034 n}\) masks covers only \(2^{.2499n}\) words through the cap.

For an arbitrary center mask, the sum of the local weights on its Hamming ball is largest at the all-even center. For example, drawing independent masks with odd probability \(O/(O+E)<1/2\) shows the Hamming distance to any other center stochastically dominates that to zero. At most \(n/4096\) unknown odd slots thus cost at most
\[
        z^{-B}E^{n/2}\sum_{j\le n/4096}\binom{n/2}{j} (.471)^j
          \ <\ (n+1)2^{.2494n}.
\]
Use \(\binom{n/2}{j}\le(\mathrm e n/(2j))^j\), an increasing majorant after multiplying by \((.471)^j\) on this interval, and \((11/4)2048(.471)<2^{12}\). Each nonzero physical word accounts for at most \(O(\log n)\) hard primes via its nonzero field norm. The standard interval count of split native primes then excludes all such masks and neighborhoods for almost all hard primes. In particular almost every hard prime requires more than \(n/4096\) odd Gaussian slots on *each* possible minimizer, even though a quarter-primitive representative is always available. The same counting argument permits quasipolynomially many fixed centers or any input-dependent centers taking at most that many values over the entire hard-prime family. It does not restrict a supplier whose possible centers genuinely carry more prime information. [Native energy cap](SIGNED_JOHNSON_JOIN.md) · [Prime count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

The entire relative-profile branch can be counted more tightly. Put \(N=n/2\), take a dyadic divisor \(k\mid N\), and set \(M=N/k\). If \(r\ge N-k\), its Gaussian parity lies in the binary ideal generated by
\[
           (1+Z)^{N-k}=1+Z^k+\cdots+Z^{(M-1)k}.
\]
The code consists exactly of \(M\) repetitions of an arbitrary \(k\)-bit block. Hence summing the joint physical weight over all its parity patterns gives the bound
\[
            z^{-B}(E^M+O^M)^k=z^{-B}E^N(1+(O/E)^M)^k.
\]
For \(k\le n/16\), \(M\ge8\), the extra exponent is at most \(n\log_2(1+.471^8)/16\), and the full count is less than \(2^{.2467n}\). Norm prime counting excludes these words for almost every hard prime, simultaneously over the dyadic choices of \(k\). On such inputs the relative field \(E=\mathbb Q(Z^k)\) in the exact norm reading above has degree at most eight on every native minimum: the smallest admissible dyadic \(k\) is then at least \(n/8\). Here \(E,O\) in the counting formula are the two theta weights.

At degree sixteen and \(p=577,\omega=400\), the original ball through four gives 96 minima. Sixty-four have full-field valuation one and 32 have valuation five. The replay verifies all 128 admissible signed shift transitions from the latter to the former. Thus two thirds is attained. Separate exact enumerations through coefficient energy four in degrees four, eight and sixteen check the entire multiplier classification at every residual valuation and the flat-profile identities. [Exact replay](../code/experiments/dyadic_projective_content.py)

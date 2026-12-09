# Gaussian probes on dense cyclic trajectories

Alexander Kolpakov

Let \(n\ge2\) be dyadic, let \(m>1\) be odd, and let \(u_{j,i}=c_j\xi^i\bmod m\) for \(r\) tracks and \(0\le i<n\), with all \(c_j\) units and \(\xi^n=-1\bmod m\). Write \(N=m\mathbb Z^{rn}+\mathbb Zu\) for the integral numerator. The physical cost is the ordinary squared coefficient norm. We seek the least cost \(\mu_*\) on a nonzero label \(t\bmod m\). At each label it suffices to center the coordinates of \(tu\). For homogeneous SVP also compare the zero-label axis grade \(m^2\). The [one-delay reduction](ONE_DELAY_DYADIC_FIRST_MINIMUM.md) recovers such a numerator; the [single-prime compiler](PRIME_CANONICAL_FIRST_MINIMUM.md) ensures its minimum lies below the axes.

For a prime modulus, two named integer squared norms of short Gaussian linear readings can recover a shortest trajectory in polynomial bit time, with constant probability over the public readings. One can dispense with the named values by enumerating primitive pairs in four real dimensions. The cost of that search depends on the true physical cap.

## Exact grade division for every odd modulus

Write \(O=\mathbb Z[i]\), \(d=rn/2\), and \(a=\xi^{n/2}\bmod m\), so \(a^2=-1\). Compute \(\delta=\gcd_O(m,i-a)\). Evaluation at \(i=a\) has kernel \(\delta O\) and identifies \(O/\delta O\) with \(\mathbb Z/m\). Thus \(|\delta|^2=m\). Its conjugate ideal evaluates at \(i=-a\); the two ideals are coprime since \(2a\) is a unit modulo \(m\). Fold the coefficients at \(i_0,i_0+n/2\) in each track into \(g=x_{j,i_0}+i x_{j,i_0+n/2}\), \(0\le i_0<n/2\). At \(i=a\) this is zero and at \(-a\) it is \(2tc_j\xi^{i_0}\). Division by \(\delta\) gives a bijection from \(N\) to
\[
 \mathcal L=\{v\in O^d:v_l=C_l t\bmod\bar\delta O\text{ for every }l,
                    \quad t\in\mathbb Z/m\},\qquad
 C_l=2c_j\xi^{i_0}/\delta\bmod\bar\delta O .
\]
Both original coefficients are recovered because \(2a\) is invertible and CRT specifies both evaluations of \(g\). Every \(C_l\) is a unit. The physical squared grade is exactly \(m\sum_l |v_l|^2\).

This is the largest common divisor of the integer grades, even on all lifts at label one. For a representative \(u\), subtract its grade from those of \(u\pm me_l\) to obtain \(m^2\pm2m u_l\). Their sum is \(2m^2\), and \(\gcd(2m,m+2u_l)=1\). Thus the grade differences have gcd exactly \(m\). Any global affine rescaling of these grades with integer-valued output has slope in \(m^{-1}\mathbb Z\). This constrains any sequence of Gaussian or quaternionic similarity divisions claiming integral squared grades on all lifts. A transformation required only to preserve a winner has a different condition.

## Two squared norms recover the phase

From here let \(m=p\) be prime. Every shortest nonzero-label \(v\) is Gaussian primitive in the ambient \(O^d\). A common Gaussian prime dividing its coordinates cannot divide \(\bar\delta\), since the label and coordinates of \(C\bmod\bar\delta\) are nonzero. Dividing by any other common prime preserves membership and gives a nonzero label of strictly smaller energy.

For Gaussian rows \(A_1,A_2\) put \(s_j=A_jv\) and \(c'_j=A_jC\bmod\bar\delta\). Suppose both \(c'_j\ne0\) and \(\gcd_O(s_1,s_2)=1\). If the two integers \(h_j=|s_j|^2\) are supplied and \(\sqrt{h_1h_2}<p/2\), find \(w=s_1\bar s_2\) using
\[
 w\equiv(c'_1/c'_2)h_2\pmod{\bar\delta},\qquad
 \bar w\equiv(c'_2/c'_1)h_1\pmod{\bar\delta}.
\]
Conjugate the second congruence and apply Gaussian CRT. Center the real and imaginary coefficients modulo \(p\); the strict bound determines them exactly. The pair \((w,h_2)=\bar s_2(s_1,s_2)\) divided by its Gaussian gcd gives \((s_1,s_2)\) up to a common unit. Both readings are nonzero at any nonzero label. Recover \(t=s_1/c'_1\bmod\bar\delta\), center its entire trajectory, and test its original grade. Gaussian units give common signed rotations. Inconsistent named values can be checked against the computed norms. The bit cost per proposal is polynomial and does not require factoring the norms. Earlier [inactive-digit and track-grade recovery](PRIME_INACTIVE_DIGIT_PRODUCTS.md) recovers a cyclotomic field line from named per-track grades.

## Coverage by short public rows

For an integral cap \(B\ge1\), set \(L=\lceil\log_2(16+d+p+B)\rceil\); let \(H\) be the least power of two at least \((1000L)^4\). If \(p\le2H^2\) one can search all labels in polynomial written time. Otherwise draw both rows independently, each entry uniform in \(\{0,\ldots,H-1\}+i\{0,\ldots,H-1\}\). For **each fixed** Gaussian-primitive nonzero-label \(v\) of physical cost through \(B\), the probability that both readings have nonzero residue and form a primitive pair exceeds \(1/2\).

For a Gaussian prime ideal of norm \(q\) above the rational prime \(l\), some coordinate of \(v\) is a unit at this ideal. Condition on all row entries except the corresponding one. When \(q\le\sqrt H\), reduction of its square box modulo \(l\) has point probabilities at most \((1+l/H)^2/l^2\). Projecting further to the residue field bounds the probability of a zero reading by \((1+H^{-1/2})^2/q\). For two independent rows square this bound and sum. The sum of \(q^{-2}\) over all Gaussian prime ideals is at most
\[
              1/4+2(1/25+1/20)+2/81<0.455.
\]
Here split rational primes lie among \(4j+1\) with \(j\ge1\); inert primes have ideal norm \(l^2\). The two tail bounds follow by integral comparison.

At \(q>\sqrt H\), each residue is a translated Gaussian square lattice of spacing \(\sqrt q\). A disjoint-disk bound gives at most \((1+2\sqrt2 H/\sqrt q)^2\) hits in the coefficient box, hence probability at most \(16/\sqrt H\). Discard \(s_1=0\), which has probability at most \(H^{-2}\) by conditioning on one nonzero coordinate. Otherwise
\[
             1\le |s_1|^2\le 2dH^2B/p,\qquad
             \log_2(2dH^2B)\le32L .
\]
At most \(32L\) distinct Gaussian primes divide \(s_1\). Conditional on the first row, the second remains independent. A shared large prime therefore costs probability at most \(512L/\sqrt H\). Finally \(\Pr[c'_j=0]\le H^{-2}\), since the box injects modulo \(\bar\delta\) when \(2H^2<p\) and some \(C_l\ne0\). These bounds sum to less than \(1/2\).

For the named-norm decoder, \(8dH^2B<p^2\) suffices for the required centering. This public condition can always be arranged in the single-prime compiler by increasing its starting scale \(T\). For source cap \(B_s\) use numerator cap \(\lfloor4p^2B_s/T^{4r+2}\rfloor\), with \(\log p=O_r(n\log T)\). Doubling the bit length of \(T\) until the inequality is guaranteed over the whole prime window costs polynomial written work: the right side after cancellation grows as \(T^{4r+2}\), and \(H\) is polynomial in \(\log p+\log B_s+\log d\). The direct search below needs no centering condition on the two readings.

## Direct endpoint search without named readings

For an accepted row pair define \(c=c'_2/c'_1\bmod\bar\delta\). In the Gaussian rank-two lattice
\[
 \Lambda_c=\{(z_1,z_2)\in O^2:z_2\equiv c z_1\bmod\bar\delta\},
 \qquad R^2=(\|A_1\|^2+\|A_2\|^2)B/p,
\]
enumerate the pairs through \(R\) whose two Gaussian coordinates are coprime. For each with nonzero first-coordinate residue, recover the common label, center its full physical trajectory, and test the true energy. Retain the cheapest verified word. The disk contains the actual pair of readings for every trajectory through \(B\).

All projected enumeration, including rejections, costs \(O(1+R^4/p)\operatorname{poly}(\text{input bits},d)\). Find a shortest vector \(z\) of \(\Lambda_c\) by fixed-dimensional Euclidean SVP. Its coordinates in a Gaussian lattice basis are relatively prime, so Euclid extends it to a basis \(z,y\). Reduce \(y\) along \(z\) by nearest Gaussian rounding. Write \(s=\|z\|\), \(l=\|y^\perp\|=\sqrt p/s\), using the complex determinant of the basis. Shortestness gives \(s^2\le\|y\|^2\le s^2/2+l^2\). In \(az+by\), \(b\ne0\) requires \(R/l\ge1\) and \(R/s\ge1/\sqrt2\). Scan the square enclosing \(|b|\le R/l\) and for each scan the shifted square enclosing its allowed \(a\)-disk of radius at most \(R/s\). Their product of sizes is \(O((R/l)^2(R/s)^2)=O(R^4/p)\). If \(b=0\), only the four unit multiples of \(z\) can be ambient primitive. Check those directly. All box endpoints can be overbounded by exact rational and integer-square-root arithmetic.

Given any checked cap on the nonzero optimum, one trial costs
\[
 \operatorname{poly}(d,\log(2+p+B))\bigl(1+B^2/p^3\bigr)
\]
and returns an optimum with probability greater than \(1/2\). Keep the original incumbent if no candidate improves it. A returned word certifies an upper bound. Optimality has the stated probability because at least one fixed true minimizer projects primitively; a failed row pair alone cannot certify emptiness. Independent trials amplify confidence.

The work can instead be charged at the true minimum in expectation. Use a public incumbent \(B_{\rm pub}\) (label one suffices) to set the row height; sample \(k=\lceil4\log_2(2+B_{\rm pub})\rceil\) independent pairs once. With those same pairs try caps \(1,2,4,\ldots\) clipped at \(B_{\rm pub}\). Stop at the first cap producing a verified word within it, taking the best of all pairs there. On coverage of a fixed minimizer, the stopping cap is below \(2\mu_*\) and the answer is exact. Otherwise stop by the public cap using its incumbent. Failure probability at most \(2^{-k}\) absorbs the worst-case \(B_{\rm pub}^2\) term in expected work. The same bound therefore holds with \(\mu_*^2/p^3\) and a polynomial in \(d,\log(2+p+B_{\rm pub})\).

For comparison, if a Minkowski cap \(B=O(rn)p^{2-2/(rn)}<p^2\) is used, enumeration costs \(\operatorname{poly}(rn,\log p)(1+p^{1-4/(rn)})\). This saves on scanning every label. Ordinary \(2^{O(rn)}\) exact SVP also applies when the minimum lies below the axes. At \(p=\exp(O(rn))\) the factor \(p^{4/(rn)}\) is bounded, and for much larger \(p\) the dimension algorithm is available. Already in one nonzero track the coefficient polynomial vanishes at all but one prime over \(p\); its algebraic norm is divisible by \(p^{n-1}\), so Parseval and AM–GM give \(\mu_*\ge p^{2-2/n}\). Thus the normalized grade and the projected search budget can stay large at the true minimum. No universal quasipolynomial supplier of the two norm values follows.

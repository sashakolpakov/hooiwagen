# A gap for boundary potentials built from modular intervals

Alexander Kolpakov

There are unary guarded monic inputs of polynomial bit length in their dyadic degree \(n\) on which an exact minimum-mean certificate needs \(\Omega(\sqrt n)\) modular interval tests. Each test may multiply the integer height by an arbitrary integer, add a shift, reduce modulo its own positive modulus, and check a cyclic interval. The potential may use an independent affine function on each full joint address. The bound holds even when all tests and affine coefficients are chosen with knowledge of the minimum. If \(k=o(\sqrt n)\), the best certified mean is at most \(2^{-\Omega(n^2/(k+1)^2)}\) times the true mean. [Boundary-potential LP and certificate algorithm](MONIC_BOUNDARY_POTENTIALS.md)

## Return paths with a uniform cost bound

Let \(n\ge8\) be dyadic, \(S=2^n\), \(m=S^n+1\), and use the guarded integer compiler on the unary numerator \(m(S-X)^{-1}R\). Its shortest words are the signed rotations of the vector with coefficients \(S^{n-1},\ldots,S,1\). Write \(\alpha\) for the integer energy scale and \(L=\alpha m^2\). The finite graph retains nonzero scalar heights \(|s|\le\sqrt L\) and physical records of cost at most \(L\). Its true cycle mean is
\[
            \eta_*=\frac{\alpha}{n}\sum_{j=0}^{n-1} S^{2j}
                   \ \ge\ \frac{\alpha S^{2n-2}}{n}.
\]
Indeed the signed minimum \(\mu=n\eta_*\) is less than \(L/4\) since \(\sum_jS^{2j}<S^{2n}/(S^2-1)\). Doubling its signed word attains the ordinary mean. Here \(\log_2 m=O(n^2)\) and the unary compiler uses three physical integer coordinates per site, with polynomial-bit coefficients. [Explicit unary numerator](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-limitation-that-persists-when-the-packing-weights-can-change) · [Free-period mean theorem](MONIC_FREE_PERIOD_MINIMUM.md#minimum-mean-cost-with-the-zero-vertex-removed)

For every nonzero residue modulo \(m\), take its centered representative. Whenever two such representatives satisfy \(u\equiv S v\bmod m\), the edge \(u\to v\) has the compiler's exact integral lift. Its cost is
\[
                   q(u,v)=(\alpha-K)v^2+Ku^2\le L/4 .
                   \tag{1}
\]
In the compiler's notation the two added rails have squared sum \(K(u^2+t^2\lambda_1^2 v^2)\), with \(K=(1+t^2)/m^2\) and \(\alpha=1+K+Kt^2\lambda_1^2\). Adding the original \(v^2\) proves (1). Its two weights are positive and sum to \(\alpha\). Both heights have magnitude at most \((m-1)/2\), so these edges meet both truncations. [Local rails](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-rotation-preserving-every-numerator-grade)

Multiplication by \(S\) preserves every nonzero residue orbit and \(S^{2n}=1\bmod m\). The centered orbit thus has a return path of at most \(2n\) edges between any two of its heights, in either direction, including for nonunit residues. Any potential feasible at a nonnegative mean \(\eta\) obeys \(\eta\le q(u,v)+p(u)-p(v)\). Summing on the two return paths gives
\[
                       |p(v)-p(u)|\le nL/2
                       \tag{2}
\]
for **any two heights on the same centered orbit**. In particular this holds at the best certified mean, since \(p=0,\eta=0\) is feasible.

## A progression where the tests change slowly

Write the \(k\) test frequencies as \(\theta_i=a_i/q_i\) with \(q_i\ge1\). The shift translates the tested arc on \(\mathbb R/\mathbb Z\). Consecutive residues from \(l\) through \(h\) can be represented there by the half-open arc from \(l/q_i\) to \((h+1)/q_i\), with the shift absorbed into its endpoints. Empty and full tests are constant.

Fix a positive integer \(J\), put \(M=S^J\), and partition \([0,1)^k\) into \(M^k\) half-open boxes of side \(1/M\). Two of the \(M^k+1\) points \(j(\theta_1,\ldots,\theta_k)\bmod1\) lie in one box. Subtracting their indices gives an integer \(1\le h\le M^k\) and integers \(b_i\) with \(|h\theta_i-b_i|<1/M\) simultaneously. At \(k=0\) take \(h=1\). The \(J+1\) positive heights
\[
                    h,Sh,\ldots,S^J h \le S^{(k+1)J}
                    \tag{3}
\]
then have at most \(2k+1\) consecutive runs of constant full address. Indeed, for each test its phases are \(S^j(h\theta_i-b_i)\bmod1\). Their real lifts are monotone and span strictly less than one turn. Membership in one cyclic interval changes at most twice along this ordered list, including visits to an endpoint.

Suppose (3) lies among the centered representatives, and \(\ell\ge2\) consecutive heights \(x,Sx,\ldots,S^{\ell-1}x\) have the same address. The same affine function is evaluated at all these heights, so
\[
       p(S^{\ell-1}x)-p(x)
         =\frac{S^{\ell-1}-1}{S-1}\bigl(p(Sx)-p(x)\bigr).
\]
The lower bound \(p(Sx)-p(x)\ge\eta-q(Sx,x)\) comes from the first edge. The left side has upper bound \(nL/2\) by (2) on the full orbit of \(x\). Consequently
\[
             \eta\le q(Sx,x)
                   +\frac{nL}{2}\frac{S-1}{S^{\ell-1}-1}.
                   \tag{4}
\]

For exactness take \(J=\lfloor(n-3)/(k+1)\rfloor\). When \(J=0\), already \(k+1>n-3\). Otherwise all heights in (3) are at most \(S^{n-3}<(m-1)/2\), and every displayed regular edge costs at most \(\alpha S^{2n-6}\le\eta_*/2\) by (1). A constant-address run of five heights at \(\eta=\eta_*\) would have \(p(S^4x)-p(x)\ge\eta_* S^3/2\). This exceeds \(nL/2\) since \(S>n^2(1+S^{-n})^2\) for \(n\ge8\). Thus every run has at most four heights, giving
\[
                 J+1\le4(2k+1),\qquad
                 n-3<4(k+1)(2k+1).
\]
The return path is essential to controlling the off-winner progression. On the positive winning heights alone, a single multiplied bit can implement any prescribed binary values \(b_j\) at the \(S^j\). Take the multiplier \(\sum_{j=0}^{n-1}b_j S^{n-1-j}\) and test the upper half of modulus \(2S^{n-1}\). The separated powers isolate \(b_j\) exactly. Thus \(\lceil\log_2 n\rceil\) such tests can give all positive winning heights distinct addresses.

## Size of the relaxation gap

Choose instead \(J=\lfloor n/(2(k+1))\rfloor\), and put \(\ell=\lceil(J+1)/(2k+1)\rceil\). If \(\ell\ge2\), a run at least this long exists, and its heights are at most \(S^{n/2}\). Formula (1) gives \(q(Sx,x)\le\alpha S^n\). Dividing (4) by \(\eta_*\) and using \((S^{\ell-1}-1)/(S-1)\ge S^{\ell-2}\) yields
\[
 \frac{\eta}{\eta_*}
      \le n S^{2-n}
        +\frac{n^2}{2}(1+S^{-n})^2 S^{4-\ell}.
\]
For \(k=o(\sqrt n)\), \(\ell>n/[2(k+1)(2k+1)]\) grows without bound. Since \(\log_2 S=n\), the right side is \(2^{-\Omega(n^2/(k+1)^2)}\), including the polynomial prefactors. This bound concerns the actual optimum of the specified full-address affine LP on the written guarded inputs. The binomial family used here has an explicit shortest word.

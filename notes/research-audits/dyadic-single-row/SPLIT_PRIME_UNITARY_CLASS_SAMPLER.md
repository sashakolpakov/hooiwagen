# Sampling a nearly uniform unitary ideal class at a split prime

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(R=O_K\), and put \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). There is an unconditional classical sampler, of expected polynomial bit cost in \(n\), returning a fractional ideal \(I\) with \(I\bar I=R\). For all sufficiently large \(n\), uniformly for \(b\in\mathcal H\),
\[
          \Pr([I]=b)=\frac{1+O(e^{-c n^2})}{|\mathcal H|}
\]
for an absolute \(c>0\). In particular the total variation distance from uniform is \(O(e^{-cn^2})\). No class-group computation or shortest-vector query enters the sampler.

Take \(X=2^{n^5}\). Draw a rational prime \(p\) uniformly from \(X<p\le2X\), \(p\equiv1\bmod 2n\), then draw a uniform primitive \(2n\)-th root \(r\) modulo \(p\). Output
\[
         P=(p,\zeta_{2n}-r),\qquad I=P/\bar P.
\]
Every split \(p\) has exactly \(n\) such roots, naming its \(n\) prime ideals bijectively. The resulting \(P\) is uniform on the degree-one prime ideals of \(K\) in the interval. Rejection from the progression with deterministic primality tests takes \(O(\log X)\) trials in expectation for sufficiently large \(n\), by Siegel–Walfisz at modulus \(2n\). Power a fresh uniform nonzero residue to \((p-1)/(2n)\) and accept if its \(n\)-th power is \(-1\); this takes two trials on average and is uniform on the primitive roots. Ideal multiplication, conjugation and inversion use rational integer-linear algebra on polynomially many bits; already \(p I\subset R\). For a sampler on every degree one can cap prime trials at \(\lceil\log_2 X\rceil^2\), double \(X\) upon exhaustion and repeat. Each successful stage has the same uniform law on its own interval, and the estimates below hold with the same upper error throughout the later stages. The restart probabilities give polynomial expected cost, including the finite initial degrees. [Prime sampling and bit cost](RANDOM_MARKED_SUPERIDEAL.md#prime-supply-and-bit-cost)

## Why an exceptional zero does not bias these classes

Write \(h=|\mathrm{Cl}(K)|\). Apply Thorner–Zaman's Theorem 1.4 to the ordinary Hilbert class field \(L/K\), with their abelian subgroup equal to the entire Galois group. Their fixed field is \(K\), the largest finite Hecke conductor norm is \(1\), and \(|D_K|=n^n\). Thus the logarithm in their range condition is \(\log(|D_K|n^n)=2n\log n\). For each ordinary ideal class \(a\), their cumulative prime-ideal count at \(x=X,2X\) is
\[
 \pi_a(x)=h^{-1}\bigl(\mathrm{Li}(x)-\theta_a\mathrm{Li}(x^{\beta_1})\bigr)
                    (1+O(e^{-c n^2})).
\]
An absent exceptional term is interpreted as zero. Indeed the two error bounds are exponentials in \(-c\log x/(2n\log n)\) and \(-c\sqrt{(\log x)/n}\). Weber's parity theorem gives odd \(h\), so a real character of this class group is trivial. The exceptional term, whenever present, is consequently common to all classes. The proof below does not need a numerical lower bound on \(1-\beta_1\). [Thorner and Zaman, Theorem 1.4 and equation (1-11)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6) · [Weber's parity theorem, stated in Yokoi's introduction](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/26F70340E002627B37E8274675B652DF/S0027763000024119a.pdf#page=1)

Let \(A\) be the difference of the two common main terms before division by \(h\). Subtraction gives, **in absolute error**, an interval count \(A/h+O(e^{-cn^2}X/(h\log X))\) per class. Prime ideals of degree at least two contribute at most \(n\sqrt{2X}\) across the entire interval, since their underlying primes are at most \(\sqrt{2X}\). This is negligible even relative to \(e^{-cn^2}X/(h\log X)\): by Minkowski each class contains an integral ideal of norm at most \(n^{O(n)}\), and the number with norm at most \(Y\) is at most \(Y^2\zeta_K(2)\le Y^2\zeta(2)^n\). The count \(T_a\) of degree-one prime ideals in class \(a\) therefore has the same absolute estimate. Their total \(T\) is \(n\) times the rational split-prime count in the interval, so \(T\asymp X/\log X\). Summing over \(a\) and dividing by \(T\) gives \(T_a/T=(1+O(e^{-cn^2}))/h\). Every fiber of the class homomorphism \(a\mapsto a/\bar a\) has equal size, proving the assertion for the written ideal \(I\).

In particular the sampled input satisfies any class property with exceptional fraction \(e^{-\Omega(n)}\) with probability \(1-e^{-\Omega(n)}\). Applied to the minimum and affordable-profile bounds, this supplies the starting ideal for the near-first-line construction at every sufficiently large dyadic degree. The combination with the independent panel succeeds with probability \(1-O(1/\log n)\). The sampler supplies the ideal in coefficient coordinates; the oracle cost of selecting a shortest word on a named subideal is still the cost in the panel theorem. [Full-scale affordable denominator](AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md) · [Affordable field lines at the first grade](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md)

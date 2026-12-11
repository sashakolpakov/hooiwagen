# Growing arity in division from integral seeds

Alexander Kolpakov

Fix \(0<\epsilon<1/4\). Let \(n\) be a sufficiently large power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(m=\lfloor n^{5/4-\epsilon}\rfloor\). Write \(q_0\) for ordinary squared coefficient length in the power basis. There are polynomial-bit degree-one prime ideals \(P\) for which \(\mu(P^{-1})<1\), yet the following search from **all \(2n\) signed roots** in \(P^{-1}\) produces no nonzero word outside those roots. At each step take at most \(m\) retained parents, multiply each by any root of unity, sum, divide by any nonzero \(D\in R\), and retain the quotient if it belongs to \(P^{-1}\) and has \(q_0\le1\). Repetitions, zero, arbitrary choices of denominators, and any number of steps are allowed.

The exceptional proportion of ordinary ideal classes for the numerator condition is at most \(n^{-\epsilon n+O(n/\log n)}\). A split-prime sampler transfers this result to explicit random inputs. One can simultaneously require the normalized minimum to be at least \(c\sqrt n\) for an absolute \(c>0\), with the probability specified below. The earlier scalar-image criterion supplies the ideal divisibility step. Using the coefficient one-norm counts exactly the numerators available from a bounded number of root-weighted seeds. [Scalar residual classes](../../SCALAR_RESIDUAL_CLASSES.md) · [Relative class number and divisor counts](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision) · [Two- and three-term shell transitions](ALGEBRAIC_INTEGER_DIVISION_FROM_SHORT_SEEDS.md)

## When one division can leave \(R\)

Fix \(0\ne a=\sum_{j=0}^{n-1}a_j\zeta^j\in R\) with \(\sum_j|a_j|\le m\), and suppose \(NP=p>m^n\). Since \(|\sigma a|\le m\) at every embedding, \(P\nmid(a)\). Then
\[
\begin{split}
 &\exists\,D\in R\setminus\{0\}\quad a/D\in P^{-1}\setminus R\\
 &\hspace{14mm}\Longleftrightarrow
 \quad (a)\text{ has an integral ideal divisor } B
                  \text{ of class }[P].
\end{split}
\]
In the forward direction, \(x=a/D\) has exact denominator ideal \(P\). In particular \(D\in P\), \(B=(x)P\) is integral of class \([P]\), and \((a)=B((D)/P)\). Conversely write \(BP^{-1}=(x)\) for a divisor of the stated class. Since \(P\nmid(a)\), it does not divide \(B\), so \(v_P(x)=-1\) and \(x\in P^{-1}\setminus R\). Now \(D=a/x\) is integral because \((D)=P(a)/B\).

The equivalence concerns membership after division. For a given \(B\), all possible quotients are the generators of \(BP^{-1}\). A physical cap requires that at least one of those generators meet it. At the sampler scale \(p>2^{n^5}\) below, this extra condition at cap one also follows. Indeed, let \(d=n/2\). The \(d-1\) circular-unit logarithms from \((1-\zeta^j)/(1-\zeta)\) span the zero-sum real logarithm space and have sup norm at most \(\log n\), by the sine bounds on each numerator and denominator. Rounding coefficients in this basis to nearest integers gives a unit \(u\) with
\[
 \max_\sigma|\sigma(ux)|\le n^{(d-1)/2}|Nx|^{1/n}
               \le n^{(d-1)/2}m\,p^{-1/n}<1 .
\]
Here \(NB\le|Na|\) and \(|Nx|=NB/p\). Parseval gives \(q_0(ux)<1\), and replacing \(D\) by \(D/u\) preserves its integrality. This existence argument is optional for the obstruction, which uses only the forward implication and pays no principal-generator search. [Circular logarithm basis](CIRCULAR_UNIT_UNIFORM_BALANCING.md#rounding-the-circular-logarithms)

## Counting the excluded classes

Every available numerator from roots has coefficient one-norm at most \(m\), and each vector in this integer one-norm ball is the sum of at most \(m\) signed roots. There are at most \(2^n\binom{m+n}{n}\) vectors, by choosing signs and absolute values. Thus the logarithm of their count is at most \((1/4-\epsilon)n\log n+O(n)\).

For a nonzero numerator, \(\log|Na|\le n\log m=O(n\log n)\). Each odd prime ideal has norm \(1\bmod 2n\), since the image of \(\zeta\) has \(n\)th power \(-1\) and has exact order \(2n\). The total odd prime multiplicity is therefore at most \(n\log m/\log(2n+1)=O(n)\). An exponent \(e\) contributes at most \(2^e\) choices of divisor. The one dyadic prime is principal, so changing its exponent adds no new classes. Even counting every dyadic exponent separately adds only \(O(1+n\log n)\) choices. Each \((a)\) yields at most \(\exp(O(n))\) divisor classes in total.

The full class number is at least \(h^-=n^{n/4}\exp(-O(n))\). Taking the union of the divisor classes over nonzero numerators and dividing by the class number gives
\[
       \Pr_{\rm classes}[\text{a numerator has a divisor in the class}]
            \ \le\ \exp\bigl(-\epsilon n\log n+O(n)\bigr).
\]
On every other class represented by \(P\) as above, an admissible quotient from the roots belongs to \(R\). Its nonzero elements of grade at most one are precisely the signed powers of \(\zeta\). A zero numerator contributes only zero. Induction now proves the closure assertion. [Class-number estimate to exponential precision](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

## Prime height and the physical minimum

Take \(X=2^{n^5}\), sample a uniform rational prime \(X<p\le2X\) with \(p\equiv1\bmod 2n\), and choose a uniform primitive \(2n\)-th root \(\omega\bmod p\). Use \(P=(p,\zeta-\omega)\) itself. The split-prime class sampler proves that \([P]\) has probability \((1+O(e^{-c_1 n^2}))/h_K\) in each ordinary ideal class. It establishes this estimate before passing to the unitary quotient \(P/\bar P\). Thus the arithmetic failure probability remains at most \(\exp(-\epsilon n\log n+O(n))\). Sampling, verifying \(p,\omega\), and forming \(P^{-1}\) have expected polynomial bit cost. The construction samples the instances without checking the event of good closure. [Split-prime sampler and interval normalization](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) · [Thorner and Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

In the coefficient metric, \(\operatorname{covol}(P^{-1})=1/p\). The cube form of Minkowski's theorem gives \(\mu(P^{-1})\le n p^{-2/n}<1\), as \(p>n^{n/2}\). Every shortest word therefore lies outside the computed closure. If an integral coefficient lattice is required, multiply \(P^{-1}\), its seeds and its cap radius by \(p\). Division commutes with this common scaling, squared costs are multiplied by \(p^2\), and the normalized minimum is unchanged.

The written basis gives a cheap fractional seed directly. Ordinary LLL with parameter \(3/4\) returns \(b_1\ne0\) with \(\|b_1\|\le2^{(n-1)/4}p^{-1/n}<1\) at \(p>2^{n^5}\). Thus \(b_1\notin R\). Its first \(n\) rotations are linearly independent over \(\mathbb Q\) and have the same cost. Obtaining a fractional seed from the input therefore takes polynomial bit time, despite the closure of the prescribed integral starting population.

For the optional normalized lower bound put \(g=p^{-2/n}\). Choose \(Y=(c_0 n^{1/4})^n\) with a fixed sufficiently small \(c_0>0\). There are at most \(Y^s\zeta_K(s)\) integral ideals of norm at most \(Y\), for \(s=1+1/\log^2 n\). At most \(n\) prime ideals have any one specified prime-power norm. Using the progression of odd prime ideal norms gives
\[
 \log \zeta_K(s)\ \le\ O(1)+2n\sum_{j\ge1}(2nj+1)^{-s}
                      =O(\log^2 n).
\]
The dyadic Euler factor is bounded. Hence the number of these ideals is at most \(Y\exp(o(n))\). Taking \(c_0\) sufficiently small in the class-number estimate shows that their classes occupy a proportion at most \(e^{-c_2 n}\). For every remaining class \([P]\) and every nonzero \(x\in P^{-1}\), the ideal \((x)P\) in that class has norm greater than \(Y\). AM–GM and normalized Parseval give
\[
              q_0(x)\ \ge\ |Nx|^{2/n}
                 >Y^{2/n}p^{-2/n}
                 =c_0^2\sqrt n\,g .
\]
Together with Minkowski this gives \(c_0^2\sqrt n<\mu(P^{-1})/g\le n\). Both this conclusion and closure hold with probability \(1-e^{-\Omega(n)}\) under the stated sampler. The cap seeds can be much dearer than a shortest word at this prime height. The construction controls the specified iterative operations in this physical chart. It gives no time lower bound for unrestricted marked SVP.

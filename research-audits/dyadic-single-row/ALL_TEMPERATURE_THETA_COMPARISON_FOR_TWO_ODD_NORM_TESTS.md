# Centered theta values at every temperature on two different odd-norm tests

Two tests made from the **same** canonical unary input have different least odd grades, the same marked genus, and identical scalar theta coefficients below the decision grade. Their positive centered theta values at every real temperature have log ratio of absolute value at most \(\exp(-\Omega(\sqrt{E/\log n}))\), where the source minimum is \(E=\Theta(n^{1/2+\delta})\) for a fixed \(\delta>0\). This holds on the tests that disclose the complete ordinary first shell, a near-shortest odd vector and two possible least odd grades separated by a relative \(\Omega(1/n)\). The example uses the grade-search call without a binary address. [Near-gap construction](ODD_NORM_DECISIONS_WITHIN_A_VANISHING_RELATIVE_GAP.md#a-relative-decision-gap-for-sources-of-bounded-integral-minimum)

## Selecting the two tests

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\), and \(q_0(x)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(x\bar x)\), the sum of the squares of the power-basis coefficients. Use the protected two-window reference ideal \(I\), *before* its optional compilation into a single prime. It satisfies \(I\bar I=R\). Its ordinary metric dual is \(I^\#=I\), since the signed power basis of \(R\) is orthonormal and the dual of an ideal for this pairing is its inverse conjugate. The window construction fixes a sufficiently large dyadic lower degree \(b_0\) and writes \(n=e b_0\). For all sufficiently large dyadic \(n\), the polynomial-size split prime in that construction gives \(E=\mu(I)=\Theta_{b_0}(n^{1/2+1/(b_0+2)})\). The complete first shell occupies one of the \(e\) packets, with its one nonzero entry a shortest word of the fixed-dimensional lower ideal. There are at most \(e\,3^{b_0}\) firsts by ordinary packing. The cited split-prime search, lower-lattice shell and all its packet placements are computable in polynomial time in \(n\) for fixed \(b_0\). [Window and prime supply, equations (9)–(10)](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md) · [Single-packet first shell](SHORTER_WORDS_IN_EVERY_FINE_RESIDUE_OF_A_USEFUL_ARM.md)

Put \(k=\max(4,\lceil\log_2 n\rceil)\). Choose the auxiliary split prime \(p=n^{O(k)}\) of the near-gap construction. Its site ideals have no nonzero integral coefficient word of grade less than \(k\). In particular \(p\ge\binom{n}{\lfloor(k-1)/2\rfloor}\), since distinct subset indicators of that size cannot have the same evaluation. Thus \(p-1>e\,3^{b_0}\) eventually. At some site \(P=(p,\zeta_{2n}-a)\), one source first has nonzero coordinate: a first is primitive, and vanishing at every site would put it in \(pI\). Fix a nonzero linear identification \(I/PI\simeq\mathbb F_p\), denoted \(\alpha\). At least one nonzero value \(b_+\) of this coordinate occurs on the first shell and at least one nonzero value \(b_-\) does not. Enumeration of the supplied prime bank, the complete lower shell and all \(p-1\) values costs \(n^{O(k)}\operatorname{poly}(\beta)\), including rejected sites and primes, where \(\beta\) is the original input bit length. Both inputs can consequently be produced and their answers distinguished using their original arithmetic.

At \(B=E\), take \(A=k^2\), the least positive odd \(W>2AE/(k-2)\), \(g=2AE+W\), and \(d_0=\min(A,\lfloor W/2\rfloor)\). For \(b\ne0\) the native kernel and its squared norm are
\[
  K_b=\{(x,t)\in I\oplus R:\alpha(x)=b\,t(a)\},\qquad
  Q(x,t)=2Aq_0(x)+Wq_0(t).
\]
Use the same orthogonal cubic tracks of weights \(g+2d_0\) and \(2AE-2\) on both inputs, giving the full query lattices \(M_b\). The latter track contains exactly the known ordinary first shell. The former contains the exhibited odd representative. Every nonzero pure sponsor word costs at least \(kW>g+W\). Every mixed word costs at least \(g\), with equality precisely at a signed monomial sponsor and a source first, rotated to coordinate \(b\). On odd words the next larger source or sponsor grade adds at least \(2A\) or \(2W\), respectively. The two least odd grades are therefore \(g\) on \(M_{b_+}\) and \(g+2d_0\) on \(M_{b_-}\). The complete series below \(g\) agree: the pure source condition is always \(\alpha(x)=0\), and the other short contributions are independent of \(b\).

Over \(\mathbb Z_p\), multiply the sponsor by a unit of \(R\otimes\mathbb Z_p\) whose component at \(a\) lifts \(b_+/b_-\), whose component at \(a^{-1}\) is its exact inverse, and whose other components are one. This is a norm-one multiplier, hence a marked isometry between the two local kernels. The two sites are different. Away from \(p\) the condition of index \(p\) disappears, and the real spaces and both additional tracks agree. This proves equality of marked genus on the same original source.

## A uniform bound for the log ratio

Use \(\Theta_V(s)=\sum_{y\in V}\exp(-s\,q_0(y))\), or the same notation with the displayed physical quadratic form on a full query. For a query inverse temperature \(\tau>0\), write \(u=2A\tau,\ v=W\tau,\ H=\sqrt{W/(2A)}\). Thus \(v=H^2u\) and \(H>\sqrt{E/(k-2)}\). The common orthogonal factors cancel exactly. For all sufficiently large \(n\), uniformly for **any** two nonzero labels \(b,b'\),
\[
 \left|\log\frac{\Theta_{M_b}(\tau)}{\Theta_{M_{b'}}(\tau)}\right|
 \ \le\ \max\{2p\,e^{-\pi^2H/4},\,4n\,e^{-H}\}
 \ \le\ e^{-H/2}.
\]

For \(u\le1/H\), write the split-site equality as the average of its \(p\) additive characters. A nontrivial normalized source characteristic function is, by Poisson summation,
\[
   \frac{\Theta_{I+s}(\pi^2/u)}{\Theta_I(\pi^2/u)},\qquad
     s\in (PI)^\#\setminus I^\#=\bar P^{-1}I\setminus I .
\]
Here \(s\) denotes a representative of that character's dual coset; changing its sign gives the same theta value. Every point \(y\) of the coset is nonzero. Since \((y)\subseteq\bar P^{-1}I\), \(NI=1\) gives \(|N_{K/\mathbb Q}y|\ge 1/p\), so \(q_0(y)\ge p^{-2/n}\ge1/2\) eventually. Splitting the exponent in half, then applying the centered Gaussian bound \(\Theta_{I+s}(t)\le\Theta_I(t)\), bounds this characteristic function by
\[
 e^{-\pi^2/(4u)}\,\Theta_I(\pi^2/(2u))\le 2e^{-\pi^2H/4}.
\]
Indeed the count at integral grade \(j\ge1\) is at most \((n+1)^{2j}\): the degree-\(2j\) interpolation polynomial in pairings with a shell point separates it from all other points on that shell. Thus \(\Theta_I(t)\le2\) for \(t\ge 2\log(n+1)+\log 2\), below \(\pi^2H/2\) eventually. The normalized sponsor characteristic functions lie in \([0,1]\), again by Poisson. Dividing \(\Theta_{K_b}(\tau)\) by the common quantity \(\Theta_I(u)\Theta_R(v)/p\) therefore gives a value in \([1,1+2(p-1)e^{-\pi^2H/4}]\).

For \(u\ge1/H\), one has \(v\ge H\). For each sponsor \(t\), the source contribution is the Gaussian mass of one coset of \(PI\), at most \(\Theta_{PI}(u)\). The zero sponsor contributes this full mass for every \(b\). Consequently
\[
 1\le\Theta_{K_b}(\tau)/\Theta_{PI}(u)
       \le \Theta_R(v)
       =\left(\sum_{j\in\mathbb Z} e^{-v j^2}\right)^n
       \le \exp(4n e^{-H})
\]
once \(H\ge\log 2\). This proves the stated uniform bound. The final simplification uses \(\log p=O(\log^2 n)\) and \(H=\Omega(n^{1/4+1/(2(b_0+2))}/\sqrt{\log n})\).

The two permissible answer intervals of a centered-scalar oracle with inverse-quasipolynomial relative accuracy overlap **at every common temperature**, even if the next temperature depends on earlier shared answers. This is a precision statement about these scalar observables. The displayed small difference has a polynomial-bit logarithmic description. Obtaining that difference directly, computing a much more accurate log normalizer, or using the input-dependent arithmetic of \(\alpha\) is a different interface. The blind centered-scalar comparison gives no lower bound on running time for those operations.

## Direct projection and local translations

For the positive query, the centered Gaussian probability of grade \(g\) is at most \(p\,e\,3^{b_0}\exp(-\pi E)\) when \(n\) is sufficiently large. The zero-syndrome event under independent source and sponsor Gaussians has probability at least \(1/p\), by the nonnegative Fourier expansion above. A grade-\(g\) word needs a source first; the two appended tracks must vanish because the native odd part by itself costs at least \(g\). For inverse temperature \(u\) the source-first probability is at most \(e\,3^{b_0}e^{-uE}\min(1,(u/\pi)^{n/2})\), by the origin and the zero dual term in Poisson summation. Its maximum occurs at \(u=\pi\) once \(E\le n/(2\pi)\), as holds on this family. Black-box amplitude amplification of this event has at best the quadratic improvement over direct draws. This observation concerns direct projection onto the distinguishing grade.

In the odd coset, consider a walk initialized at the exhibited odd orthogonal track. Changing its parity there requires changing the native parity as well. Any such translation costs at least \(g+(g+2d_0)\), and if its cost is strictly less than \(2g+4d_0\), its native part itself has grade \(g\). In particular a quantum walk whose translations all have squared norm below \(2g+2d_0\) preserves the two sectors exactly. This is a constraint on local translations. It does not cover arbitrary resampling, ancillary transforms or a change of the physical metric.

# Two conductor steps for the golden trinomial

Let $K=\mathbf Q(\zeta_{2n})$ have dyadic degree $n\ge16$. Write $j$ for complex conjugation, $\tau(\zeta)=-\zeta$, $F=K^\tau$, $Y=\zeta^2$, and $d=n/2$. The physical input for prescribed norm is a fractional ideal $I$ and a totally positive $h\in K^+$. A marked Gram and a candidate physical Hermitian value give these data by the rank-one conversion. The input determines $D=(h)/(I\bar I)$. The cofactor $A=(x)/I$ of a solution is unknown and satisfies $A\bar A=D$.

## An exact criterion for two conductor steps

Suppose $D=D_0R$ for an odd integral ideal of $F$, with $D_0+\tau_F D_0=O_F$, where $\tau_F(Y)=-Y$. Write $M=(N_KD)^{1/(2n)}$. For a solution $x$, let
$$
 \Delta=N_K\bigl(\tau A/(A+\tau A)\bigr)^{1/n}.
$$
For each fixed $1<c<\sqrt2$, an input-only bounded-error quantum quasipolynomial algorithm recovers every solution satisfying
$$
                         M/c\le\Delta\le c .
$$
The cost is quasipolynomial in the degree and polynomial in the written bit length. Solutions outside the window may be absent from the list. No knowledge of $A$, of the prime allocations, or of the value of $\Delta$ is needed to run the algorithm.

Run the existing asymmetric phase algorithm with parameter $c$. Its first interpolation lists the line $xF$ whenever the first defect is at most $c$. On that line the child cofactor $C$ is characterized by $CO_K=A+\tau A$. This works prime by prime because the support is odd and the extension is unramified there. The exact norm identity $N_K A=N_F(C)^2\Delta^n$ gives $N_F(C)^{1/d}=M/\Delta$. The support of $C$ lies in $D_0$, disjoint from its sign translate. Therefore the second defect is the entire child cofactor in normalized units, and the next child has cofactor one. After two successful interpolations one can finish by testing for a generator with the prescribed Hermitian norm in the twice-lowered field. All false branches have the same fixed degree, bounded list size, and polynomial bit-height bounds as in the phase algorithm. This is a specialization of that algorithm with an exact description of its two costs. [Asymmetric phase algorithm and child ideal formula](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md) · [Lenstra and Silverberg](https://arxiv.org/abs/1706.07373)

## The two costs in prime coordinates

Put $f=1+\zeta-\zeta^2$. For a golden probe the known ideal $D$ is $(f\bar f)$, including after scrambling the model. Here $f\bar f=3-Y-Y^{-1}$. Any common prime with the sign translate would divide their sum 6. At 2 the generator is a unit. At 3 a common root would have $Y^2=-1$, whereas $Y$ has order $n>4$. This proves the support hypothesis. Galois conjugating the probe or multiplying it by a root of unity preserves the test. With $\phi=(1+\sqrt5)/2$,
$$
       M=|N_K f|^{1/n}=\phi(1+\phi^{-n})^{2/n}.
$$
In particular $M<1.62$ for $n\ge16$, whereas $M^2>2.6$.

The involution $\rho=j\tau$ preserves $(f)$, and $\tau(f)$ is associated to $\bar f$. The two supports of $f,\bar f$ are disjoint since a common root of $1+X-X^2$ and $1-X-X^2$ in odd characteristic would be zero. At each supporting rational prime there are two geometric roots of $f$, either a split pair $Q,\rho Q$ of degree one or a single prime of degree two. Indeed the two polynomial roots are $z,-1/z$ of the same order $2n$; the double-root prime 5 is excluded since its root has order dividing 4. The prime in the latter case splits in $K/F$, with $\tau Q=jQ$. Write $e$ for the exponent at each prime of $f$ over $p$. For the actual cofactor let the exponents at the sites of $f$ be $e-b,e-b'$ in the split case and $e-b$ in the other case. Conjugate sites carry the complementary exponents. Then

| Sites of $f$ above $p$ | Contribution to $n\log M$ | Contribution to $n\log\Delta$ |
| --- | ---: | ---: |
| Two degree-one sites | $2e\log p$ | $2\lvert e-b-b'\rvert\log p$ |
| One degree-two site | $2e\log p$ | $2\lvert e-2b\rvert\log p$ |

For example, $\tau Q=j\rho Q$, so the two differences in the first row have opposite signs and absolute value $|e-b-b'|$, each repeated at a conjugate site. Taking the positive parts gives the displayed exponent. The two log costs sum to $\log M$. At either extreme one of them exceeds the phase threshold.

## Guessing large contributions and counting the covered masks

Classify a rational prime as heavy when its weight $2e\log p$ exceeds $n/(\log n)^2$. There are $O(\log^2 n)$ such primes. Quantum factorization supplies the sites. Enumerate all allocations there. For each guess form the integral factor $H$ of $A$ at those primes, replace $I$ by $IH$, and keep $h$ fixed. On the correct guess $x\in IH$ and its cofactor is $A/H$. All branches remove exactly the same rational-prime part from $D$, so the support condition remains valid. Each prime has at most two exponent choices to specify, each with at most $O(n)$ possible values. The number of trials is $\exp(O(\log^3 n))$. This handles arbitrary allocations at the heavy primes.

Here is one explicit coverage statement for the remaining primes. At each remaining site of $f$ draw $b$ uniformly from the integers $0,\ldots,e$, independently between sites. Set $W_p=2e\log p$, $W=\sum W_p$, and write $Z_p$ for the third column in the table. Assume the degree-two sites carry at most $W/3$ of the remaining weight. This is a restriction on the factorization of the known probe. The probability is over allocations at its sites, with no assumption about random primes, ideal classes, or random Grams.

For a split pair, $\mathbb E[Z_p]/W_p=(e+2)/(3(e+1))\in[1/3,1/2]$, by summing the distance of two independent uniform integers in $[0,e]$. For a degree-two site the mean fraction lies in $[1/2,1]$. It follows that both $\mathbb E\sum Z_p$ and $W-\mathbb E\sum Z_p$ are at most $2W/3$. If $W=0$ the solution is already in the generator branch. Otherwise Hoeffding's inequality and $\sum W_p^2\le nW/(\log n)^2$ show that, except with probability $2\exp(-\Omega(\log^2 n))$, both realized costs divided by $n$ are below $\log(7/5)$. The fixed slack is $\log(7/5)-(2/3)\log(1.62)>0$. The two-step algorithm therefore succeeds on this fraction of masks even with arbitrarily many unguessed prime sites. The same conclusion holds for any fixed compatible allocation that satisfies the two deterministic bounds.

With squarefree remaining support the formula is sharper. Every degree-two site contributes its full weight and each split pair independently contributes either zero or its full weight with equal probability. Thus the larger expected cost divided by $n$ is $(W+W_{\rm inert})/(2n)$. Any fixed margin below $\log\sqrt2$ suffices. If all surviving sites have degree two the split contribution vanishes, and their orientations do not reduce the first charge. The calculation gives no theorem that the Lucas numbers have a particular split-prime fraction at infinitely many dyadic degrees.

## Return to exact shortest vectors

In the hidden short-probe theorem the outer routine enumerates physical Hermitian values through the primitive energy cap $E$. For the golden shape the true value gives exactly the $D$ above, even when the ideal coordinates have been hidden. Apply the two-step search to compatible candidates. One word of energy at most $E$ gives $n$ independent rotations in the integral dual. Exact Fincke–Pohst enumeration with these dual probes certifies the full parent shortest shell in $n^{O(1+E^2)}\operatorname{poly}(S)$. Repeating the bounded list procedure until that certificate succeeds gives zero-error expected quasipolynomial time on the deterministic window promise for $E=\operatorname{polylog} n$. The fraction-of-masks bound concerns the window. It is separate from the success probability of the quantum algorithm on each promised input. [Physical value acquisition and verification](TRINOMIAL_WITNESSES_IN_HIDDEN_IDEALS.md)

The exact replay distinguishes a first-step failure from a second-step failure and from success. All three occur on nonprincipal examples of squared minimum three. It checks the ideal arithmetic in public coordinates, including the cofactor-one grandchild. The experiment does not run quantum interpolation. [Replay, counts and minimum certificates](research-audits/sparse-prime-charts/golden_fold.md)

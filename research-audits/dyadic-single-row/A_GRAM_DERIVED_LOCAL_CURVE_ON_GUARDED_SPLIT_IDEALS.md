# A Gram-derived local curve carrying a shortest word

On a family of nonprincipal weighted unary ideals with growing normalized minimum, the actual weight gives the coefficients of a one-parameter rational function at 5. Evaluating the function over a small local field supplies a reading of an original minimum. The algorithm reconstructs the hidden split-prime orientation and certifies the complete first shell. The family uses the two protected windows and the original-word reader at 5. [Guarded split ideals](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md) · [Bounded real reading](ONE_BOUNDED_REAL_READING_OF_THE_ORIGINAL_WORD.md) · [Local rational curves](LOCAL_RATIONAL_CURVES_FOR_BOUNDED_REAL_READINGS.md)

## Input and promise on its field chart

Write $K=\mathbb Q(\zeta_{2n})$, $R=O_K$, and $K_d=\mathbb Q(\zeta_{2d})$ for a standard subfield of fixed dyadic degree $d\ge2$. The written field chart gives $I$ and the invariant weight $\alpha$ with squared grade $q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n$. Take $p\ne5$, the oriented fiber over $Q\mid p$ in $K_d$, and the two guarded runs as in the linked construction. Assume its three numerical window inequalities, which the algorithm checks using the exact lower minimum $E=\mu(Q,q_0)$. Its coefficient-metric model $I_S$ has a first shell
\[
        \mathcal W=\bigcup_{0\le j<n/d}\zeta_{2n}^j\operatorname{Min}(Q,q_0)
\]
of grade $E$, with every other nonzero grade at least $E+1$ by integrality. The mask $S$ is unknown. The model is unitary, $I_S\bar I_S=R$.

Put $i=\zeta_{2n}^{n/2}$, $P=(2+i)R$, $\sigma\zeta_{2n}=\zeta_{2n}^5$ and let $a$ be least with $5^a>8n$. Write $\theta=\zeta_{2n}+\zeta_{2n}^{-1}$, taking $n\ge4$. In the specified chart the promise is
\[
 I=s I_S,\qquad \alpha s\bar s=(1+t\theta)^2,\qquad t\in\mathbb Q\cap\mathbb Z_5.
\]
Here $s$ is a unit at both $P,\bar P$, and $s\equiv\bar s\pmod {P^a}$ in the local ring. Neither $s$ nor $t$ is supplied. Require $2|t|<1$ and
\[
      E(1+2|t|)^2<(E+1)(1-2|t|)^2.                         \tag{1}
\]
Every minimum in the new metric is therefore $s$ times a member of $\mathcal W$. For any such winner $s\zeta^j z$, its rotation $s z$ has the identical grade in this metric. At least one unrotated $sz$ with $z\in\operatorname{Min}(Q,q_0)$ is consequently a winner even when the tilt separates some lower orbits. Since the original determinant scale is $\operatorname{GM}(\alpha s\bar s)$, its normalized minimum is between $E^2/(E+1)$ and $E+1$.

The chart hypothesis matters: replacing the written chart by an arbitrary scalar changes $s/\bar s$ at $P$. For the chart above, the least positive rational integer $c$ with $cI\subseteq R$ is prime to 5 because $I$ is the unit ideal at both primes over 5. Obtain $c$ by denominator clearing in the power basis and check these local unit conditions. Then $Y(x)=cx$ is integral on $I$, is a local basis coordinate at $P$, and satisfies $\sigma Y/Y=\sigma x/x$. All inverse operations below take place on units.

## Generating and verifying the labels

From the written weight compute the unit square roots $v$ of $\alpha/\sigma\alpha\bmod P^a$, rejecting an invalid local valuation or an empty list. There are at most two roots because 5 is odd; finite-field factoring followed by Hensel lifting finds them. The residue of $\theta$ is outside $\mathbb F_5$. Indeed equality of $\zeta^5+\zeta^{-5}$ and $\zeta+\zeta^{-1}$ would give $\zeta^5=\zeta^{\pm1}$ at a prime preserving its order $2n$. Thus $1+b\theta$ and $1+b\sigma\theta$ are units for every $b\in\mathbb Z_5$. The field $K_d$ completes at $P$ to the unramified field of degree $d/2$ over $\mathbb Q_5$.

For each $v$, every unit $u$ of this lower local ring modulo $5^a$, and every $b\in\mathbb Z/5^a$, form the label
\[
       (2-i)^a\ v\,u\,\frac{1+b\sigma\theta}{1+b\theta}\pmod {P^a}.         \tag{2}
\]
The denominator is a unit throughout this example, so the direct residue loop suffices. The fraction genuinely varies with $b$ since $\sigma\theta-\theta$ is a unit. The coefficients include the square root obtained from the actual Gram through $\alpha$.

For an unrotated winner $x=sz$, the lower first word $z$ is a unit at the lower prime over $2+i$. If it were divisible there, division by $2+i$ would keep it in $Q$ and divide its grade by five. Hence $u=(\sigma z)/z$ occurs in the lower loop. The local reality of $s$ and the exact weight identity give
\[
       \left(\frac{\sigma s}{s}\frac{1+t\theta}{1+t\sigma\theta}\right)^2
                         \equiv \frac{\alpha}{\sigma\alpha}\pmod {P^a}.
\]
Taking $b=t\bmod5^a$ therefore makes one instance of (2) equal to $(2-i)^a\sigma Y(x)/Y(x)$. This is the residue of the bounded real quadratic reading in the linked theorem. Its shifted decoding on the actual $I$ includes $x$ at the original unary cap $ng(I,q_\alpha)$.

There are at most $2\cdot5^{a(1+d/2)}$ labels, polynomial in $n$ at fixed $d$. Try every label, retain the actual returned words through the cap, and test each against every $z_0\in\mathcal W$. The list of lower minima costs $2^{O(d)}\operatorname{poly}(\beta)$ at fixed $d$ and its size is at most $3^d$ by reduction modulo three. Set $s'=x/z_0$ and use the valuations of $I/s'$ at the specified $p$-sites to read the candidate mask. Verify the two guarded runs and full fractional-ideal equality by HNF, including all sites away from $p$. Finally require, at the embeddings of the written field,
\[
             E\max_\tau \tau(\alpha s'\bar s')
               <(E+1)\min_\tau \tau(\alpha s'\bar s').                        \tag{3}
\]
Positive algebraic comparisons decide (3) exactly. Acceptance proves on any input that the complete original first shell is obtained by repricing $s'\mathcal W$ and retaining all ties. It also recovers the source orientation in the verified scalar model. No recognition of the unknown parameter $t$ is needed after (3). A promised instance has a passing trial by (1). All failed labels, source decodes and certificates have bounded-error expected total cost $2^{O_d(\log^2(2n))}\operatorname{poly}(\beta)$; amplify over the finite bank. This pricing assumes the displayed lower guard data. A polynomial collection of candidate primes and fibers can also be tested after checking the guard inequalities on each.

For the guarded family, $p$ may be taken polynomial in $n$, with $2^{\Theta_d(n)}$ distinct ordinary nonprincipal classes at $E\ge(2n+1)^{2/d}$. Arbitrarily small real $t$ can have any prescribed residue modulo $5^a$: divide its integral residue lift by a sufficiently large positive integer congruent to one modulo $5^a$. The solver uses the given Gram and lower field across these unknown parameters and masks. The construction establishes coverage on the stated locally aligned charts; it supplies no such curve for every chart or every input ideal. The earlier source-neighbor test remains a separate conditional way to recognize these split orientations.

As a finite local check, take $n=8,d=4,a=3$, $t=2/12501$, $s=3+\theta+125\zeta$, and $z=1+\zeta^2$. In the local ring $(\mathbb Z/125)[Z]/(Z^4-68)$ at $P$, $Z$ represents $\zeta$, $i=68$ and $\sigma Z=68Z$. In increasing power order one square root $v$ is $(26,25,65,110)$ and $u=(68,0,56,0)$. The product before the factor $(2-i)^a$ in (2) and direct evaluation of $\sigma(sz)/(sz)$ both give $(77,54,77,8)$; the final label is $(58,91,58,32)$. This check isolates the congruence and its orientation. The growing-degree construction uses the guarded model to verify global minimality.

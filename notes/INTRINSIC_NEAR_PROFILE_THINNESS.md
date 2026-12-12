# A thin near-shortest profile family and its narrow-window limit

For a dyadic ring $R=\mathbb Z[X]/(X^n+1)$ acting isometrically by $J$, the physical orbit profile of $x$ is $P(x)=\sum_{j<n}(J^jx)(J^jx)^{\mathsf T}$ in orthonormal coordinates. The [adaptive exact reduction](NEAR_PROFILE_UNIMODULAR_REDUCTION.md) uses directions perpendicular to the affine hull of previously found profiles. A unique shortest orbit can be exponentially close to that hull even after the measurement frame has been well conditioned. The construction below concerns a constant relative window. A narrower window gives a complementary rigidity result for the same pattern.

## A short measurement frame can be physically well conditioned

Let $d$ be the integer dimension, $\mu$ the squared minimum and $B\in[\mu,F^2\mu]$ the usual primal incumbent, with $F=(d+7)^2$. The approximate CVP algorithm on $L^\#$ has absolute error at most $2F\lambda_d(L^\#)\le 2Fd/\sqrt\mu$. Fix $T=16F^2d^{3/2}/\sqrt B$. Request dual vectors near $Te_i$ in orthonormal physical coordinates. Rational Gram--Schmidt vectors, normalized to dyadic approximations, give rational targets within $T/(8\sqrt d)$ of these points using polynomial bit precision, including the conditioning of the original rational Gram. The returned vectors, with one vector in each matrix row, differ from $TI_d$ by operator norm at most $\sqrt d$ times the maximum row error, hence by at most $T/4$. This gives a frame with singular values in $[3T/4,5T/4]$, and row lengths polynomial in $d$ divided by $\sqrt\mu$. Flagged failures can be retried; the preprocessing has expected quantum quasipolynomial cost at fixed ring rank. Orbit profiles in the scaled readings and physical orbit profiles are then related by a linear map of bounded condition number on symmetric matrices. [Galactic, Theorem B(c)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L440)

## The rank-two family

Take any power of two $n\ge256$, fix $\ell\in\{0,\ldots,n-1\}$ and put $\epsilon=2^{-n/32}$. There is a polynomial-bit $g\in\mathbb Q[X+X^{-1}]$ whose values at $\zeta=e^{\pi i/n}$ and $\bar\zeta$ belong to $[\epsilon,2\epsilon]$, and whose other embedding values belong to $[1,1+\epsilon]$. In the real algebra, the projector onto the chosen conjugate pair has coefficients $(2/n)\cos(\pi j/n)$ in the power basis, for $0\le j<n$. Start from $(1+\epsilon/2)I-(1-\epsilon)P$ with this projector $P$. Round its coefficients symmetrically on the grid $\epsilon/(16n)$ using rational approximations to the cosines. A total coefficient error below $\epsilon/4$ is enough at every embedding and can be certified by the dyadic cosine half-angle recursion. Write $q_g(b)=\operatorname{Tr}(g b\bar b)/n$ and $t=q_g(1)$. We have $t\le 1+\epsilon$ and for the nonconstant power-basis coefficients $|g_j|\le 3/n$. The arithmetic--geometric mean and integrality of the field norm give
$$
     q_g(b)\ \ge\ s=(\mathrm N g)^{1/n}\ge\epsilon^{2/n}
                 =2^{-1/16}>0.957,\qquad 0\ne b\in R .
$$

Use the rank-two module and metric
$$
 L=\{(a,b)\in R^2:a(1)\equiv b(1)\pmod2\},\qquad
 Q(a,b)=\tfrac12\|a\|^2+q_g\big(b-\tfrac13X^\ell a\big)
$$
with the usual coefficient norm on the first track. The congruence is well defined because $X^n+1$ vanishes at one modulo two. Clearing denominators and removing integer Gram content preserves every energy ratio and normalized profile altitude.

The only shortest vectors are the signed simultaneous rotations of $(1,e)$, where $e=X^\ell$. Their squared energy is $\mu=1/2+4t/9<0.947<s$. Indeed, a nonmonomial nonzero $a$ costs at least one in the first track and a nonzero pure $b$ costs at least $s$. For a monomial $a$ rotate to $a=1$. The parity constraint excludes $b=0$. If $b\ne e$, then
$$
 q_g(b-e/3)=\tfrac23 q_g(b)+\tfrac13 q_g(b-e)-\tfrac29t
             \ge s-\tfrac29 t>\tfrac49 t ,
$$
because $s>2t/3$. This proves uniqueness up to signed rotation. For every $j\ne\ell$, both learned words $(1,\pm X^j)$ have energy
$$
       \tfrac12+\tfrac{10}{9}t \ \pm\ \tfrac23 g_{\ell-j}
       <1.8\mu
$$
with the coefficient read negacyclically. The diagonal coefficient $t$ also satisfies $t\ge1-2/n$.

Write the physical coordinates as $(a/\sqrt2,\sqrt g(b-ea/3))$ using the positive square root in the real algebra. As the sign and $j$ vary, the indicated profiles have the form $P_{\mathrm{center}}\pm A(X^j)$. In frequency coordinates the varying part at an embedding acts on a complex input $z$ by the Hermitian matrix
$$
 A_\sigma(z)=\begin{pmatrix}
    0 & \sqrt{g_\sigma/2}\,\bar z\\
    \sqrt{g_\sigma/2}\,z & -(g_\sigma/3)(\bar e_\sigma z+e_\sigma\bar z)
 \end{pmatrix}.
$$
This follows by expanding the outer products and averaging simultaneous rotations. The conversion between normalized frequency Frobenius norm and the physical matrix Frobenius norm contributes the same factor for all $z$. For $g_\sigma\le1+\epsilon$,
$$
  g_\sigma |z|^2 \le \|A_\sigma(z)\|_F^2
     \le \big(1+4g_\sigma/9\big) g_\sigma |z|^2 <2g_\sigma|z|^2 .
$$
The affine span of the learned profiles is the center plus the span of $A(X^j)$ for $j\ne\ell$. In the $g$ metric the distance of $X^\ell$ from the span of the other power coordinates equals $1/\|g^{-1/2}X^\ell\|$. Its squared denominator is $\sum_\sigma g_\sigma^{-1}/n\ge1/(n\epsilon)$. The displayed norm comparison shows that the altitude of the true profile, divided by its distance $\|A(X^\ell)\|_F$ from the center, is at most
$$
                \sqrt{2n\epsilon/t}=2^{-\Omega(n)}.
$$
The data have polynomial bit size, so the reciprocal exceeds every quasipolynomial in that size. No real normal of unit norm that is constant on the learned affine span can assign the winner a larger normalized difference. This concerns exact conditioning on that span. The constructed SVP is elementary and its true next-shell gap is bounded away from zero; the result is an obstruction to a uniform separation argument on a constant-factor window.

## Rigidity at a narrower window

Here is a limitation on extending the same example to an inverse-polynomial window. Suppose $u,v$ are nonzero in the ambient rational module and $u\pm J^jv$ belong to a lattice $L$ and are nonzero with squared energies at most $(1+\eta)\mu$ for every $j$ except one. Assume the omitted candidate is genuinely shorter than all these words. For each $1\le h<n$, choose two learned indices differing by $h$ modulo $n$; there are such indices for $n\ge4$. By taking sums and differences of the indicated words and their simultaneous rotations, $u\pm J^h u$ and $v\pm J^h v$ belong to $L$. They are nonzero, since $J^h\pm I$ is invertible over the scalar field. The same differences supply $J^\ell v-J^jv$ for a learned $j$, so both omitted signs belong to $L$. If one is zero, the other is twice $u$ up to sign and costs more than the mean energy $2\|u\|^2$ of any learned pair. Thus each omitted sign is nonzero in the case under consideration.

The pure pair inequalities imply $\|u\|^2,\|v\|^2\ge\mu/2$. Their sum, the mean energy of a learned pair, is at most $(1+\eta)\mu$. Thus
$$
 |\langle u,J^h u\rangle|,\ |\langle v,J^h v\rangle|\le\eta\mu
      \quad(0<h<n),\qquad
 |\langle u,J^jv\rangle|\le\eta\mu/2\quad(0\le j<n).
$$
The last inequality uses the lower bound $\mu$ for both signs. The joint physical Gram of the $2n$ columns $J^j u,J^jv$ has diagonal entries in $[\mu/2,(1/2+\eta)\mu]$ and off-diagonal absolute row sum at most $(3n/2-1)\eta\mu$. For $\eta\le1/(8n)$ all its eigenvalues are between $\mu/4$ and $\mu$. In particular, transforming the corresponding two orthogonal tracks into these physical vectors distorts their orbit profiles by at most a constant. In the orthogonal model the missing cross-lag is perpendicular to the other lags. This symmetric family therefore cannot give the preceding thinness mechanism on such a narrow window. General near-shortest profile families need not contain both signs of all the shifts.

## A quadratic equality and the decision/search distinction

Exact conditioning on a quadratic level does more than restricting a module. For example $(1-X)R$ is generated by $1-X$; a submodule retaining this single root retains the entire ideal. More generally, use the fixed-trinomial principal-ideal decision-CVP family with $g=M+X+X^h$, rounded target $T\in q^{-1}\mathbb Z^n$ with bounded coordinates, and $q=8n(M+2)$. Its closest-vector decision problem is NP-complete, and $\mu(gR)=M^2+2$ with just the signed monomial preimages. On $R^2$ give the integral homogeneous form
$$
    H(x,v)=\|qg x-(qT)v\|^2+q^2(M^2+3)\|v\|^2 .
$$
The ordinary first shell consists of $(\pm X^j,0)$ and is known explicitly. Under the single invariant quadratic equality $\|v\|^2=1$ one can de-rotate to $v=1$. The constrained minimum is $q^2(M^2+3+\operatorname{dist}(T,gR)^2)$. This proves NP-completeness of the constrained threshold decision problem, even with polynomially bounded coefficients, polynomial threshold, and the unconstrained optimum supplied. Membership follows by giving the bounded integer witness. The constrained optimum is within $O(n)$ of the unconstrained minimum in multiplicative squared energy. This does not impose a $(1+o(1))$ window. [Fixed-trinomial CVP theorem](../manuscripts/dyadic-decoding/three-shifts.tex)

Finding an optimal constrained witness is NP-hard. The bounded witness relation $H(x,v)\le b$, $\|v\|^2=1$ is polynomially verifiable. These facts do not supply an FNP verification procedure for the optimality of an alleged optimizer. Threshold bisection and witness-prefix queries give an $\mathrm{FP}^{\mathrm{NP}}$ upper bound. There is no ordinary-SVP hardness consequence without a further reduction eliminating the equality.

## Reproducible exact bounds

Run [the interval and coefficient check](../code/experiments/thin_near_profile.py). The code constructs rational notch coefficients by exact integer square-root intervals and verifies the global norm inequalities by rational arithmetic. The following approximate values summarize the certified bounds.

| $n$ | Number of learned signed shifts | Largest learned/true energy | Upper bound for squared relative altitude |
| ---: | ---: | ---: | ---: |
| 256 | 510 | 1.70921 | 2.012 |
| 1024 | 2046 | 1.70653 | $4.778\cdot10^{-7}$ |
| 2048 | 4094 | 1.70621 | $2.223\cdot10^{-16}$ |

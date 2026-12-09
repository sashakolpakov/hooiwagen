# The number of active degrees bounds the radius of binary quartic-tag certificates

Alexander Kolpakov

Consider forms in two quartic tags with several total degrees and any positive Hermitian coefficient metric, including cross-degree terms. Let \(s\) count the distinct total degrees actually occurring on the first semistable term. At quasipolynomial maximum degree, the strict continuous-ball certificate can pass only at \(B/g<(1+o(1))(2s+1)^6\). The exponent here is an explicit upper bound. The proof isolates one homogeneous component over the original ideal and uses an endpoint coefficient of that component. [Homogeneous local interpolation](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md) · [Semistable coefficient quotients](CONTINUOUS_METRICS_FOR_BINARY_QUARTIC_BANKS.md) · [Mixed-weight Mahler argument for Witt forms](../global-unconditional-audit-2026-12-06/WITT_ARBITRARY_METRIC_MAHLER_CEILING.md)

## Setting and quantitative bound

Let \(K=\mathbf Q(\zeta_{2n})\) with \(n\ge16\) dyadic, \(O=O_K\), \(\tau(\zeta)=\zeta^{-3}\), and \(\sigma\) any generator of \(\operatorname{Gal}(K/\mathbf Q(i))\). Write \(W(x)=x^3\tau x\). On a nonzero fractional ideal \(I\), put \(q(x)=n^{-1}\operatorname{Tr}(\alpha x\bar x)\) for totally positive \(\alpha\in K^+\), and \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). Geometric means and averages range over all embeddings. Let a nonzero projective coefficient module consist of forms \(F(Y,Z)\) of bounded numerical total degree \(d\) with
\[
                    F(W(x),\sigma W(x))\in O\qquad\text{for all }x\in I .
\]

Use any compatible positive Hermitian metrics, write \(U\) for the first semistable term, \(\lambda\) for its squared normalized determinant scale, and \(E_B(U)\) for the maximum over the continuous ball \(q(x)\le B\) of the geometric mean of the squared local evaluation norms on \(U\). The certificate is \(\lambda E_B(U)<1\), with \(B>0\). A larger upper estimate for \(E_B(U)\) also obeys the necessary bounds below.

Let \(S\) be the set of total degrees with a nonzero coefficient somewhere on \(U_K\), put \(s=|S|\), and take \(j=\max S\). For \(j=0\), evaluating constant forms at zero gives an image ideal contained in \(O\). Its quotient metric gives \(\lambda E_B(U)\ge1\), so the strict certificate fails.

For \(j>0\), assume \(j<3^{n/4-2}/8\). Put \(J=\lfloor j/(2n)\rfloor\), \(H_J=\sum_{k=1}^J1/k\) with \(H_0=0\), and
\[
 h_n(j)=\frac{(20+5\lceil\log_2(n/10)\rceil)\log 2}{2n}
          +\frac{3\log(j+1)H_J}{8n}.
\]
Then passage of the strict certificate requires
\[
 \log(B/g)<h_n(j)+\frac{1}{2j}\min\{\log((4j)!),\ 6(s-1)\sqrt j\log(4j+1)\}.       \tag{1}
\]
In particular the degree-isolation cost is zero for a homogeneous first term, even if the full bank has other degrees.

## Isolating the highest active degree

For \(F\in U\) and \(x\in I\) let \(f_e=F_e(W(x),\sigma W(x))\), with \(F_e\) the component of degree \(e\). For every integer \(k\) the source contains \(kx\), so \(P(k)=\sum_{e\in S} k^{4e}f_e\in O\). Taking the \(4j\)-th forward difference at zero shows \((4j)!f_j\in O\). This applies to the highest active degree regardless of how many lower coefficients vanish on a particular form.

There is a second denominator that depends on \(S\). At an odd rational prime \(p\), let \(r\in\mathbf Z_p^\times\) be the product of a Teichmüller lift of a generator modulo \(p\) and \(1+p\). At two take \(r=5\). By continuity \(P(k)\) is integral locally for every \(k\in\mathbf Z_p\). Evaluate at \(k=r^i\), \(0\le i<s\). Apply the coefficients of \(\prod_{e\ne j}(T-r^{4e})\) to these evaluations. The result is \(f_j\prod_{e\ne j}(r^{4j}-r^{4e})\), integral at all places above \(p\). All nodes are distinct, including at two. For a positive difference \(l=j-e\), binomial expansion or LTE gives its contribution to the rational denominator exponent:
\[
 b_p(l)=
 \begin{cases}
  2+v_2(4l),&p=2,\\
  1+v_p(4l),&p\text{ odd and }p-1\mid 4l,\\
  0,&\text{otherwise}.
 \end{cases}
\]
Let \(V_j=\gcd((4j)!,\prod_p p^{\sum_{e\ne j} b_p(j-e)})\). Thus \(V_jF_j\) is integral-valued on the whole original ideal for every \(F\in U\). This uses a rational integer, so its normalized ideal log norm in \(K\) is exactly \(\log V_j\), even at a ramified prime.

For one difference \(l\), the number of eligible odd primes is at most the number of divisors of \(4l\), hence at most \(4\sqrt l\); each is at most \(4l+1\). The valuation terms for these primes together with \(v_2(4l)\log2\) sum to at most \(\log(4l)\). Consequently \(\sum_p b_p(l)\log p\le4\sqrt l\log(4l+1)+\log(4l)+2\log2\le6\sqrt l\log(4l+1)\). This proves both bounds on \(\log V_j\) in (1). The exact integer is also computable by trial division through \(4j+1\), in time polynomial in the numerical degree.

## Coefficient quotient and evaluation on the original ball

Choose \(a\) maximal among the exponents of \(Y\) with an active coefficient in total degree \(j\). Write \(C_a=(I^3\tau I)^a\sigma(I^3\tau I)^{j-a}\), and let \(D_a\) be the homogeneous interpolation denominator at degree \(j\). The homogeneous theorem applied to \(V_j F_j\) gives the inclusion of coefficient ideals
\[
 J_a=[Y^a Z^{j-a}]U\subseteq(V_j C_aD_a)^{-1},\qquad
               \frac{\log ND_a}{2jn}\le h_n(j).
\]
Let \(\kappa_\eta\) be the squared operator norm of this coefficient functional on \(U_\eta\). The exact quotient metric on \(J_a\) is \(|z|^2/\kappa_\eta\). The saturated kernel and semistability give \(\lambda\operatorname{GM}\kappa_\eta\ge (NJ_a)^{2/n}\), also in rank one. The norm of \(C_a\) is \((NI)^{4j}\). [Homogeneous denominator estimates](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md) · [Quotient determinant proof](CONTINUOUS_METRICS_FOR_BINARY_QUARTIC_BANKS.md)

Set \(|x_\eta|^2=B/\eta\alpha\) with uniform independent phases in one representative of each conjugate pair and conjugate phases at their partners. At each place the phases of \(\eta W(x)\) and \(\eta\sigma W(x)\) are jointly uniform on the two-dimensional torus. In fact \(3+\tau\) is invertible on the real space of phase coordinates since \(\tau\) has finite order. The two coordinate readings after this map are independent because \(\eta,\eta\sigma\) are distinct and are not conjugates. The resulting torus homomorphism is onto, giving the claimed Haar measure.

At each place take a unit polynomial in \(U_\eta\) attaining \(\sqrt{\kappa_\eta}\). Write the two phase variables as \((uv,v)\), another uniform pair. The polynomial in \(v\) has highest possible power \(j\). Jensen's formula in \(v\) bounds its mean log modulus below by the log modulus of that power's coefficient, a polynomial in \(u\). Jensen again in \(u\) bounds the latter mean below by the log modulus of its highest term, at \(u^a\). That coefficient is nonzero by construction. Exceptional phases where the intermediate coefficient vanishes have measure zero. The log modulus of a nonzero polynomial is integrable on the torus. Equivalently these two leading-coefficient bounds follow by reversing the one-variable polynomials before applying Jensen. With \(\gamma=\alpha^3\tau\alpha\), the resulting coefficient has squared modulus
\[
        \kappa_\eta B^{4j}/[(\eta\gamma)^a(\eta\sigma\gamma)^{j-a}].
\]
Average over all embeddings. No independence across embeddings is used. Taking the maximum over the physical flat torus gives \(E_B(U)\ge(\operatorname{GM}\kappa_\eta)(B/\operatorname{GM}\alpha)^{4j}\). Combining this with the coefficient ideal bound proves
\[
       \lambda E_B(U)\ge (B/g)^{4j}V_j^{-2}(ND_a)^{-2/n}.
\]
Strictness gives (1).

## Growth with the number of degrees

For \(j\le s^2\) the factorial in (1) gives \(\log V_j/(2j)\le2\log(4j)\le4\log(2s)\). For \(s\ge2\) and \(j>s^2\), the function \(\log(4x+1)/\sqrt x\) decreases on \(x\ge4\). The second choice in (1) is therefore at most \(3\log(4s^2+1)\le6\log(2s+1)\) after division by \(2j\). The case \(s=1\) has \(V_j=1\). This proves the uniform necessary bound \(B/g<e^{h_n(j)}(2s+1)^6\). If \(\log(d+2)=o(\sqrt n)\) then \(h_n(j)=o(1)\) uniformly in \(j\le d\) and the explicit degree hypothesis eventually holds. At fixed \(s\) the extra term in (1) even vanishes when the active degree \(j\) tends to infinity. A high degree somewhere in the ambient bank need not occur on its first term.

The finite-place steps use integral values on all scalar multiples in \(I\). A lattice of forms known to take integral values only on a bounded ball, or an evaluation bound certified solely on arithmetic input points, has different hypotheses. The bound concerns the specified certificate and supplies no lower bound on algorithms for unrestricted SVP.

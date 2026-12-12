# All-depth limits of a signed squared-prefix response

Use the signed prefix operators from [failed signed fits](FAILED_SIGNED_PREFIX_RESPONSE.md). On a fixed physical chart let
\[
 C_x=(1-\Delta_x^2)\,\phi(x)\phi(x)^{\mathsf T},\qquad
 C_\eta=\sum_{x\succeq\eta} C_x,\qquad
 E=-\sum_x C_x,\qquad
 Q_r(M)=\sum_{|\eta|=r} C_\eta M C_\eta.
\]
Here \(\phi=v/\sqrt e\) with \(v\) any fixed fitted output vector and \(e>0\) the fixed grade. The signed test is positive inertia of \(Q_r(M)-E\) for \(M=(E+\varepsilon I)^{-1}\). The analysis applies to the same operators, with no change to the contraction or the guard. Direct Schur elimination on a passive electrical tree is a separate response. [Passive response model](ELECTRICAL_RESPONSE_CUBE_LIMITS.md)

## Whole-cube leaf leverage

Take \(N=2^s\) physical sign paths with raw mismatch \(\Delta_x=\sum_i b_i\epsilon_i-\delta\). Each coordinate of \(\phi\) has Boolean degree at most \(d\). This includes a fixed physical polynomial enriched nuisance fit after restricting its physical digits and raw powers to the cube. Write \(D_0=\sum_{j=0}^d\binom{s}{j}\), \(S=\sum b_i^2\), \(m=\max b_i^2\) and
\[
                   \lambda_d=\frac{(S-2dm)^2}{4S(d+1)}
\]
when \(S>2dm\). Suppose \(\lambda_d>1\). For \(F=u^{\mathsf T}\phi\), the raw quadratic bound gives
\[
 u^{\mathsf T}Eu\ge N(\lambda_d-1)\,\mathbb E|F|^2 .
\]
The pointwise estimate \(|F(x)|^2\le D_0\mathbb E|F|^2\) follows by Cauchy–Schwarz applied to its Walsh coefficients. Thus \(\ker E\) consists exactly of directions that vanish on the *entire* cube. Every \(C_x\) kills this kernel. Work on its orthogonal complement and whiten by \(E^{-1/2}\). The absolute operator norm of every whitened leaf is bounded by
\[
                  a=\frac{D_0\max_x|1-\Delta_x^2|}{N(\lambda_d-1)}.        \tag{1}
\]
For an exact genuine hit \(\Delta_x=0\), the sharper denominator in (1) applies with numerator \(D_0\). These claims are uniform over the fitted coefficients. [Raw uncertainty estimate](SIGNED_RAW_CUBE_UNCERTAINTY.md)

## Every sufficiently deep test can fail

Let \(A_x=E^{-1/2}C_xE^{-1/2}\), \(A_\eta=\sum_{x\succeq\eta}A_x\), and \(W_\eta=\sum_{x\succeq\eta}|A_x|\). Then \(-W_\eta\preceq A_\eta\preceq W_\eta\). Factoring \(A_\eta=W_\eta^{1/2}T_\eta W_\eta^{1/2}\) with a symmetric contraction \(T_\eta\), including on a singular \(W_\eta\), shows
\[
                   A_\eta^2\preceq \|W_\eta\|_{\mathrm{op}} W_\eta .
\]
At a depth with \(r\) switched signs exposed, \(\|W_\eta\|\le a 2^{s-r}\), since the remaining signs run freely. Also
\[
                    \sum_\eta W_\eta=I+2P,\qquad P=\sum_{C_x\succeq0}A_x.
\]
The zero leaves contribute nothing. If there are \(h\) genuine cube paths then \(\|P\|\le h a\). Hence the root response obeys
\[
                       Q_r(E^{-1})\preceq a2^{s-r}(1+2ha)\,E.           \tag{2}
\]
This expression uses the inverse on the nonzero range, or the pseudoinverse before the restriction. Regularization \(\varepsilon\ge0\) only decreases each congruence \(C_\eta M C_\eta\) there. On the common kernel every such congruence is zero.

In the scalar special case the same estimate works for every even prefix power \(k\ge2\). After normalizing the failed root to \(-1\), the absolute block sum is at most \(1+2ha\) and each block magnitude is at most \(a2^{s-r}\). The sum of the \(k\)-th powers is thus at most \((a2^{s-r})^{k-1}(1+2ha)\). At shallow depths at which every prefix is nonpositive, their \(k\)-th powers sum to at most the root's \(k\)-th power by superadditivity on nonnegative numbers.

There is also an all-depth regime with explicit constants. Suppose the switch magnitudes obey \(L\le |b_i|\le2L\), \(h\le2\), \(d\le s/32\), and \(sL^2\ge64(d+1)\). Assume the tested carry is occupied, so \(|\delta|\le\sum_i|b_i|\). Set
\[
                r_0=\left\lceil\log_2(4096s(d+1)D_0)\right\rceil
\]
and assume \(r_0\le s/2\). The whole-cube bound gives \(\lambda_d-1\ge sL^2/(32(d+1))\), while every \(|1-\Delta_x^2|\le17s^2L^2\). Thus \(a\le544s(d+1)D_0/2^s\), and for \(r\ge r_0\) the coefficient in (2) is strictly below one. For \(r<r_0\), each pinned cube retains at least \(s/2\) signs. Its quadratic estimate still has \(\lambda_d>1\), using the same bounds on \(d,L\). The pin merely changes the center. Each \(C_\eta\preceq0\), so their negatives are bounded by \(E\) and the signed prefix response lemma gives \(Q_r\preceq E\). This proves failure at **every** depth, for every ordering of the switch sites and every fixed degree-\(d\) fit. The conditions include \(d=\operatorname{polylog}s\) on large comparable bands.

For genuine first-shell disjoint switches with total squared switch energy at most \(\mu\), there can be at most two genuine cube paths. Two nonantipodal hits would have a nonzero native half-difference supported on a proper subset of the switches, of cost below \(\mu\). If some nonzero signs are fixed outside the switches and the switch energy is strictly below \(\mu\), a single genuine path is possible and two are impossible.

These hypotheses occur on actual pinned native charts without assuming an equidistribution theorem for the primitive roots. For any original minimum with \(s'\) nonzero sites whose magnitudes are less than \(p\), use a uniformly random nonzero original scale \(t\). Each scale-one raw edge residual \(\operatorname{center}_p(t\omega^i f_i)\) is individually uniform on the nonzero residues. An expected half of the sites have residual magnitude at least \(p/4\), so with constant probability at least \(s'/4\) do. Retain their signs as switches and freeze all other physical digits. At rounded scale one flipping these signs keeps every rounded tick and energy state, while it negates the corresponding residual. The actual minimizing path guarantees that the named raw target is present. The retained weights are comparable, with \(L=p/4\). This is a family of attained occupied slices when actual minima have growing support. It does not supply the unknown support to an algorithm or imply failure on other unpinned chart paths.

## Low overlap of the nonnegative response source

The same cube limits the normalized leaf weights \(\operatorname{tr}(M C_x M C_x)\). Let \(M\succeq0\) be any choice with nonzero source and put \(T=\operatorname{tr}(ME)>0\). Apply the whole-cube lower and pointwise bounds to the rows of \(M^{1/2}\phi\). For any genuine leaf,
\[
               \operatorname{tr}(M C_x M C_x)
                  \le \left(\frac{D_0 T}{N(\lambda_d-1)}\right)^2 .
\]
Since \(C_x\) has rank at most one, \(\operatorname{tr}(M C_x M C_x)=\operatorname{tr}(M C_x)^2\). The sum of its unsigned squared weights is at least \(T^2/N\) by Cauchy–Schwarz and \(\sum_x\operatorname{tr}(M C_x)=-T\). Therefore its genuine mass after normalization is bounded above by
\[
                          \frac{h D_0^2}{N(\lambda_d-1)^2}.
\]
It is exponentially small on the same diffuse comparable bands. This is an overlap bound for the actual fallback law, independent of regularization.

## Higher signed spectral responses retain the same obstruction

At a fixed depth \(r\), the exact matrix \(C_\eta\) is a polynomial in the \(r\) prefix signs of degree at most \(2d+2\). Indeed, each scalar entry of \(C_x\) has that degree on the full cube. Summing the uniform suffix of fixed length kills the monomials containing any suffix bit and leaves the others multiplied by \(2^{s-r}\).

Fix any positive semidefinite matrix \(M\), and write \(A_\eta=M^{1/2}C_\eta M^{1/2}\). For any real polynomial \(q\) of degree at most \(k\), the contracted signed spectral charge has the identity
\[
 \sum_\eta\operatorname{tr}\bigl(A_\eta q(A_\eta)^2\bigr)
  =\sum_x (1-\Delta_x^2)
       \bigl\|q(A_{\eta(x)})M^{1/2}\phi(x)\bigr\|^2.                  \tag{3}
\]
Here \(\eta(x)\) is the prefix of that actual physical word. The new vector on the right has Boolean degree at most \(d+k(2d+2)\) on the whole cube. Thus the raw uncertainty inequality makes (3) nonpositive whenever \(\lambda_{d+k(2d+2)}>1\). This holds for every depth and every regularization, including a polynomial \(q\) fitted to all the measured moments. Applying the same proof to a fixed angle \(u\) in place of the trace shows that the stronger matrix \(\sum_\eta q(A_\eta)A_\eta q(A_\eta)\) is negative semidefinite. Replacing \(q(A_\eta)\) by a matrix polynomial in the prefix signs gives the same conclusion for its congruence on \(A_\eta\), at the corresponding degree budget. This covers all polylogarithmic spectral degrees on sufficiently large comparable bands, even though a full-depth genuine leaf and some shallower literal prefixes have positive local charge.

## Exact occupied comparison

Use \(n=8,p=113,\omega=35,e=5\), the actual scale-one chart with signs at \((1,3,5,6,7)\), and raw target 113. There are 32 physical paths, one genuine. The original minimum is five by an independent enumeration through five. Test the unmodified physical features, the affine features, and the physical vector \(v=f\) optimized in every coordinate by the entire nuisance span \(\Delta\{1,f_i\}\). The fitted choice is verified by its exact weighted normal equations with a positive definite nuisance Gram.

At depths one through five the optimized fit gives the respective exact Loewner upper bounds
\[
                  Q_r\preceq (0.995,\ 0.785,\ 0.624,\ 0.543,\ 0.519)_r E.
\]
Each displayed coefficient is rational with denominator 1000. Both unmodified feature sets fail as well, with nonpositive response at every depth. For all three choices \(E\succ2I\), so the failed-response ellipsoid contains every original cube vertex with the indicated physical or affine readings. The normalized optimization fallback gives genuine mass below \(6.785\cdot10^{-9}\). On the same optimized fit the exact signed Hankel moment tests through polynomial degree four also fail at every depth.

There is nevertheless a literal prefix with positive \(C_\eta\) at depth three for the optimized fit, before full depth. The unmodified marks first give one at depth four. Thus the failed multiplication-and-sum certificate does not prove positivity absent from all prefixes. An algorithm that can acquire such a prefix by an independent direct search or another summary may still succeed. The replay certifies all matrix inequalities by exact rational congruence and includes the original lower-shell check. [Replay](../code/experiments/signed_prefix_cube_limits.py)

The occupied chart can be read by [input-selected extremal deviations](RAW_TARGET_DEFICIT_ESCAPE.md). [Quotient support cuts](SIGN_CUBE_QUOTIENT_RANK.md) explain when stacked moments give only the known raw row and show a separate way to acquire new rows.

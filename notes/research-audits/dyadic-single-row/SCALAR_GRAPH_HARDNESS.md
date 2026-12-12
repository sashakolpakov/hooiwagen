# Conditional hardness of the scalar graph at polynomial numerical modulus

Under the [block-floor prime-supply hypothesis](../lee-local-density/BLOCK_FLOOR_FIRST_MINIMUM.md), Independent Set has a one-sided randomized polynomial-time many-one reduction to ordinary Euclidean first-minimum decision on the single two-track graph
\[
       (x,y)\in R^2,\qquad y=Hx\pmod{QR},\qquad
       Q=2^t\le n^{O_\epsilon(1)},\qquad H=1\pmod{2R}.
\]
Thus the modulus here has only $O_\epsilon(\log n)$ bits. The ring degree is dyadic and the norm is the sum of the two coefficient squared norms. The sufficient Chowla conjecture enters only in generating the source of the reduction uniformly. The graph normalization below is deterministic. A bounded-error quantum quasipolynomial solver even on these worst-case scalar graphs would, under the prime hypothesis, put NP in bounded-error quantum quasipolynomial time. This claim concerns worst-case exact SVP; it gives no average-case or secret-key recovery claim.

The [two-generator reduction](../lee-local-density/FREE_CANONICAL_BLOCK_FLOOR.md) already has a polynomial numerical cutoff and generators, but its first triangular tilt can give a nonconstant determinant in the field. The following modification allows normalization at the same ring rank. Use the same $I,u$, the determinant-one explicit basis $P$ for the sheared $I\oplus I^{-1}$, and the same $a,h=d+a,E,F,W,s,b_*$ as there. All coefficients of $P$ and $P^{-1}$ and all their embedding operator norms are polynomial in $n$. The fractional-tag gap $a\|y\|^2>h+1$ holds at the stated asymptotic parameters.

## A score with determinant one at every place

For the real coefficient norm $Q_0=\|x\|^2+a\|y\|^2$, use its induced operator norm. Put $L=1+|\mathcal E|+\|F\|_1$ and $C_0=10(1+a)L$. Define three square-zero matrices over the cyclotomic field,
\[
 B_1=E\begin{pmatrix}1&1\\-1&-1\end{pmatrix},\quad
 B_2=\begin{pmatrix}0&-E-F/2\\0&0\end{pmatrix},\quad
 B_3=\begin{pmatrix}0&0\\E&0\end{pmatrix}.
\]
Each has norm at most $C_0$ in this metric, by the coefficient convolution bound. Choose $\theta=[4096C_0^2(h+1)]^{-1}$ and $N=\prod_{i=1}^3(1+\theta B_i)$, which has field determinant one. The sum of the three matrices has first row $(E,-F/2)$ and second row $(0,-E)$. Therefore the linear term of $Q_0(Nz)$ at $z=(x,y)$ is $\theta[D_1(x,y)-2a\langle y,Ey\rangle]$. For a root tag the added term vanishes: $E$ has only nonzero lags strictly less than $n$.

For all $z$, the norm of the difference between $N$ and $1+\theta\sum B_i$ is at most $4\theta^2 C_0^2$, by direct expansion. Also $\|N-1\|\le4\theta C_0$. The absolute error of the squared-norm linearization is consequently at most $24\theta^2 C_0^2 Q_0(z)$. Let $w=\lceil 256(2a+1)(h+1)/\theta\rceil$, $b'=\lceil\sqrt{aw^2}\rceil/w$. Replacing the second-lane weight $a$ after applying $N$ by $b'^2$ adds at most
\[
       [\theta/(256(h+1))](1+4\theta C_0)^2 Q_0(z)/a .
\]
On the root-tag floor the total absolute error from $h+\theta D_1$ is less than $\theta/16$. When $Q_0(z)\ge h+1$, the new energy is at least $(1-4\theta C_0)^2(h+1)>h+3/4$. This estimate holds on all fractional tags as well. Set the unnormalized decision boundary $T_0=h-\theta(Ws+b_*)+\theta/2$. On a successful YES draw there is a witness of squared energy at most $T_0-\theta/4$. On a NO draw every nonzero word has energy at least $T_0+\theta/4$. As in the primary reduction, a rejected draw maps to a fixed NO graph, e.g. $Q=2,H=1$ with cutoff one.

## Keeping the numerical modulus polynomial

On free coordinates the determinant-one target is
\[
      A=\operatorname{diag}(1/\sqrt{b'},\sqrt{b'})\,N P .
\]
Its ordinary squared norm is the preceding energy divided by $b'$. Its entries are in the real coefficient algebra and can be computed to polynomial precision. Both $\|A\|$ and $\|A^{-1}\|$ are polynomial in $n$. A constant-length elementary factorization exists with polynomial *numerical* bounds on the factors. To see this explicitly, write $U(z),L(z)$ for the usual upper and lower shears and $J=U(1)L(-1)U(1)$. The diagonal $\operatorname{diag}(z,z^{-1})=U(z)L(-1/z)U(z)J^{-1}$. In $P$, the odd-check matrix is $U(-p)J U(-e/p)$ for the selected idempotent $e$. The other factors are $U(u)$ and $\operatorname{diag}(1-X^{Q_{\rm block}},(1-X^{Q_{\rm block}})^{-1})$, with the latter inverse explicitly a sum of signed monomials divided by two. The factor $1+\theta B_1$ is $L(-1)U(\theta E)L(1)$, and the other two score factors are elementary shears. All of these factors and the single real scalar square root have the claimed bounds. Here $Q_{\rm block}$ is the old parity period, distinct from the final graph modulus.

Apply the determinant-one rounding step of the [general single-row reduction](REDUCTION.md#approximating-a-determinant-one-matrix-by-a-single-dyadic-check), with two tracks and without a new coordinate. Factor $L(-1)A$, merging adjacent shears of the same kind and padding by an initial $U(0)$ if necessary. At a common grid size $2^{-k}$ force odd numerator coefficient sum in every shear. A certified approximation of the scalar square root to one quarter of a grid unit suffices; the error per coefficient remains at most three grid units. Multiply on the left by $L(1)$. The result $\widehat A$ still has determinant one. Choose $k$ large enough that $\|(\widehat A-A)A^{-1}\|<\theta/[100(h+1)]$. The telescoping product bound, the polynomial sizes above, and the constant number $m_0$ of factors give $k=O_\epsilon(\log n)$. This relative bound preserves the decision test for all vectors: for YES use energy at most $T_0-\theta/4$, while for NO the lower multiplicative bound at $T_0+\theta/4$ already exceeds $T_0$. Here $0<T_0\le h+1$.

Let $D=2^{km_0}$. The integral basis $D\widehat A$ has determinant $Q=D^2$. By the alternating upper/lower calculation its first row has a unit entry modulo $Q$ and its two rows agree modulo $2R$. Solving the pivot yields the scalar graph in the theorem, with the same column lattice by the index identity. The integer cutoff is $\lfloor QT_0/b'\rfloor$. Both $H$ with centered coefficients and the cutoff have polynomial numerical size. The reduction does not promise a short vector below $\sqrt Q$.

At degree 128 two fixtures independently generate the scalar graphs at $Q=2^{1152}$, verify $H=1\bmod 2R$, and certify the complete shortest orbits by exact norm comparison. The deliberately conservative finite precision is separate from the polynomial-in-degree family estimate. The fixture has no edge lags and checks the determinant-one graph approximation; the signed edge-score proof above supplies the general case. [Executable graph replay](../../../code/research-audits/lee-local-density/free-rank-two/check_dyadic_graph.gp)

## Matching the modulus to the degree

For every fixed positive integer $k_0$, the conditional polynomial-time hardness result already holds on instances with **degree $N=Q^{k_0}$ exactly**. In the construction choose grid precision at least $\lceil\log_2 n\rceil$, so $Q\ge n$ and remains polynomial in $n$. Both are powers of two. Set $N=Q^{k_0}$ and extend the graph from $R_n$ to $R_N$ by substituting $X^{N/n}$ into the multiplier. In the coefficient basis each residue class of positions modulo $N/n$ carries an independent copy of the entire two-track congruence, with energies adding. The new lattice has exactly the old minimum; any shortest nonzero word has exactly one occupied copy, which decodes by restriction. The decision threshold is unchanged and $H=1\bmod 2R_N$ persists. Writing the longer instance still costs polynomial time at fixed $k_0$.

There is a separate quasipolynomial-time reduction for every fixed real $0<\alpha<1$ (one can choose any fixed rational below it). For a fixed integer $v\ge1/\alpha$, set $N=2^{(\log_2 Q)^v}$ and apply the same extension. Then $Q\le2^{(\log_2 N)^\alpha}$, the written instance size is quasipolynomial in the original graph size, and a quantum quasipolynomial optimizer in this regime would again place NP in bounded-error quantum quasipolynomial time under the prime hypothesis. This last padding gives a quasipolynomial-time complexity implication, rather than polynomial-time NP-hardness. At the smaller bound $Q\le (\log N)^c$ for fixed $c$, direct coefficient enumeration is already quasipolynomial: the graph contains $(0,Q)$, and there are at most $(4N+1)^{Q^2}$ signed coefficient words through that squared cutoff. The padding result leaves this positive range intact.

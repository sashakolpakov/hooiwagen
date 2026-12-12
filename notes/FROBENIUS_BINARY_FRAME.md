# Recovering two hidden orthogonal cyclotomic coordinate lines

Let $n\ge2$ be dyadic, $K=\mathbb Q(\zeta_{2n})$, $R=\mathcal O_K$, and $q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n$. The input gives an integral basis of a full module lattice, its positive definite rational Gram matrix, and its isometric scalar action by $\zeta_{2n}$. Its rational span $V$ has dimension two over $K$. Rational linear algebra gives a $K$-basis and the totally positive Hermitian form $H$ with $q(v)=\operatorname{Tr} H(v,v)/n$. We use the convention $H(v,v)=v^*Gv$ in a field basis. All lengths below refer to the normalized trace of the specified Hermitian form.

**Frame theorem.** Fix a rational $\gamma>1$. Suppose the input module $M$ contains $E=Re_1\oplus Re_2$ where $H(e_i,e_j)=\delta_{ij}$. Write $T=[M:E]$. If
\[
                  \gamma\sqrt2\,T^{4/n}<\sqrt3,                 \tag{1}
\]
one can recover $E$ and the two signed scalar orbits of its unit vectors in bounded-error quantum time $n^{O_\gamma(\log n)}\operatorname{poly}(S)$, where $S$ is the written input length. Neither the lines, $T$, an $R$-basis, nor a shortest vector need be supplied. For example $T\le2^{n/16}$ suffices with $\gamma=101/100$. A hidden positive rational overall scale can also be recovered.

## A specified residue of the frame tensor

Use the automorphism $\sigma(\zeta)=\zeta^3$; it obeys $\sigma(a)\equiv a^3\pmod{3R}$ for all $a\in R$. Write $\sigma V$ for the scalar-twisted space, so $v\mapsto\sigma v$ is semilinear; use the conjugate twisted form to metrize $\overline{\sigma V}$. Form the full rank-eight $R$-lattice
\[
        W=\operatorname{Sym}^3_R M\otimes_R\overline{\sigma M}
         \ \subseteq\ \operatorname{Sym}^3_K V\otimes_K\overline{\sigma V}.
\]
Here the symmetric power is the coinvariant quotient, written with the usual commutative monomials. Give it the quotient Hilbert metric, equivalently the metric obtained by sending a monomial tensor to the average of its six permutations in the ordinary tensor cube. Use the tensor product Hermitian form on $W$. Projectivity over the Dedekind ring, or localization at each prime, identifies the indicated lattices with their images in the rational tensor spaces.

In $V\otimes_K\bar V$, the inverse metric tensor $Q$ has matrix $G^{-1}$. On a promised input,
\[
 Q=e_1\otimes\bar e_1+e_2\otimes\bar e_2\in M\otimes_R\bar M.
\]
This identity holds in every field basis since the orthonormal columns of a change of basis $P$ satisfy $PP^*=G^{-1}$. Test the inclusion. On reduction modulo three there is an additive $\sigma$-semilinear map
\[
 \Phi:M\otimes_R\bar M\longrightarrow W/3W,\qquad
             u\otimes\bar v\longmapsto u^3\otimes\overline{\sigma v}.
\]
Cubing is additive in the symmetric quotient modulo three. The scalar-balancing relation holds because the first factor takes $a$ to $a^3$ and the second takes it to $\sigma(a)$. This proof applies at primes above three even if a field chart has nonintegral coefficients. To compute the class, write $Q$ as an integer combination of products of ordinary integral basis vectors by HNF and apply the displayed map. Its result is independent of that decomposition. In particular the residue of the unknown tensor
\[
             F=e_1^3\otimes\overline{\sigma e_1}
                        +e_2^3\otimes\overline{\sigma e_2}
\]
is $\Phi(Q)$. Its squared length is two at each embedding.

## Radius and extraction of the two lines

Set $C=\operatorname{Ann}_R(M/E)$. Locally its exponent is the largest elementary-divisor exponent of the finite module, bounded by the sum of the exponents. Hence $NC\le T$. Since $M\subseteq C^{-1}E$, we have
\[
      W\subseteq J W_E,\qquad
      J=C^{-3}(\overline{\sigma C})^{-1},\qquad
      W_E=\operatorname{Sym}^3 E\otimes\overline{\sigma E}.
\]
In the hidden frame, $W_E$ is an orthogonal sum of eight copies of $R$. The four cubic monomials in two variables have squared weights $1,1/3,1/3,1$, by counting distinct permutations; each occurs twice in $W_E$. In particular there is no monomial on three distinct variables. A coefficient ideal $J$ has minimum normalized subdeterminant $N(J)^{1/n}$: the first canonical filtration subspace is stable under the scalar isometry and that action is rationally irreducible. An orthogonal direct sum inherits the least of its summands' lower bounds by intersecting a sublattice with one summand and projecting to the others, then multiplying covolumes. Here the projected subgroups are discrete since they lie in the other summands. Passing to a sublattice preserves such a lower bound. It follows that
\[
      \operatorname{nd}_{\min}(3W)\ge
          \frac{3}{\sqrt3}\,(NC)^{-4/n}\ge\sqrt3\,T^{-4/n}.
\]
Take any lift $f_0$ of $\Phi(Q)$, use list decoding on $3W$ centered at $-f_0$, and add $f_0$ to each result. Under (1) the guaranteed radius includes $F$. The output count is bounded in terms of $\gamma$ even on a false frame trial. All these forms and centers are rational in an ordinary lattice basis; clearing the Gram denominator scales both the length and the radius consistently. [Galactic Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414-L422)

For each candidate tensor take its image as a linear map $(\overline{\sigma V})^*\to\operatorname{Sym}^3 V$. Require image dimension two. For the true tensor the image is $P=\langle e_1^3,e_2^3\rangle$. A line $Kv$ has $v^3\in P$ exactly when it is $Ke_1$ or $Ke_2$, since both mixed coefficients of $(s e_1+t e_2)^3$ vanish just when $st=0$. In the input basis find all such lines by evaluating two annihilators of $P$ on $(b_1+t b_2)^3$, taking the polynomial gcd and its linear factors over $K$, and separately testing $b_2$. The Veronese curve spans the cubic space in characteristic zero, so some tested cubic is nonzero and every trial returns at most three lines.

Saturate $M$ on each line. In a field coordinate this gives a fractional $R$-ideal $I$ and a weight $\alpha>0$. Solve $x\bar x=1/\alpha$ by the unary prescribed-value algorithm. Its input cofactor ideal is $\mathfrak d=(1/\alpha)/N_{K/K^+}(I)$ and its norm $X=N_{K^+/\mathbb Q}\mathfrak d$. Skip nonintegral cofactors and those with $X^{2/n}>6/5$. On a true line $X=[M\cap Ke_i:Re_i]\le T$; (1) gives $T^{2/n}<(3/2)^{1/4}<6/5$. Every such norm-one vector in a true line is a rotation of $e_i$: the denominator of its coordinate with respect to $e_i$ has norm at most $T$, and (1) implies $T<2^{n/4}$. The denominator gap at energy one forces integrality, and an integral element with absolute square one is a root of unity. More generally any word of squared length one in $M$ is an axis of $E$ by the vector version of the denominator gap; the cyclic subgroup it generates in $M/E$ has order at most $T$. Test the resulting pairs for orthonormality, membership in $M$, and (1) using the measured index. This recovers exactly the two signed axes and their rotations. [Unary dyadic norm completion](DYADIC_NORM_COMPLETION.md) · [Denominator energy theorem](SHARP_DENOMINATOR_ENERGY_GAP.md)

To recover an unknown rational scale $c>0$, use the determinant line $\bigwedge_K^2 V$ with its induced Hermitian form. Compute the fractional ideal $\nu\subset K^+$ of determinant Hermitian values in the sense of ideal norm: in any chart where $\bigwedge_R^2 M$ is an ideal $I$ and the determinant form has weight $\beta$, put $\nu=\beta N_{K/K^+}(I)$. In a true frame with input form $cH$ one instead has $\nu=c^2N_{K/K^+}(I')$, $I'\supset R$, $[I':R]=T$, using $e_1\wedge e_2$ as coordinate unit. Thus $g=(N_{K^+/\mathbb Q}\nu)^{2/n}=c^2/T^{2/n}$, and $c^2\in\nu$. For the positive generator $g_0$ of $\nu\cap\mathbb Q$, $g\le g_0$ and $c^2/g_0$ is a positive integer strictly below two by (1). Hence $g_0=c^2$. Take the rational square root, reject a nonsquare, and apply the frame procedure to the rescaled form. On any branch a claimed orthonormal pair can be checked in the actual input form at the recovered scale.

## Two indices and exact SVP on the original module

Suppose the input is instead $L$, commensurable with such an unknown $E$, $A=L\cap E$, $H_0=[E:A]\le D$, and $N=[L:A]$. Put $\mathfrak t=\operatorname{Ann}_R(E/A)$, so $N\mathfrak t\le H_0$. Enumerate integral ideals $\mathfrak t$ up to norm $D$. For a true guess, $M=\mathfrak t^{-1}L\supseteq E$ since $\mathfrak t E\subseteq L$, and
\[
              [M:E]=(N\mathfrak t)^2N/H_0\le DN.
\]
The exponent two is the ring rank of $L$. Therefore (1) with $DN$ suffices. On all accepted frames compute both actual indices by integer linear algebra. If $\binom nk>H_0$, colliding two weight-$k$ words on even a single coordinate track gives a nonzero $A$-word of squared length at most $2k$. If $8k\log_2 N<n$, the denominator theorem puts every $L$-word through that cap in $E$. Enumerate integral vectors of $2n$ ordinary coordinates through squared norm $2k$, test membership in $A$, and return the complete shortest shell in original coordinates. A valid frame passing these two integer tests suffices for correctness on any trial.

There are $O(D^2)$ ideals to try, by the dyadic bound $\zeta_K(2)=O(1)$. Trial-dividing rational primes up to $D$, factoring the cyclotomic polynomial over each finite field in time polynomial in its characteristic, and multiplying prime ideals in order costs $\operatorname{poly}(n,D)$. The tensor ranks are fixed; their ordinary lattice generators, contractions, HNF computations and Hermitian forms have polynomial written size. For example ordinary product bases for $W$ can use at most $(2n)^4$ columns before HNF. The unary solver discards false cofactor guesses before running, and its fixed-ratio bound controls the other branches. The total bounded-error time is $D^{O(1)}n^{O_\gamma(\log n+k)}\operatorname{poly}(S)$, using amplification over the attempts if necessary. If $D=\exp(O(\log^2 n))$, $2\le k=O(\log n)$ and $8k\log_2 N<n$, then $DN\le 2^{n/16+o(n)}$. Condition (1) holds for $\gamma=101/100$ and sufficiently large $n$, so these promises give quasipolynomial time. A smaller verified numerator cap can be used directly when the two displayed radius tests hold. [Small-ideal enumeration in the hidden-window theorem](../manuscripts/dyadic-decoding/hidden-window.tex)

For an example with nontrivial coupling, in degree 64 take $M=Re_1+R(e_1+e_2)/(1-\zeta_{128})$ with orthonormal $e_i$. It contains $E$ at index two. In the input field basis $b_1=e_1$, $b_2=(e_1+e_2)/\pi$ one has $e_2=\pi b_2-b_1$, $\pi=1-\zeta_{128}$. The mixed terms of $(\pi b_2-b_1)^3$ vanish modulo three and $\pi^3\equiv\sigma\pi\bmod3R$, verifying the prescribed tensor residue explicitly. The fractional generator involves both tracks. An arbitrary integral change of basis of $M$ preserves the inputs needed by the procedure.

The earlier hidden-window corollary recovers a unary chart when both commensurability indices are quasipolynomial and its coefficient weight has bounded condition number. The unary signed-ideal reduction recovers a scalar of prescribed absolute square. Here the inverse Hermitian tensor and the binary cubic pencil recover two independent lines in a coupled module. In larger ring rank the norm of the corresponding frame tensor is $\sqrt r$ and three distinct cubic variables introduce a squared weight $1/6$; this radius calculation is specific to rank two. [Earlier unary chart](../manuscripts/dyadic-decoding/hidden-window.tex) · [Unary prescribed norm](DYADIC_NORM_COMPLETION.md)

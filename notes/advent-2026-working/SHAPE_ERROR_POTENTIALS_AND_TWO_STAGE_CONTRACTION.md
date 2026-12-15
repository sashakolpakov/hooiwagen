# Shape error potentials and the two-stage contraction

**Alexander Kolpakov — Advent 2026**

A bound for a family of integral forms can lose accuracy as the shape of the form grows. We measure the loss by \(A f(\nu)\), where \(A\) is common to the family and \(f\) depends on the column lengths of the partition \(\nu\). This chapter proves that one round of improvement replaces \(A\) by \((1-1/(4\tau))A\). The first stage treats long rectangles. The second uses their improved bounds to treat all shapes, in decreasing order of width.

The argument concerns real inequalities and finite lists of partitions. The next chapter applies it to logarithms of bounds for computed integral forms. The target polygon used by that algorithm comes from a chain it has already constructed. All logarithms below are natural.

## 1. Shapes, the potential, and dominance

Fix a native rank \(\delta\ge2\). Write
\[
 t_g=g(\delta-g)\quad(0\le g\le\delta),\qquad
 \tau=\max_g t_g=\lfloor\delta^2/4\rfloor,\qquad
 \delta_0=\lfloor\delta/2\rfloor .
\]
A shape is a partition \(\nu=(\nu_1,\ldots,\nu_\delta)\), padded with zeros. Write \(\omega_g\) for the column with \(g\) ones followed by \(\delta-g\) zeros, including \(\omega_0=0\). With \(\nu_{\delta+1}=0\),
\[
 \nu=\sum_{g=1}^{\delta}a_g\omega_g,\qquad
 a_g=\nu_g-\nu_{g+1}\ge0,\qquad
 \ell=\sum_g a_g=\nu_1 .
\]
There are \(a_g\) columns of length \(g\) and \(\ell\) columns altogether. Removing the columns of full length gives the *determinant-free shape*
\(\nu^\circ=\nu-a_\delta\omega_\delta\), of width \(\nu_1-\nu_\delta\).

Given a function \(u\) on \(\{0,\ldots,\delta\}\) with \(u(0)=0\), extend it linearly by
\(u(x)=\sum_{g=1}^\delta(x_g-x_{g+1})u(g)\), where \(x_{\delta+1}=0\).
The extension of \(t_g\) is our potential
\[
 f(\nu)=\sum_g a_g t_g . \tag{1}
\]
Since \(t_\delta=0\), we have \(f(\nu)=f(\nu^\circ)\). On a determinant-free shape of width \(\ell\),
\[
                    (\delta-1)\ell\le f(\nu)\le\tau\ell. \tag{2}
\]

Write \(x\preceq x'\) when every initial coordinate sum of \(x\) is at most the corresponding sum of \(x'\), with equality for the full sum.

**Lemma 1 (potential loss).** If \(u\) is concave on the integer interval and \(x\preceq x'\), then \(u(x)\le u(x')\). In particular, for determinant-free \(\nu\) of width \(\ell\) and \(\lambda\preceq2\nu\),
\[
                         f(\lambda)\le2f(\nu). \tag{3}
\]
If \(\lambda^\circ\) has at most \(\ell\) columns, then
\[
                   f(\lambda)\le2\left(1-\frac1{2\tau}\right)f(\nu). \tag{4}
\]

**Proof.** The partial sums \(d_g=\sum_{a\le g}(x'_a-x_a)\) are nonnegative and \(d_\delta=0\). Summing by parts twice gives
\[
 u(x')-u(x)=\sum_{g<\delta}
       \bigl(2u(g)-u(g-1)-u(g+1)\bigr)d_g\ge0.
\]
For \(u(g)=t_g\) each coefficient is \(2\), so
\(2f(\nu)-f(\lambda)=2\sum_{g<\delta}d_g\), proving (3).
Here \(d_1=2\ell-\lambda_1\) and \(d_{\delta-1}=\lambda_\delta\), because \(\nu_\delta=0\) and the full sums agree. Thus the width of \(\lambda^\circ\) is \(2\ell-d_1-d_{\delta-1}\). If it is at most \(\ell\), then \(2\sum d_g\ge d_1+d_{\delta-1}\ge\ell\). This holds also for \(\delta=2\), when the two endpoint terms coincide. Now use \(\ell\ge f(\nu)/\tau\) from (2). \(\square\)

## 2. The rectangular replacement shapes

Fix \(0<g<\delta\) and \(m\ge1\). A label is a partition \(\alpha\) with at most \(\min(g,\delta-g)\) parts and width \(a=\alpha_1\le m\). Denote its column lengths by \(c_1\ge\cdots\ge c_a\ge1\), using empty sums for the empty label. Set
\[
 \begin{aligned}
 \lambda_-(\alpha)&=\sum_{k=1}^a\omega_{g-c_k},&
 \lambda_+(\alpha)&=\sum_{k=1}^a\omega_{g+c_k},\\
 \nu(\alpha)&=2(m-a)\omega_g+\lambda_-(\alpha)+\lambda_+(\alpha).
 \end{aligned}\tag{5}
\]
In row coordinates, padding \(\alpha\) with zeros, this is
\((2m-\alpha_g,\ldots,2m-\alpha_1,\alpha_1,\ldots,\alpha_{\delta-g})\).
For each \(k\), two columns of length \(g\) have been replaced by columns of lengths \(g-c_k\) and \(g+c_k\). Comparing partial sums and using the quadratic formula for \(t_g\) gives
\[
              \nu(\alpha)\preceq2m\omega_g,\qquad
              f(\nu(\alpha))=2m t_g-2\sum_k c_k^2. \tag{6}
\]
For any concave \(p\) with \(p(0)=0\), midpoint concavity gives
\[
                     p(\lambda_-+\lambda_+)\le2a p(g). \tag{7}
\]
Each of \(\lambda_-,\lambda_+\) has at most \(a\) columns. Only \(\lambda_+\) can have a determinant column, and \(\lambda_-\) can be zero.

For even \(m=2j\ge4\), let \(P_j\) be the nonempty labels in this box whose size \(e=|\alpha|=\sum_k c_k\) is even. Then
\[
                             a\le e\le\delta_0 a. \tag{8}
\]
The width bound defining \(P_j\) is \(2j\). Although \(\nu(\alpha)\) can have \(2m\) columns, (5) uses two shapes of width at most \(m\) and an earlier rectangle of width \(m-a\).

## 3. Error budgets and a finite choice of constants

Let \(N\) be dyadic and \(0<\eta\le1\) rational. Put
\[
 \begin{aligned}
 \Theta_0(N)&=17N\sqrt{\log(2N^2)},& \theta_0&=\log\Theta_0(N),\\
 c_\phi&=2\theta_0+12,& z(\ell)&=C_z\delta^2\log(1+\ell),\\
 c(\ell)&=4\theta_0+C_c\delta^2(1+\log\ell)&&(\ell\ge1).
 \end{aligned}\tag{9}
\]
Use the constant \(C_z\) from the square-root step. The constants chosen below may depend on \(C_z\) and the fixed constants in the improvement procedure. They are uniform in \(N,\delta,\eta\) and the bit length of the original metric.

Choose an integer \(C_c\ge8(C_z+2)\). For \(\ell\ge1\),
\[
 \begin{aligned}
 \tfrac12c(2\ell)+\tfrac12c_\phi+\theta_0+z(\ell)&\le c(\ell),\\
 \log4+\tfrac12\delta^2\log(1+\ell)&\le c(\ell).
 \end{aligned}\tag{10}
\]
For the first bound put \(u=1+\log\ell\ge1\) and cancel \(4\theta_0\). The required inequality becomes
\[
       \tfrac12 C_c\delta^2(u-\log2)\ge6+C_z\delta^2\log(1+\ell).
\]
Use \(u-\log2\ge u/4\), \(\log(1+\ell)\le u\), and \(\delta^2\ge4\). The second bound follows from \(\log4<2\le\delta^2/2\).

Set \(L_c=\log(2\delta N/\eta)\). Choose a fixed integer \(C_m\) such that
\[
                       C_m\ge8[8+C_c(4+\log(4C_m))]. \tag{11}
\]
Take \(m_c\) to be a power of two in
\([C_m\delta^2L_c/\eta,\,4C_m\delta^2L_c/\eta]\). Doubling \(C_m\) eventually ensures (11), which can be checked using a certified rational upper bound for the logarithm. From \(\theta_0\le8\log(2N)\), \(\log m_c\le\log(4C_m)+3L_c\), and \(L_c>1\), we obtain
\[
 c(m_c)\le\delta^2L_c[8+C_c(4+\log(4C_m))]\le\eta m_c/8,
 \qquad m_c\ge\delta^2. \tag{12}
\]
The exponent \(m_c\), used later to certify the polygon, grows only logarithmically with \(N\) at fixed \(\delta,\eta\).

Choose the remaining parameters by
\[
 \begin{aligned}
 L&=\log(2N)+\delta^2+\log(1/\eta),&
 e^{C_M L}&\le M\le4e^{C_M L},\\
 D&=16\tau M,& A_*&=\eta/(4\tau),
 \end{aligned}\tag{13}
\]
where \(M\) is a power of two. The preceding improvement theorem bounds its loss by
\[
                     0\le c_Q\le Q_0[L+\log\log D] \tag{14}
\]
for a fixed \(Q_0\). We choose \(C_M\) after \(C_m,Q_0\).

**Lemma 2 (choice of \(M\)).** Given any fixed multiplier \(C_*\), a single integer \(C_M\) ensures
\[
 \begin{aligned}
 \log M&\ge C_*[L+c_Q],& M&\ge m_c,\\
 \log D&\le2\log M,& M&\ge2^{\delta^2},\\
 c(D)+c_\phi+c_Q&\le(\log M)^2,& \eta M^{1/4}&\ge\delta^3(\log M)^4 .
 \end{aligned}\tag{15}
\]
We may also require
\[
 \log M\ge16(75+2C_c)L,\qquad
 \log M\ge16(c_Q+4),\qquad \log M\ge1024. \tag{16}
\]

**Proof.** Write \(u=\log M\). Since \(L\ge4\), for \(C_M\ge2\) we have
\[
 C_M L\le u\le(C_M+\tfrac12)L,\qquad
 \log(16\tau)\le\log(4L)\le L,\qquad
 \log D\le(C_M+2)L\le2u.
\]
Thus \(c_Q\le Q(C_M)L\), where \(Q(C)=Q_0[2+\tfrac14\log(C+2)]\). Using \(\theta_0\le8L\) and \(\delta^2\le L\) gives
\[
 c(D)+c_\phi+c_Q\le
   [13+C_c(C_M+\tfrac94)+\tfrac14 Q(C_M)]L^2 . \tag{17}
\]
Also \(\log m_c\le[3+\tfrac14\log(4C_m)]L\) since \(L_c\le L\). Double \(C_M\) until
\[
 \begin{aligned}
 C_M&\ge256,& C_M&\ge3+\tfrac14\log(4C_m),\\
 C_M&\ge C_*[1+Q(C_M)],& C_M&\ge16(75+2C_c),\\
 C_M&\ge16[1+Q(C_M)],&
 C_M^2&\ge13+C_c(C_M+\tfrac94)+\tfrac14 Q(C_M).
 \end{aligned}\tag{18}
\]
This terminates because \(Q(C)=O(\log C)\). For the last bound in (15), use \(\log(\delta^3/\eta)\le2L\le u/8\) and \(u^4\le e^{u/8}\) for \(u\ge1024\). The latter holds at \(1024\) and \(u/8-4\log u\) increases for \(u>32\). Multiplying proves \(\delta^3u^4/\eta\le e^{u/4}=M^{1/4}\). Finally \(u\ge L\ge\delta^2>\delta^2\log2\) gives \(M\ge2^{\delta^2}\). \(\square\)

In particular,
\[
               \log D=O\bigl(\log(2N)+\delta^2+\log(1/\eta)\bigr).
               \tag{19}
\]

## 4. Actual weight bounds and the master sum

Fix \(0<g<\delta\) and even \(M<m=2j\le D\). The quantitative flag-tensor construction gives positive weights \(w_\alpha\) for \(\alpha\in P_j\). Its estimates, valid for \(m\ge2^{\delta^2}\), are
\[
 \begin{aligned}
 \sum_{|\alpha|=e} w_\alpha&\le\exp(\delta^2 e)m^{-e/8}
       &&(2\le e\le m^{1/4}),\\
 \sum_{|\alpha|=e} w_\alpha&\le m^{2\delta^2}&&(e\ge2).
 \end{aligned}\tag{20}
\]
The construction supplies both the finite label set and the rational arithmetic for its weights.

**Lemma 3 (master weighted sum).** If \(A\ge A_*\) and \(M<m=2j\le D\), then
\[
 \sum_{\alpha\in P_j}w_\alpha
 \exp\bigl(2c(\alpha_1)+\tfrac12c_\phi-\tfrac{A}{4}\alpha_1\bigr)
                 \le\exp(-c_Q-2), \tag{21}
\]
and
\[
                         \tfrac A2 m>c(D)+c_Q+2. \tag{22}
\]

**Proof.** Set \(u=\log M\), \(e=|\alpha|\), and \(a=\alpha_1\). When \(2\le e\le m^{1/4}\), (8), (9), \(\theta_0\le8L\), and \(1+\log e\le e\) give
\(2c(a)+\tfrac12c_\phi\le(74+2C_c)Le\).
Dropping \(-Aa/4\), sum first over the labels of size \(e\). By (20) and (16) their contribution is at most
\[
              \exp((75+2C_c)Le)m^{-e/8}\le m^{-e/16}. \tag{23}
\]
Only even \(e\) occur. The geometric series beginning at \(e=2\) is at most \(2m^{-1/8}\le\tfrac12\exp(-c_Q-2)\), again by (16).

For \(e>m^{1/4}\), use (8), \(A\ge\eta/(4\tau)\), and \(8\tau\delta_0\le\delta^3\) to obtain
\[
             \frac{Aa}{4}\ge\frac{\eta m^{1/4}}{16\tau\delta_0}
                         \ge\tfrac12u^4. \tag{24}
\]
There are at most \(\delta_0m\le m^2\) possible sizes. By (20), \(c(m)\le c(D)\), and (15), the entire remaining sum is at most
\[
 \begin{aligned}
 &\exp\bigl((2+2\delta^2)\log m+2c(m)+\tfrac12c_\phi-\tfrac12u^4\bigr)\\
 &\hspace{2em}\le\exp(7u^2-\tfrac12u^4)
                \le\tfrac12\exp(-c_Q-2).
 \end{aligned}\tag{25}
\]
Here \(\log m\le2u\), \(\delta^2\le u\), \(c_Q\le u^2\), and \(u\ge1024\). Adding the two contributions proves (21). Finally
\(Am/2\ge\eta M/(8\tau)\ge u^4\), by (15) and \(\delta^3/(8\tau)\ge1\).
Since \(c(D)+c_Q\le u^2\), (22) follows. \(\square\)

## 5. Shape bounds and determinant columns

Let \(p\) be concave on \(\{0,\ldots,\delta\}\), with \(p(0)=0\), and extend it to shapes as in Section 1. A real function \(H\) on shapes, with \(H(0)=0\), satisfies the *shape bound at \(A\)* if
\[
                   H(\nu)\le2p(\nu)+A f(\nu)+c(\nu_1) \tag{26}
\]
for every nonzero determinant-free \(\nu\) of width at most \(D\). We shall compare two functions \(H,H'\), each obeying the determinant-column rule
\[
 H(\lambda)\le H(\lambda^\circ)+2k\,p(\delta)+c_\phi,\qquad
 \lambda=\lambda^\circ+k\omega_\delta,\quad k\ge1,\quad \lambda_1\le D.
 \tag{27}
\]
For a family of forms, multiplying by the determinant-power form from the rank-one construction gives this rule. Applying it to (26) gives
\[
           H(\lambda)\le2p(\lambda)+A f(\lambda)+c(\lambda_1)+c_\phi
           \tag{28}
\]
on every nonzero shape of width at most \(D\), including those with \(\lambda^\circ=0\), since \(H(0)=0\).

For \(A\ge A_*\), introduce the rectangular bounds
\[
 A'=\left(1-\frac1{2\tau}\right)A,\qquad
 B_g(i)=2i\,p(g)+A't_g i+\tfrac A2 M+c(M),\quad i\ge0. \tag{29}
\]
Since \(t_g(A-A')\le A/2\) and \(c(i)\le c(M)\) when \(1\le i\le M\),
\[
 \begin{aligned}
 2i\,p(g)+A t_g i+c(i)&\le B_g(i) &&(1\le i\le M),\\
 2p(g)+A t_g&\le B_g(i+1)-B_g(i)+A/2.
 \end{aligned}\tag{30}
\]
These inequalities hold for either sign of \(p(g)\). Our aim in the first stage is to construct values \(\gamma_g(i)\), with \(\gamma_g(0)=0\), satisfying
\[
 \begin{aligned}
 \gamma_g(i)&\le B_g(i) &&(i\le M\text{ or }i\text{ even}),\\
 \gamma_g(i)&\le B_g(i)+A/2+c(1) &&(1\le i\le D).
 \end{aligned}\tag{31}
\]
For odd widths above \(M\), adjoining a column to the preceding even rectangle uses the allowance in the second line.

## 6. The constructive first-stage inequality

**Lemma 4 (rectangular step).** Suppose \(H\) satisfies (26)–(27), \(A\ge A_*\), and \(M<m=2j\le D\). Suppose \(\gamma_g(0)=0\) and the second bound in (31) holds for \(1\le i<m\). Then
\[
 \begin{aligned}
 &\sum_{\alpha\in P_j} w_\alpha
    \exp\bigl(\gamma_g(m-\alpha_1)+\tfrac12H(\lambda_-(\alpha))
                          +\tfrac12H(\lambda_+(\alpha))\bigr)\\
 &\hspace{2em}\le\exp(B_g(m)-c_Q-2).
 \end{aligned}\tag{32}
\]
The logarithm of the threshold on the right satisfies
\[
              B_g(m)-c_Q-2>2m\,p(g)+A(t_g-1)m+c(m). \tag{33}
\]

**Proof.** Put \(t=t_g\) and \(a=\alpha_1\). By (6), (7), (26), and (28),
\[
 \tfrac12H(\lambda_-)+\tfrac12H(\lambda_+)
 \le 2a\,p(g)+Aat-A\sum_k c_k^2+c(a)+\tfrac12c_\phi . \tag{34}
\]
Only \(\lambda_+\) can have determinant columns, explaining the single factor \(\tfrac12c_\phi\). If \(\lambda_-=0\), its zero value still satisfies this bound. The induction estimate for \(\gamma_g(m-a)\) holds also at \(m-a=0\) since \(B_g(0)+A/2+c(1)>0\). Substituting it into (34), the terms in \(p(g)\) combine to \(2m\,p(g)\). Use \(t(A-A')\le A/2\) and \(c(1)\le c(a)\) to get
\[
 \begin{aligned}
 &\gamma_g(m-a)+\tfrac12H(\lambda_-)+\tfrac12H(\lambda_+)\\
 &\hspace{1em}\le B_g(m)+A\left(\tfrac{a+1}{2}-\sum_k c_k^2\right)
                        +2c(a)+\tfrac12c_\phi .
 \end{aligned}\tag{35}
\]
When \(a\ge2\), the sum of squares is at least \(a\), and \((a+1)/2-a\le-a/4\). When \(a=1\), the single column has even length \(e\ge2\), so its square is at least \(4\). The coefficient of \(A\) is therefore at most \(-a/4\) in both cases. Equation (21) proves (32).

We also have \(tA'm\ge A(t-1/2)m\). The left side of (33) minus its right side is consequently at least \(Am/2-c(m)-c_Q-2>0\) by (22), even after omitting the positive reserve \(AM/2+c(M)\). \(\square\)

Here is the order in which the algorithm constructs the rectangles. Copy the old values through width \(M\). For each even \(m=M+2,M+4,\ldots,D\), first form the odd rectangle at \(m-1\) by adding \(H(\omega_g)\) to the value at \(m-2\). Form the sum in (32) and invoke the improvement procedure at logarithmic threshold
\[
                         y=B_g(m)-c_Q-2. \tag{36}
\]
Round \(\exp(y)\) upward to a power of two within a factor of four. Its logarithm lies between \(y\) and \(y+\log4\). A returned form has bound at most \(\exp(y+\log4+c_Q)\), so \(\log4<2\) gives the even estimate in (31). The odd estimate follows from (30) and \(H(\omega_g)\le2p(g)+At_g+c(1)\). If the procedure returns a saturated submodule, (33) gives the strict inequality used in the next chapter to certify a new canonical term.

One possible initial form is the product of the rectangle at \(m-2\) with the old rectangle of width two. Its logarithmic bound is
\[
 \Omega_{\rm in}\le B_g(m-2)+4p(g)+2At_g+c(2)
                   \le B_g(m)+A+c(2).
\]
Writing \(\Omega_{\rm sum}\) for the logarithm of the rounded threshold gives
\[
                  \Omega_{\rm in}-\Omega_{\rm sum}\le A+c(2)+c_Q+2.
                  \tag{37}
\]
The improvement theorem uses this excess to bound the number of iterations.

## 7. Transferring the gain to every shape

Set
\[
                       \bar A=\left(1-\frac1{4\tau}\right)A. \tag{38}
\]

**Lemma 5 (second-stage contraction).** Suppose \(H\) obeys (26)–(27), the values \(\gamma_g(i)\) obey (31), and \(H'\) obeys (27). Make the following assumptions for each nonzero determinant-free shape \(\nu\) with \(\ell\le D\) columns.

- If \(\ell>D/2\), then \(H'(\nu)\le3+\sum_{a_g>0}\gamma_g(a_g)\).
- If \(\ell\le D/2\), then for some \(\lambda\preceq2\nu\) we have
  \(H'(\nu)\le\tfrac12H_\ell(\lambda)+\theta_0+z(\ell)\), where \(H_\ell(\lambda)=H'(\lambda)\) when \(\lambda^\circ\) has more than \(\ell\) columns and \(H_\ell(\lambda)=H(\lambda)\) otherwise.

Then \(H'\) satisfies (26) with coefficient \(\bar A\).

**Proof for long shapes.** For \(\ell>D/2\) the first assumption and (31) give
\[
 \begin{aligned}
 H'(\nu)-2p(\nu)
 &\le A'f(\nu)+\delta[AM/2+A/2+2c(M)+3]\\
 &\le A'f(\nu)+\delta AM.
 \end{aligned}\tag{39}
\]
Indeed \(M\ge4\) gives \(A/2\le AM/4\). For \(u=\log M\), (15) also gives \(AM/4\ge\eta M/(16\tau)\ge u^4/2\ge2c(M)+3\). Each column contributes at least \(\delta-1\ge\delta/2\) to \(f\), hence \(f(\nu)\ge\delta D/4=4\tau\delta M\). Thus \(\delta AM\le A f(\nu)/(4\tau)\), which puts (39) below \(\bar A f(\nu)\) even before adding \(c(\ell)\).

**Proof for short shapes.** Proceed in decreasing order of \(\ell\), from \(D/2\) to \(1\). A shape \(\lambda\preceq2\nu\) has at most \(2\ell\le D\) columns and \(p(\lambda)\le2p(\nu)\) by concavity. If \(\lambda^\circ\) has more than \(\ell\) columns, its improved bound is available. Rule (27) and (3) give
\[
 \begin{aligned}
 H'(\lambda)-2p(\lambda)&\le\bar A f(\lambda)+c(2\ell)+c_\phi\\
                        &\le2\bar A f(\nu)+c(2\ell)+c_\phi .
 \end{aligned}\tag{40}
\]
If \(\lambda^\circ\) has at most \(\ell\) columns, use (4) in the old bound to obtain
\[
 \begin{aligned}
 H(\lambda)-2p(\lambda)&\le A f(\lambda)+c(2\ell)+c_\phi\\
                       &\le2A'f(\nu)+c(2\ell)+c_\phi\\
                       &\le2\bar A f(\nu)+c(2\ell)+c_\phi .
 \end{aligned}\tag{41}
\]
In either case the square-root assumption and (10) give
\(H'(\nu)-2p(\nu)\le\bar A f(\nu)+c(\ell)\). This closes the induction. At every step an occurrence of \(H'\) on the right uses a determinant-free shape of strictly greater width, whose new form has already been computed. \(\square\)

## 8. The abstract bootstrap and its algorithmic meaning

Let \(H\) be finite on shapes, with \(H(0)=0\). Assume
\[
                 H(\nu+\nu')\le H(\nu)+H(\nu'), \tag{42}
\]
\[
                 H(k\omega_\delta)\le2k\,p(\delta)+c_\phi
                    \qquad(k\ge1), \tag{43}
\]
\[
 H(\nu)\le\tfrac12\max_{\lambda\preceq2\nu}H(\lambda)+\theta_0+z(\ell)
                          \qquad(1\le\ell=\nu_1\le D/2), \tag{44}
\]
and, for \(0<g<\delta\) and even \(M<m=2j\le D\),
\[
 H(m\omega_g)\le
 \max\left\{2m\,p(g),\ \log\sum_{\alpha\in P_j}w_\alpha
                         \exp\bigl(H(\nu(\alpha))/2\bigr)\right\}+c_Q+2 .
 \tag{45}
\]

**Theorem 6 (bootstrap on shapes).** Conditions (42)–(45) imply (26) at \(A=A_*\).

**Proof.** There are finitely many nonzero determinant-free shapes of width at most \(D\), and each has positive potential by (2). There is therefore a least \(A\ge A_*\) satisfying (26). Equations (42)–(43) give (27).

Put \(\gamma_g(i)=H(i\omega_g)\). For \(i\le M\) use (30). For increasing even \(m>M\), (42) and (5) imply
\[
 \tfrac12H(\nu(\alpha))\le\gamma_g(m-a)
                           +\tfrac12H(\lambda_-)+\tfrac12H(\lambda_+).
\]
Lemma 4 bounds the sum in (45). The other term \(2m\,p(g)\) is less than \(B_g(m)-c_Q-2\) by (33) and \(t_g\ge1\). Thus \(\gamma_g(m)\le B_g(m)\). The intervening odd values follow from (42) and (30), proving (31).

Apply Lemma 5 with \(H'=H\). Subadditivity (42) gives its long-shape hypothesis and (44) gives the short-shape hypothesis. We obtain (26) with \(\bar A\). If \(A>A_*\), then \(\max(A_*,\bar A)<A\) would satisfy the same bound, contrary to the choice of \(A\). \(\square\)

The algorithm maintains actual forms and a known value of \(A\). It follows Sections 6–7 and replaces \(A\) by \(\max(A_*,\bar A)\), using the polygon \(p_W\) of its computed chain. From any known \(A_0\ge1\) it needs at most
\[
                              1+4\tau\log(A_0/A_*) \tag{46}
\]
successful contractions, since \(-\log(1-1/(4\tau))\ge1/(4\tau)\). For \(A_0\le\beta^C\) the count is \(O(\delta^2\log(2\beta/\eta))\). Interruptions that insert a new canonical term have a separate cost. There are at most \(\delta-1\) distinct proper terms in a chain. If insertion increases \(p\) pointwise, (26) persists because every \(a_g\) is nonnegative.

## 9. Finite lists, degree, and original-bit costs

A determinant-free shape of width at most \(D\) is specified by \(\delta-1\) nonnegative integers with sum at most \(D\). The number of choices is
\[
                 \binom{D+\delta-1}{\delta-1}\le(D+1)^{\delta-1}. \tag{47}
\]
At width \(m\), each label \(\alpha\) has at most \(\delta_0\) parts of size at most \(m\). Enumerate at most \((m+1)^{\delta_0}\) tuples and keep the nonempty partitions of even size. There are at most \(D\) even first-stage widths. All shapes in (5) can be formed by integer additions and comparisons on descriptions of \(O(\delta\log(2D))\) bits.

An intermediate component may have \(2D\) columns. The Weyl dimension formula gives
\[
          \operatorname{rank} L_\lambda\le(1+2D)^{\delta(\delta-1)/2},
          \tag{48}
\]
since each factor \((\lambda_a-\lambda_b+b-a)/(b-a)\) is at most \(1+2D\). The preceding compact construction computes the required lattices, metrics, and comparison maps within
\[
                           [N(1+2D)^{C\delta^2}\beta]^C \tag{49}
\]
operations, with absolute exponents. Enumerating all pairs of shapes, testing dominance, and computing the effective weights in (20) fit this budget.

At fixed \(\delta,\eta\), (19) and (47)–(49) give polynomial numerical degree and polynomial cost in \(N\) and the original input bit length \(\beta\). For varying \(\delta,\eta\), the cost is at most
\[
             \exp\bigl(O(\delta^2[\log(2N)+\delta^2+\log(1/\eta)])\bigr)
                 \operatorname{poly}(\beta).
\]
These bounds charge work in the numerical degree \(D\). In particular, \(\delta=4,\eta=1\), as used in the field tower, gives \(D\le(2N)^C\) and polynomial work on shapes outside the oracle.

In the application, each \(p(g)\) is the logarithm of a rational ideal-and-Gram norm product, and the form bounds are given as rational scales. The algorithm uses certified approximations to logarithms and exponentials in (9)–(18), with fixed slack. The parameters have bit lengths polynomial in \(\log N,\delta^2,\log(1/\eta)\) and the fixed constants. The actual lists are charged separately in (47)–(49). Sampling a functional, resetting the bit lengths of forms, verifying acceptance, and accounting for history-dependent expected running time are parts of the improvement and assembly procedures.

## 10. Dependencies and sources

The next chapter uses (15)–(16) to choose parameters, (20) and (32) to bound the component sum, (33) to certify a new term when improvement stops, and (37) to bound the number of improvement steps. Lemma 5 gives the second-stage contraction. Equations (19) and (47)–(49) bound the degree and list costs.

The estimates develop Section 16, pp. 101–106, of Anthropic's *Galactic quasi-polynomial quantum algorithms for integral and module lattices*. They give Lemmas 16.4 and 16.7–16.9 and Proposition 16.6, using the parameters of Section 14.1 and the shape convention of Definition 15.10. Constructions 17.12–17.13 and Proposition 17.14 on pp. 111–112 apply the two stages to integral forms. [Primary source, pinned revision 487d55985d80f85f6b749248c513ec43eae38336](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf)

For the lattice inputs to this argument, the flag-lattice and Pieri chapters construct the Weyl lattices and maps. The tensor and rounding chapters give \(C_z\) and the effective weights. The following assembly chapter initializes the forms, applies the geometric criterion behind (33), and verifies the final certificate. [Quantitative flag-tensor norms](QUANTITATIVE_FLAG_TENSOR_NORMS.md) · [Improvement trials and canonical-form iteration](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) · [Rank-two oracles and field-tower induction](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md)

<!-- Original primary transcription SHA-256: bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. -->

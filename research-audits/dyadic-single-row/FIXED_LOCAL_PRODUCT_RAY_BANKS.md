# Fixed banks of local product rays miss the native first ball

Independent probability audit of the [local product-ray decoder](HOLOMORPHIC_PRODUCT_RAYS_IN_A_DYADIC_GRAPH.md). The estimate below concerns its actual finite local condition, including the additive families obtained by square-root lifting. It does not require a product to lie exactly in a global subfield ray.

## Statement and local precision

Let \(n>32\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta_{2n}\), \(Q=n^2\), and \(e=v_\pi(Q)=n\log_2 Q\), with \(v_\pi(\pi)=1\). Fix a dyadic \(2\le M_0\mid Q\) and \(H_0\bmod M_0R\), and choose \(H\) uniformly above this prefix modulo \(QR\). Fix \(c\in\{0,1\}\) from the prefix so that \(H_0+c\) is a dyadic unit. Put
\[
 L_H=\{(x,y)\in R^2:y-Hx\in QR\},\qquad
 B=2nQ,\qquad p_c(x,y)=x(y+cx).
\]
The grade is the sum \(q_0(x)+q_0(y)\) of the ordinary power-coefficient squares. This ball contains a nonzero word for every \(H\): the graph has index \(Q^n=n^{2n}\), whereas the integer cube \([0,n]^{2n}\) has more points. Subtract two points in the same graph coset.

Let a bank of \(V\) rays \(p_\ell E_\ell\) be fixed independently of the digits of \(H\) above the prefix. Here \(p_\ell\in K^\times\), \(E_\ell\subseteq K\) is a subfield of degree \(d_\ell\le d_*\), and neither the heights of \(p_\ell\) nor their dyadic valuations are bounded in the probability argument. The bank may depend on the prefix and on independent random coins. All fields are totally ramified at two. Write \(E_{\ell,2}\) for the dyadic completion and \(\widehat R\) for the integer ring of \(K_\pi\).

Call a nonzero affordable graph word a local hit on ray \(\ell\) when, with \(a=v_\pi(x)\),
\[
 p_c(x,y)-p_\ell f\in\pi^{e+a}\widehat R
       \quad\text{for some }f\in E_{\ell,2}.                 \tag{1}
\]
Every such word has \(x\ne0\) and \(a<e\): if \(x\in QR\), the graph also puts \(y\) in \(QR\), which costs at least \(Q^2>B\). Since \(H+c\) is a unit, (1) forces \(v_\pi(p_\ell f)=2a\); in particular \(f\ne0\).

For an absolute constant \(C\), the probability of any local hit is at most
\[
 2eV(CM_0)^n
 \left[Q^{-n/2+d_*}
       +\left(\frac{2n}{Q}\right)^{(n-d_*)/2}\right].        \tag{2}
\]
Consequently, for fixed \(M_0\), \(d_*=O(\log n)\), and \(V=2^{O(\log^2 n)}\), it is at most
\[
                         n^{-n/2+o(n)}.                    \tag{3}
\]
Thus, with the complementary probability, the bank misses every nonzero word through the public cap \(B\), including every global minimum. The proof counts all unsuccessful rays, valuations and first arms. It does not assume a high-minimum event or charge an uncomputed second-arm optimum.

## A fixed first arm permits few multiplier residues

Fix one ray \(p_0E\), \(d=[E:\mathbb Q]\), and a nonzero integral \(x\) of grade at most \(B\). Write \(a=v_\pi(x)<e\), \(N=e-a\), and \(x=\pi^a u\), with \(u\) a local unit. Graph membership gives the stronger divisibility
\[
 p_c(x,y)-(H+c)x^2\in QxR\subseteq\pi^{e+a}R.              \tag{4}
\]
Choose a uniformizer \(\lambda\in E\), so \(v_\pi(\lambda)=g=n/d\). If
\[
                  j=(2a-v_\pi(p_0))/g
\]
is not an integer, no local hit is possible. Otherwise set \(\kappa=p_0\lambda^j/\pi^{2a}\), a local unit. By (4), condition (1) is equivalent to
\[
       H+c\bmod\pi^N\in\kappa u^{-2}V_N,
 \qquad V_N=\operatorname{im}
   (\widehat O_E^\times\longrightarrow(R/\pi^NR)^\times).
\]
Total ramification gives \(\pi^N\widehat R\cap E_2
=\lambda^{\lceil N/g\rceil}\widehat O_E\), so \(|V_N|\le2^{\lceil Nd/n\rceil}\). Every single residue modulo \(\pi^N\) has conditional probability at most \(M_0^n2^{-N}\). This upper bound is still valid when \(N<n\log_2M_0\), when it may exceed one. Therefore
\[
 \Pr_H[\text{(1) is possible for this }x]
 \le 2M_0^n\,2^{-N(1-d/n)}.                               \tag{5}
\]
There is no union over \(y\): the qualifying product residue was already fixed by \(H\) and \(x\) at precision \(e+a\).

## Grouping the first arms by \(a\)

Put \(D=2^{\lfloor a/n\rfloor}\). This is exactly the largest rational power of two dividing all coefficients of \(x\), and
\[
 D\le2^{a/n}<2D,\qquad D\le\sqrt B.
\]
For fixed \(a\), all eligible \(x/D\) lie in the ordinary integer ball of radius \(\sqrt B/D\). Thickening its points by disjoint unit cubes and using the Euclidean ball volume bound gives
\[
 \#\{x:v_\pi(x)=a,\ q_0(x)\le B\}
 \le\left[C_0\left(1+\frac{\sqrt Q}{D}\right)\right]^n.    \tag{6}
\]
For instance \(C_0=8\) suffices. From (5), each such first arm costs at most \(2(2M_0)^n(D/Q)^{n-d}\).

If \(D\le\sqrt Q\), multiplying these bounds gives
\[
              2(CM_0)^nQ^{-n/2+d}D^{-d}
              \le2(CM_0)^nQ^{-n/2+d}.
\]
If \(D>\sqrt Q\), use \(D\le\sqrt{2nQ}\) to get
\[
                 2(CM_0)^n(2n/Q)^{(n-d)/2}.
\]
Sum over the at most \(e\) actual valuations \(a\), and then over the \(V\) rays. Both terms increase with \(d\), giving (2), after adjusting the absolute constant. At \(Q=n^2\), their powers are \(n^{-n+2d_*}\) and \((2/n)^{(n-d_*)/2}\); the factors \(eV(CM_0)^n\) give (3). The valuation grouping is related to the [native incidence estimates](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md), but here the restriction is a local subfield image, not a characteristic-zero polynomial equation.

## The decoder's enlarged families are covered too

Consider a square-root branch at valuation \(a_0\) with \(e-a_0>2n\). Its local root \(r\) is a unit and satisfies
\[
 U(\pi^{a_0}r)^2-p_0\lambda^{j_0}\epsilon
       \in\pi^{e+a_0}\widehat R,\qquad U=H+c,
\]
where \(\epsilon\) is an \(E_2\)-unit. Even allow the larger, unfiltered family
\[
 x=\pi^{a_0}rt+\eta,\qquad
 t\in\widehat O_E,\qquad v_\pi(\eta)\ge e-n.              \tag{7}
\]
This is the additive \(O_E\)-family modulo \(Q/2\), allowing nonunit parameters. A nonzero affordable \(x\) has actual valuation \(a<e-2n\): otherwise \(x\in(Q/4)R\) and \(q_0(x)\ge Q^2/16>B\). Thus \(a=a_0+v_\pi(t)\ge a_0\). The two square-error terms in (7) have valuations at least \(e+a\), since
\[
 v_\pi(2\pi^{a_0}rt\eta)\ge e+a,
 \qquad v_\pi(\eta^2)\ge2e-2n>e+a.
\]
The root error multiplied by \(t^2\) has valuation at least \(e+2a-a_0\ge e+a\). Consequently every affordable graph word in (7) satisfies (1), with \(f=\lambda^{j_0}\epsilon t^2\). The actual affine unit family is a subset. The separate shallow branch \(x\in(Q/4)R\) contains no affordable nonzero first arm here. Hence (3) bounds success of these computed families, even though their roots and generators are computed from the full \(H\).

The precommitted objects are the rays, not the residue-family bases. Newly selecting \(p_0\) or \(E\) from the higher digits of \(H\) is outside the argument. Nor does this prove a general complexity lower bound, a bound for arbitrary cross-site polynomials, or hardness of exact ray occupancy. No numerical tests are used. The published manuscript and release files are unchanged.

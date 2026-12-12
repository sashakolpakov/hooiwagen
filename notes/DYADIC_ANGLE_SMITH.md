# One standard fine ratio determines every angle at its affine precision

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\), \(n=2m\ge8\) is dyadic, and \(R_2=R\otimes\mathbb Z_2\). Put \(\pi=1+\zeta\), so \(v_\pi(2)=n\), and write \(\sigma(\zeta)=\zeta^5\). Let \(a\equiv1\bmod4\), let \(D=2^{v_2(a-1)}\) with \(4\le D\le n/2\), and set
\[
 \alpha(\zeta)=\zeta^a,\qquad \beta(\zeta)=\zeta^{2-a},\quad
 H_a(f)=\frac{f^2}{\alpha(f)\beta(f)},\qquad Q_a=2-\alpha-\beta .
\]
In a physical chart \(f=r+2^k z\), put \(t=v_\pi(r)<kn\) and \(s=kn-t\). The multiplicative perturbation \(x=2^k z/r\) belongs to \(\pi^sR_2\). Ratios are all multiplied by the known unit \(H_a(r)\).

For every positive \(s\), the maximal affine readings \(H_a(f)\bmod\pi^{2s+2D}\) are determined by the single standard reading \(H_5(f)\bmod\pi^{2s+8}\) on this chart. In particular, given only the standard square-zero reading at precision \(2s\), at most \(2^8\) branches cover the full simultaneous fine reports. No independent high-angle readings are needed to enumerate these branches.

## The corrected affine derivative

For any integral input the differences \(\alpha-1,\beta-1,\alpha-\beta\) land in orders \(D,D,2D\), respectively. Their values on \(\pi\) attain those orders, by \(v_\pi(1-\zeta^j)=2^{v_2(j)}\) for nonidentity powers of \(\zeta\). On the ideal \(\pi^sR_2\), the relative difference can lose one order, giving \(s+D-1,s+D-1,s+2D-1\). For even \(s\) there is no loss. Indeed the ratios of the images of \(\pi\) differ from 1 in the order reduced by one. Taking the \(s\)-th power with even \(s\) gains at least one extra order by the binomial expansion. Applying the integral difference estimate to the remaining factor proves the bound on the whole ideal.

For \(x\in\pi^sR_2\), set \(d_\alpha=x-\alpha x\), \(d_\beta=x-\beta x\), and \(J=(1+\alpha x)(1+\beta x)\). The exact identity
\[
 H_a(1+x)-1-Q_a x
  =\frac{(Q_a x-x-\alpha x\,\beta x)Q_a x-d_\alpha d_\beta}{J}
\]
shows that the correction vanishes modulo \(\pi^{2s+2D}\) when \(s\) is even. For odd \(s\) the correction has order at least \(2s+2D-2\) and depends only on the leading bit \(\ell_s(x)=x/\pi^s\bmod\pi\). To check this, change \(x\) by an element of \(\pi^{s+1}R_2\). That even cutoff yields difference orders at least \(s+1+D\) and \(s+1+2D\). Each change in the numerator has order at least \(2s+2D\). The change of the inverse denominator contributes at least \(s+1\) further orders to the original correction. Accordingly
\[
 H_a(1+x)\equiv1+Q_a x+\ell_s(x)\,c_a(s)\pmod{\pi^{2s+2D}},
\]
where \(c_a(s)\) is the correction evaluated at \(x=\pi^s\) for odd \(s\), and zero for even \(s\). The correction coefficient is killed by two at this precision, so this is additive in \(x\) after subtracting 1. In particular the affine rule holds even at \(s<D\).

If \(s>1\) is odd, the bit \(\ell_s(x)\) is visible in the standard reading. When it is one, the term \((\alpha-\beta)x\) for \(a=5\) has exact order \(s+7\): the ratio of the images of \(\pi\) has exact difference order seven, and the \(s\)-th power preserves that order because \(s\) is odd. The term \(2(1-\alpha)x\) and the correction are deeper. When the bit is zero, the even cutoff \(s+1\) puts the whole update deeper than \(s+7\). When \(s=1\), all the readings in the theorem are constant. Every unit modulo \(\pi^2\) is either 1 or \(\zeta\). Signed rotation preserves \(H_a\), so the even-depth estimate at \(s=2\) makes its value 1 modulo \(\pi^{2+2D}\).

## The derivative Smith data

Write \(v=\log_2 m\), \(c=\log_2 D-2\), and use the Gaussian monomial basis \(1,\zeta,\ldots,\zeta^{m-1}\). Under \(\sigma\), exponents of additive order \(2^r\) modulo \(m\) form cycles of length \(2^{\max(0,r-2)}\). The terminal Gaussian twist is \(-1\) for the single \(r=1\) slot and is \(\pm i\) for the two cycles at each \(r\ge2\). This follows by computing the twist \(i^{j(5^\ell-1)/m}\) on a cycle of length \(\ell\). The fixed slot corresponds to \(j=0\).

The exponent of \(\alpha\) as a power of \(\sigma\) has 2-adic order \(c\). Its action fixes \(2^c\) Gaussian slots, has \(2^c\) scalar \(-1\) slots, and has \(2^{c+1}(v-c-1)\) cycles with twist \(\pm i\). The latter are obtained by splitting the two \(\sigma\)-cycles for each \(r\ge c+2\) into \(2^c\) cycles. If \(\beta=\alpha^b\), then \(b\equiv3\bmod4\). Indeed \(\alpha\beta\) acts by the exponent \(1-(a-1)^2\), while \(\alpha\) acts by \(a\). Comparing the orders of these exponent differences gives \(b+1\equiv0\bmod4\), also when \(\alpha\beta=1\).

On a nonfixed twisted cycle of length \(\ell\), the Gaussian module is the ring \(\mathbb Z_2[i][Z]/(Z^\ell-\epsilon)\) with \(\epsilon=\pm i\). Shifting to \(Z-1\) gives an Eisenstein polynomial, so \(Z-1\) is a uniformizer. In
\[
 Q_a=(1-Z)(2+Z+\cdots+Z^{b-1})
\]
the second factor has order one. Its value at 1 is divisible by four and its derivative at 1 is odd. Thus \(Q_a\) has the same image as \((\alpha-1)^2\) on this block. Its cokernel there has two order-two elementary factors. On a scalar \(-1\) slot \(Q_a=4\), giving two order-four factors, and on the fixed slots it vanishes. Consequently the full additive dyadic cokernel is
\[
 \mathbb Z_2^{\,2^{c+1}}\oplus
 (\mathbb Z/4)^{2^{c+1}}\oplus
 (\mathbb Z/2)^{2^{c+2}(v-c-1)}.
\]
For a unit anchor the derivative constraints at square-zero precision \(2kn\) reduce to \(Q_a\) modulo \(2^k\). With \(F=2^{c+1}\) and \(G=2^{c+2}(v-c-1)\), their kernel size is \(2^{kF+\min(k,2)F+G}\) for \(k\ge1\).

## A common quotient operator modulo four

Let \(U=\sigma-1\) and let \(C\) be the nonfixed \(\sigma\)-summand. In the physical coefficient basis \(C\) is the submodule with slots \(0,m\) zero. On it \(U\) is invertible over \(\mathbb Q_2\) and \(2/U\) is integral, by the preceding cycles. Write \(\alpha=\sigma^u\), \(\beta=\sigma^w\) with exponents in \([0,m)\). Then
\[
 Q_a=U^2V_a-\lambda_a U,\qquad \lambda_a=u+w .
\]
Both \(u,w\) have order \(c\) at two and \((u+w)/2^c\) is divisible by four. For \(c=0\) one has \(\lambda_a\equiv4\bmod8\). These facts follow from the same exponent relation \(\alpha\beta(\zeta)=\zeta^{1-(a-1)^2}\) and the order formula for powers of 5. The polynomial \(V_5\) is a unit in the 2-adic cyclic group ring, since \(V_5(0)\) in the variable \(U\) is odd. Therefore on \(C\) the exact quotient
\[
          T_a=Q_a Q_5^{-1}
              =(V_a-\lambda_a/U)(V_5-\lambda_5/U)^{-1}
\]
is integral.

Set \(N=2^{c+1}-2\) and \(P_a=V_a/V_5\), the latter an integral polynomial in \(\sigma\) in the cyclic group ring. In fact \(P_a\bmod4\) is divisible by \(U^N\). To see this set \(W=\sigma^{2^c}-1\). Expanding \(Q_a\) in \(W\) gives a linear coefficient divisible by four and a quadratic factor. Since \(W/U\equiv U^{2^c-1}\bmod2\), its square is \(U^{2^{c+1}-2}\bmod4\). The terms from the linear coefficient of \(W\) in \(V_a\) vanish modulo four. Now a single correction inverting the denominator gives
\[
       T_a\equiv P_a + V_5^{-1}(\lambda_5P_a-\lambda_a)/U\pmod4 .
\]
For \(c\ge1\), the first term in the correction has a factor \(U^N\) and the second has \(\lambda_a\equiv0\bmod8\), so both disappear modulo four. For \(c=0\), \(P_a(0)\) is odd and \(\lambda_a,\lambda_5\equiv4\bmod8\), so the numerator is a sum of an integer multiple of 8 and \(4U\) times an integral group-ring polynomial. Again its quotient by \(U\) vanishes modulo four. Thus \(T_a\bmod4\) is represented on \(C\) by an ordinary polynomial divisible by \(U^N\).

## Dependence of the full fine readings

Suppose \(x,x'\) give equal \(H_5\) readings at precision \(2s+8\) and \(s>1\). When \(s\) is odd, their leading bits agree, so the corrections cancel for every angle. It follows that \(Q_5(x-x')\in\pi^{2s+8}R_2\), and all higher readings differ by their derivative differences. Write \(2s=k'n+e\), where \(k'=\lfloor 2s/n\rfloor\) and \(0\le e<n\). Then \(e\) is even and \(y=2^{-k'}Q_5(x-x')\) is in \(C\cap\pi^{e+8}R_2\). The operator \(U=\sigma-1\) raises every even ideal cutoff by at least four, so \(U^N\) raises it by \(4N=2D-8\). The mod-four quotient gives \(T_a y\in\pi^{e+2D}R_2\), since \(e+2D\le2n\). This proves that \(Q_a(x-x')\) vanishes modulo \(\pi^{2s+2D}\) for every angle. The constant case \(s=1\) was handled above.

The involutive angle \(\gamma(\zeta)=-\zeta\), outside the previous range of \(D\), is also determined at the deeper precision \(2s+2n\). Take the order-four angle \(\alpha\) of \(D=n/2\), for which \(\beta=\alpha^{-1}\) and \(\gamma=\alpha^2\). The identity
\[
 2(1-\gamma)=(2+\alpha+\alpha^{-1})(2-\alpha-\alpha^{-1})
\]
makes the involutive ratio a product of powers of the highest allowed one. If two highest-angle readings agree through \(2s+n\), their quotient is \(1+w\) with \(w\in\pi^{2s+n}\). On this even ideal the linear action \(2+\alpha+\alpha^{-1}=4-Q_a\) adds at least \(n\) orders, and nonlinear terms are already deep enough. This proves the stronger involutive precision.

With only the standard ratio at \(2s\), the \(2^8\) extensions to \(2s+8\) can be tried explicitly. For each, integer normal forms test the affine standard chart, also adjoining the original native congruence if desired. A single solution determines the full tuple of advertised fine values. There is no need to solve any original shortest-vector problem to enumerate the tuple menu. Energy, other physical guards and acquisition of the supplied square-zero standard reading are separate.

When \(n\ge16\), the angles of \(D\ge8\), together with the involution, have still less surplus by themselves. If \(s\) is even, they use at most four bits from a fixed standard square-zero reading. For odd \(s\ge8\), they use at most five. Indeed the leading correction bit is already known in both cases, and the quotient argument now starts with \(y\in\pi^e\). In \(T_a\) the factor \(U^2=\sigma^2-1-2U\) sends an even monomial \(\pi^j\) to order at least \(j+14\), and to order at least \(j+16\) if \(4\mid j\), by the binomial expansion at jump eight. Up to the cutoff \(e+16\) only the four odd positions among \(e,\ldots,e+7\) and possibly the lowest even position \(e\equiv2\bmod4\) can contribute. The remaining \(U^{N-2}\) supplies the remaining precision. Since these input positions are common, adding angles does not multiply the number of possibilities. On a unit anchor the higher-angle count is exactly \(2^4\). The highest \(D\) angle alone detects two bits on each of the two longest standard Gaussian cycles, where \(T_a\) has uniformizer valuation \(2\ell-2\) and is read modulo two. The complete fine tuple has exactly \(2^8\) values for unit anchors of \(k\ge2,n\ge32\), because the eight low \(\pi\)-digits occur freely in \(C/(\pi^8R_2\cap C)\) and \(2^k C\subset Q_5R_2\). This exact count concerns unrestricted lifts, without an energy cap.

## Exact replays

Run `python3 experiments/dyadic_angle_smith.py` with python-flint. In degrees 8, 16, 32 and 64 the replay checks the integer Smith counts and the modular implications for whole HNF kernels. It checks affine depths below \(D\), odd-depth corrections, and the deeper involutive reading. The number of unit surplus bits for all angles is \(6,7,8,8\), respectively. The angles of \(D\ge8\) together contribute \(0,4,4,4\). The separately audited degree-32 original native fixture has \(p=5953\), minimum four and ramified order two. The standard precision goes from 124 to 132. In original lift coordinates the exact joint HNF index goes from \(5953\cdot2^{43}\) to \(5953\cdot2^{50}\), and every higher angle leaves the fine lattice unchanged. The fixture supplies a coarse chart, not a blind acquisition on arbitrary native inputs.

# A fixed shift-invariant affine target on two coefficient tracks

Alexander Kolpakov

Let \(n\ge 2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), \(\pi=1-X\) and \(Q\) a power of two. With the ordinary squared coefficient norm, deciding whether
\[
          \min_{v-Hu=Q/\pi\bmod QR}\bigl(\|u\|^2+\|v\|^2\bigr)\le B
\]
is NP-complete by a deterministic polynomial-time many-one reduction. The right side is always \((Q/2)(1+X+\cdots+X^{n-1})\), the unique nonzero element killed by \(\pi\) in \(R/QR\). The construction has \(H=1\bmod 2R\) and \(Q,B=n^{O(1)}\), and supplies the entire first shell of the homogeneous graph. That shell lies strictly below the prescribed affine minimum.

Earlier results give hardness with a variable center at fixed modulus, with the public single-site center \((0,Q/2)\), and for an order-two class in an arbitrary free two-track module. Here the extra factor \(1/\pi\) in a determinant produces the prescribed socle of a systematic unit graph. Its effect on the metric of the tag requires the sign estimate below. [Fixed-modulus coupled CVP](../lee-local-density/FIXED_MODULUS_COUPLED_CVP.md) · [Public single-site half-center](HALF_CENTER_THERMAL_BIT_HARDNESS.md) · [A prescribed class in an arbitrary module](RAMIFIED_AFFINE_CVP_COMPLEXITY.md) · [Bounded-plane packing with additional tracks](EXACT_THIN_GAP_RAMIFIED_SEARCH.md)

## A payload Gram and its reciprocal on the half-integral cube

Start with Independent Set on a simple graph on \(m\ge1\) vertices, with required size \(1\le k\le m\). Set \(a_i=2(i+2m i^2)\), \(0\le i<m\), and choose the least dyadic \(n>4a_{m-1}+8\). The positive ordered differences are distinct. Indeed dividing by two and reducing modulo \(2m\) recovers \(i-j\) for \(i>j\), and division of the remaining term by \(2m(i-j)\) recovers \(i+j\). They are even and none wraps to a negative difference. Let \(P\) act by multiplication by \(X\), and put
\[
 \begin{split}
 s&=\sum_i X^{a_i},\qquad
 E=\sum_{\{i,j\}\in E(G),\ i>j}(P^{a_i-a_j}+P^{-(a_i-a_j)}),\\
 e&=1+2|E(G)|,\quad D=128ne,\quad d=128n(2D+e)^2,\\
 B_0&=dI+D(P+P^*)+E,\qquad \delta=(2D+e)/d .
 \end{split}
\]
All displayed numbers are polynomial in \(n\), and \(\|B_0/d-I\|_{\rm op}\le\delta\). The same bound holds for the coefficient \(\ell_1\) norm of the multiplier. The polynomial-time reduction of Independent Set to this quadratic objective uses the usual separated-site construction. [Karp, *Reducibility Among Combinatorial Problems*](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf) · [Preceding separated-site optimization](HALF_CENTER_THERMAL_BIT_HARDNESS.md#an-integer-energy-gap-for-the-parity-of-an-optimum)

The minimum of \(f(x)=x^tB_0x-(d+1)\langle s,x\rangle\) on \(R\) equals \(-\alpha(G)\). At a minimizer the two unit steps in each coefficient give \(|2(B_0x)_j-(d+1)s_j|\le d\). At a largest coefficient this gives \(\|x\|_\infty\le(2d+1)/(2(d-2D-e))<2\). A nonzero off-site would have \(|(B_0x)_j|\ge d-2D-e>d/2\). At a selected site the inequality excludes a negative coefficient. On the remaining subset indicators \(x=\mathbf1_U\), the nearest-neighbor term vanishes because the sites are even. The distinct differences give \(f(\mathbf1_U)=-|U|+2|E(G[U])|\). Deleting an endpoint of an occupied edge strictly lowers it.

For a tag \(y\equiv1\bmod\pi\), put \(z=y/\pi\). These \(z\) form the half-integral cube translate \(z_0+R\), \(z_0=(1+X+\cdots+X^{n-1})/2\). The minimum of \(z^t B_0^{-1}z\) on it is
\[
 c_0=z_0^t B_0^{-1}z_0,
\]
attained exactly when \(y\) is a signed monomial. Every other tag costs at least \(c_0+D/d^2\).

Indeed every vector outside the \(\{\pm1/2\}^n\) cube vertices has \(\|z\|^2\ge n/4+2\). Its excess over the best cube vertex under \(dB_0^{-1}\) is at least \((n/4+2)/(1+\delta)-(n/4)/(1-\delta)>1\). On cube vertices let \(w(z)\) be the number of neighboring signs that disagree, with the last-to-first comparison negated. This number is odd and \(z^t(P+P^*)z=n/2-w(z)\). Exactly \(2n\) vertices have one disagreement. They are the signed shifts of \(z_0\), and their tags are the signed monomials. All others have at least three disagreements. Write
\[
 dB_0^{-1}=I-\frac Dd(P+P^*)+E',\qquad
 \|E'\|_{\rm op}\le e/d+\delta^2/(1-\delta).
\]
This follows by summing the inverse series from degree two and retaining the linear \(E\) term in the error. The difference of the error energies at two vertices has magnitude at most \(n\|E'\|_{\rm op}/2<D/d\) by the choices of \(D,d\). The displayed nearest-neighbor term gains at least \(2D/d\) on moving from three disagreements to one. All one-disagreement energies tie by the signed shift. This proves the claimed gap.

## Compiling the minimum into the one affine row

In the real coefficient algebra take the positive multiplier \(g=B_0^{1/2}\) and \(T=(d+1)g^{-1}s/2\). Let \(\ell\) be the least power of two at least \(8nd^2\). Use the coefficient matrix
\[
 A=\begin{pmatrix}g&-T\\0&\ell^2/(\pi g)\end{pmatrix},\qquad
 F(x,y)=\|gx-Ty\|^2+\ell^4(y/\pi)^tB_0^{-1}(y/\pi).
\]
For a signed monomial \(y\), simultaneous rotation of \(x,y\) gives residual minimum \(\|T\|^2-\alpha(G)\). Also \(\|T\|^2=(d+1)^2s^t B_0^{-1}s/4\le2dn\), so \(\ell^4D/d^2>\|T\|^2+2\). All other primitive tags cost more than \(C_*+2\), where \(C_*=\ell^4 c_0+\|T\|^2\). The affine minimum in the source coordinates is therefore exactly \(C_*-\alpha(G)\). Both \(c_0\) and \(C_*\) are rational and computable by linear algebra on \(B_0\).

We give the denominator and rank details of the approximation. Write \(L(b),U(b)\) for the lower and upper elementary shears. The matrix
\[
 S=\operatorname{diag}(1,\pi)L(-1)(A/\ell)
   =L(-\pi)\operatorname{diag}(g/\ell,\ell/g)U(-T/g)
\]
has determinant one. Factor the diagonal into a bounded number of elementary shears using the signed-swap identity, and pad with identity shears to start upper, end lower and alternate. Let \(h\) be this even, absolute-constant length. All factor norms and the inverse norm of \(A/\ell\) are numerically polynomial. Power-basis coefficients of \(g^{\pm1}\) to \(b+O(\log n)\) bits are computable in polynomial time from the binomial series about \(dI\), since the multiplier of \(B_0/d-I\) has coefficient norm at most \(\delta<1/2\). Square roots of the scalar \(d\) can be approximated by rational bisection. Also \(\pi^{-1}=(1+\cdots+X^{n-1})/2\). [Exact shear products and rounding estimates](REDUCTION.md#approximating-a-determinant-one-matrix-by-a-single-dyadic-check)

With \(p=2^b\), \(b\ge2\), round every shear parameter to \(p^{-1}R\), choosing its numerator congruent to \(1\bmod4R\). The coefficient error is at most \(3/p\) per entry using one extra certified grid bit. If \(\widehat S\) is the rounded product, put
\[
       M_0=p^h\widehat S,\qquad M=L(1)\operatorname{diag}(1,\pi^{-1})M_0,
       \qquad Q=p^{2h},\quad \lambda=Q/\ell^2 .
\]
Each cleared upper or lower factor reduces modulo four to \(E_{12}\) or \(E_{21}\), respectively. Thus \(M_0=E_{11}\bmod 4R\). Its bottom row is divisible by four and \(4/\pi\in 2R\). Hence \(M\) is integral, its upper-left entry is \(1\bmod4R\), its two first-column entries agree modulo \(2R\), and \(\det M=Q/\pi\).

Choose \(b\) so the relative operator error of \(M/p^h\) against \(A/\ell\) is at most \(1/[100(C_*+d+2)]\), and \(\lambda\ge1\). For an effective bound, telescope the fixed number of products using \(3n/p\) per rounded parameter, multiply by the explicit norm bounds of \(L(1)\operatorname{diag}(1,\pi^{-1})\) and \((A/\ell)^{-1}\), and increase \(b\) until the inequality holds. All those bounds and \(C_*\) are polynomial numerically, so \(b=O(\log n)\). Every actual squared cost of \(M(x,y)\), divided by \(\lambda\), lies between \((1-\epsilon)^2 F(x,y)\) and \((1+\epsilon)^2 F(x,y)\) at this choice of error \(\epsilon\). In particular the affine decision threshold \(\lfloor\lambda(C_*-k+1/2)\rfloor\) separates \(\alpha(G)\ge k\) and \(\alpha(G)<k\), including every higher-energy source word. From any accepted word, inverting \(M\) and undoing the signed tag rotation yields \(f(x)\le-k\), by integrality. Each improving unit coordinate step decreases this integer by at least one, and \(f\ge-m\). After at most \(m\) steps, the same coordinate inequalities as above force an independent-set indicator of size at least \(k\).

Finally set \(J=M\operatorname{diag}(1,\pi)R^2\) and \(H=M_{21}/M_{11}\bmod QR\). Inversion at the unit pivot costs polynomial bit time and \(H=1\bmod2R\). The two columns of \(J\) obey the systematic congruence, by their determinant \(Q\), and both integer indices equal \(Q^n\). Consequently \(J=\Gamma_H(Q)\). For \(Me_2\) its syndrome times \(M_{11}\) equals \(Q/\pi\bmod Q\). Every unit fixes the single nonzero element of this socle, so \(Me_2+J\) is exactly the target in the statement. Its free preimages are all and only \(y=1\bmod\pi\).

In \(J\) a nonzero tag \(y/\pi\in R\) contributes at least \(\ell^4/[d(1+\delta)]\) in source units. For the zero tag, the signed monomials have cost \(d\) and other nonzero words cost at least \(2d(1-\delta)\). The same rounding preserves both separations and signed rotations still tie. The homogeneous shortest vectors are exactly the \(2n\) signed shifts of the first column of \(M\), and they are strictly cheaper than the affine minimum. Membership in NP follows from the integral bounded-norm witness. This proves strong hardness for exact optimization on the specified fixed affine class. Determining a shortest word when a prescribed class beats its homogeneous partner remains a separate problem. [Transfers at a true homogeneous gap](EXACT_THIN_GAP_RAMIFIED_SEARCH.md)

As a finite check of the reciprocal metric, take \(E=P^2+P^{-2}\), \(e=3\) and the displayed \(D,d\). Exact enumeration of all \(256\) and \(65{,}536\) half-signs for \(n=8\) and \(16\), respectively, gave exactly \(16\) and \(32\) minimizing signs, each with one signed boundary disagreement. The second distinct grades exceeded the first by at least \(D/d^2\) in both cases.

## How many initial binary digits can have the identity slope?

The hard instances can agree with the slope one for any fixed fraction below half of the modulus bits. Use denominator \(p_1=p^c\) in the first upper shear and \(p\) in each remaining shear. Replace \(p^h\) throughout the clearing and scaling by \(P_0=p_1p^{h-1}\), so that \(Q=P_0^2\). The rounding errors only decrease. The first cleared shear has bottom row \((0,p_1)\), hence the whole lower row of \(M_0\) is in \(p_1R\). Dividing by \(\pi\) on this row and adding the first row gives \(H-1\in(p_1/\pi)R\bmod QR\). In particular \(H=1\bmod(p_1/2)R\). Write \(k_Q=\log_2Q\). For every fixed \(0<\epsilon<1/2\), choosing \(c\) with \(c/[2(c+h-1)]>1/2-\epsilon\) and taking the binary grid fine enough gives at least \(\lfloor(1/2-\epsilon)k_Q\rfloor\) identical low bits. All numerical parameters remain polynomial in \(n\) for fixed \(\epsilon\). Choosing a still larger binary-written \(p_1\) keeps the loss below half precision at \((h-1)\log_2p+1=O(\log n)\) bits.

For a positive comparison, let \(U\) be any signed monomial and \(j=v_\pi(H-U)<n k_Q\). The exact best solution on \(v=Uu\) has cost \(B_{\rm diag}=2m(nk_Q-1-j)\), where \(m(an+b)=4^a2^{\operatorname{popcount}(b)}\) for \(0\le b<n\). Indeed the affine congruence on this line fixes precisely that valuation of \(u\). For every solution put \(z=v-Uu\). It lies in \(\pi^jR\), because the socle and \(QR\) lie there. If \(z\ne0\), its contribution alone gives
\[
  \|u\|^2+\|v\|^2
    =2\|u+U^*z/2\|^2+\|z\|^2/2
    \ \ge\ \tfrac12\mu(\pi^jR)=2^{\lceil 2j/n\rceil-1}.
\]
Consequently the explicit diagonal winner is globally optimal whenever \(B_{\rm diag}\) is at most this last number. If \(0\le b<k_Q\) and \(H=U\bmod 2^bR\), then \(j\ge bn\) and \(B_{\rm diag}\le(n/2)4^{k_Q-b}\). Thus \(b\ge k_Q/2+(\log_2 n)/4\) suffices on every such input. When \(H=U\bmod QR\), the individual coefficient pairs decouple and are minimized by ordinary rounding. The \(2n\) choices of \(U\) can be tested directly. [Exact unary affine grade and kernel minimum](EXACT_THIN_GAP_RAMIFIED_SEARCH.md#a-single-coefficient-ring-unknown-has-a-closed-form)

There is an exact search between the two bounds. For each integral \(z'=z/2^{\lfloor j/n\rfloor}\) through squared radius \(L=2B_{\rm diag}/4^{\lfloor j/n\rfloor}\), solve \((H-U)u=z-Q/\pi\bmod QR\). Every compatible fiber is a translate of \(\pi^{nk_Q-j}R\). The unary repeated-root decoder minimizes its energy at target \(-U^*z/2\). Taking the best returned pair gives the original affine optimum. There are at most \((2n+1)^{\lfloor L\rfloor}\) probes since an integer vector has coefficient \(\ell_1\) norm at most its squared norm. Every probe has polynomial bit cost. In particular \(b\ge k_Q/2+\eta\log_2 n\) gives \(L\le n^{1-4\eta}\) and a subexponential bound in \(n\) for any fixed \(0<\eta<1/4\). The shear construction above has fewer than half of the low bits fixed. A separate packing reduction gives unpromised hardness at a maximal identity-prefix depth strictly above half. For square \(Q\), the case of maximal depth exactly \(k_Q/2\), in particular \(H=1+MP\) with \(M=\sqrt Q\) and \(P\) a unit, remains unclassified here for the unpromised affine optimum. [Above-half packing reduction](ABOVE_HALF_FIXED_SOCLE_PACKING.md) [Unary affine decoding with a supplied target](../../SYMMETRIC_INTERSECTION_SEARCH.md#exact-affine-decoding-of-one-tag-including-nonzero-vectors)


## Comparing the two actual first grades at half precision

Write \(\kappa\) for the nonzero homogeneous minimum and \(\nu\) for the socle minimum. The homogeneous diagonal has the explicit first grade
\[
 K_{\rm diag}=2\mu(\pi^{nk_Q-j}R)=2\cdot2^{\lceil2(nk_Q-j)/n\rceil}
      \le 2\cdot4^{k_Q-b}.
\]
The prior identity-prefix algorithm searches discrepancy shells through this bound for the homogeneous minimum. Run the same search on **both syndromes** through \(K_{\rm diag}\). For the zero residual in the homogeneous problem use the displayed nonzero diagonal witness. Other residuals already ensure a nonzero pair. Since \(\kappa\le K_{\rm diag}\), the search always finds \(\kappa\) and a word. It either finds the exact \(\nu\) and a word or certifies \(\nu>K_{\rm diag}\ge\kappa\). This distinguishes both strict inequalities and equality. The number of probes is at most twice
\[
 (2n+1)^{\left\lfloor 2K_{\rm diag}/4^{\lfloor j/n\rfloor}\right\rfloor},
 \qquad 2K_{\rm diag}/4^{\lfloor j/n\rfloor}
              \le 4\cdot4^{k_Q-2b}.
\]
Each takes polynomial bit time. Thus \(b\ge\lfloor k_Q/2\rfloor\) gives deterministic polynomial time, and \(b\ge k_Q/2-O(\log\log n)\) gives quasipolynomial time. If \(2b\ge k_Q+1\), the squared radial limit is at most one. Every nondiagonal word in either class costs at least \(K_{\rm diag}\), while a strictly winning affine word costs less. A strict affine win then occurs exactly when the unary diagonal has a strict win, and in that case \(\kappa/\nu=2\). The ratio follows from the exact unary grade formulas. For \(H=U\bmod QR\) coefficientwise minimization handles the affine class, and the homogeneous first grade is two. [Prior joint discrepancy search for the homogeneous graph](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md#one-track)

For an arbitrary row \(H_1x+H_2y=Q/\pi\bmod Q\), the affine class is empty if both coefficients vanish modulo \(Q\). Otherwise cancel their common \(\pi\)-power locally and use the coefficient of smaller valuation as the unit pivot. The resulting row is \(v-Hu=\sigma\bmod\pi^tR\), where \(t=nk_Q-\min_i v_\pi(H_i)\) and \(\sigma\) is the unique nonzero socle element at precision \(t\). Integer normal forms provide a representative and the inverse of the unit pivot. For \(j=v_\pi(H-U)<t\), all residuals still belong to \(\pi^jR\), and \(K_{\rm diag}=2\cdot2^{\lceil2(t-j)/n\rceil}\). This value gives the same search and probe bound. If \(H=U\bmod\pi^tR\), minimizing at a given \(z=v-Uu\) costs \(\sum_i\lceil z_i^2/2\rceil\), attained by balancing each coefficient between the arms. The unary repeated-root decoder with these separable costs minimizes over \(z=\sigma\bmod\pi^tR\). The homogeneous diagonal has first grade two, so testing the signed axes also gives the exact nonzero homogeneous minimum.

In terms of the target exponent, the arbitrary-affine bound \(L\le n4^{k_Q-2b}\) is \(O(\log n)\) already at \(b\ge k_Q/2+\tfrac14\log_2(n/\log_2(2n))-O(1)\), for a fixed additive constant. For the true-first comparison, the bound \(4\cdot4^{k_Q-2b}\) is \(O(\log n)\) at \(b\ge k_Q/2-\tfrac14\log_2\log_2(2n)-O(1)\). These estimates include both exact coefficient-lift optimization and unsuccessful trials. A separate packing construction gives hardness for the prescribed affine optimum within \(O((\log n)^\delta)\) bits below the first threshold after quasipolynomial padding, for any fixed \(\delta>0\). [Packing construction and padding](ABOVE_HALF_FIXED_SOCLE_PACKING.md)

# Four field lines from three positive edge forms

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(R=O_K\), and write \(q_W(v)=\operatorname{Tr}_{K/\mathbb Q}(Wv\bar v)/n\). Consider a full projective marked lattice \(L\subset K^2\) in a written field chart, with original squared norm
\[
 Q(x,y)=q_A(x)+q_B(y)+q_C(x-y),\qquad A,B,C\in K^+\text{ totally positive}.
\]
The chart can be any one already acquired from the input. Solving for the three weights by rational linear equations on the original Gram, checking equality and testing total positivity take polynomial bit time. In these coordinates the weights, if they exist, are unique by polarization and nondegeneracy of trace.

## An acquired fourth line

Compute the image ideals \(I_1,I_2,I_3\) of \(L\) under \(x,y,x-y\), respectively. Put \(W_1=A,W_2=B,W_3=C\). For \(j=2,3\), compute the positive rational
\[
 r_j=N_K(W_j/W_1)(NI_j/NI_1)^2 .
\]
Test whether \(r_j=c_j^n\) for a positive rational \(c_j\) by integer root extraction in the reduced numerator and denominator. Set \(c_1=1\). Determine all scalars \(t_j\) satisfying \(I_j=t_j I_1\) and \(t_j\bar t_j=c_j W_1/W_j\). Test the corresponding ideal identity and apply the prescribed-generator algorithm on \(I_j/I_1\). Every generator of the prescribed absolute square is a root of unity times one solution, giving at most \(2n\) possibilities. The norm equation shows that the test on \(r_j\) captures every rational scaling with this property. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

Test all pairs for \(t_2+t_3=1\) and for the inclusion \((1,t_2)I_1\subset L\) on an integral basis. On success take a single passing pair. Then
\[
 \mu(L,Q)=\min_{D}\mu(L\cap D,Q),\qquad
 D\in\{x=0,\ y=0,\ x=y,\ y=t_2x\}.
\]
Indeed let \(b=\mu(I_1,q_A)\). If all three readings are nonzero, their costs are at least \(b,c_2b,c_3b\), respectively. The passing line realizes the sum of these lower bounds at \((w,t_2w)\) for any first \(w\) of \((I_1,q_A)\). The three kernels contain every remaining word. This argument retains **at least one** first, including ties. Each intersection is acquired by ordinary integer linear equations and has its original positive unary metric. The acquisition, including unsuccessful trials, costs polynomial bit time in the written chart, degree and original Gram. At most four unary searches are required for a passing binary node. With one such binary node per field-halving stage a recursion has at most \(4^k\) descendants after \(k\) successful levels, in addition to charged chart, terminal and height costs. This assertion supplies a test in a written chart. An arbitrary rank-two basis change can hide that chart. If each unary parent first generates two distinct product branches, a successful level costs at most eight children.

For example let \(I\) be any fractional ideal, \(\alpha\in K^+\) totally positive, and \(g+h=1\) with \(gh\ne0\). Take
\[
 L=\{(x,y): x\in I,\ y\in gI,\ x-y\in hI\},\quad
 (A,B,C)=(\alpha,\alpha/(g\bar g),\alpha/(h\bar h)).
\]
The three images equal the indicated ideals because \((w,gw)\in L\) for every \(w\in I\). The acquisition above finds a passing pair from the resulting lattice and Gram, without \(g,h\) or a first as advice. It applies also when the common unary minimum is large. The earlier half-field circle argument used equal coordinate ideals, a convex decomposition and a pure incumbent. Here three projected ideals can differ, and the fourth line attains a lower bound for words with all three readings nonzero. [Half-field circle construction](HERMITIAN_CIRCLES_FROM_POSITIVE_HALF_FIELD_PACKET_FORMS.md)

## A family where all three kernels lose

Take \(I=R,\alpha=1\), a positive odd integer \(a>1\), and \(g=(1-\zeta^a)/(1-\zeta)\), \(h=1-g=-\zeta(1-\zeta^{a-1})/(1-\zeta)\), with \(2n>a\). All three raw readings \(x,y,x-y\) are integral. One can choose a fixed \(a\) so that for all sufficiently large dyadic \(n\) each of
\[
 \operatorname{GM}(A+B),\quad \operatorname{GM}(A+C),\quad \operatorname{GM}(B+C)
\]
is strictly greater than three. Here \(\operatorname{GM}\) is the geometric mean over the embeddings of \(K\). In particular if two nonzero raw readings have equal absolute square as field elements, the corresponding terms alone cost more than three by AM–GM and the nonzero integral field norm. A zero reading makes the other two equal up to sign. The full minimum is three, realized by \((1,g)\), since three nonzero normalized readings \(x,y/g,(x-y)/h\in R\) cost at least one each. Every first avoids all three kernels and every equality of two raw readings up to a root of unity, even up to an arbitrary scalar of relative absolute square one.

For the geometric-mean assertion put \(S_j=|1-\zeta^j|^2\). The three displayed quantities are the geometric means of
\[
 (S_1+S_a)/S_a,\quad (S_1+S_{a-1})/S_{a-1},\quad
 S_1(S_a+S_{a-1})/(S_a S_{a-1}).
\]
For fixed nonzero \(j\) the geometric mean of \(S_j\) is \(2^{2\gcd(j,2n)/n}\) for sufficiently large \(n\), and tends to one. For fixed positive \(j,k\), the odd-root average of \(\log(S_j+S_k)\) converges as \(n\to\infty\) to its circle integral. Factor out \(S_{\gcd(j,k)}\). The remaining sum of two squared polynomial moduli is continuous and strictly positive on the circle. At every common root removed by the factor, the two geometric sums take the nonzero values \(j/\gcd(j,k), k/\gcd(j,k)\).

As odd \(a\to\infty\), each of the frequency pairs \((1,a),(1,a-1),(a,a-1)\) sends Haar measure on the circle weakly to Haar measure on the two-torus. Every fixed nonconstant Fourier character has zero integral eventually. In each pair the negative part of the logarithm of the sum is bounded by the negative part of the logarithm of one summand, whose distribution is independent of its nonzero frequency and whose logarithm is integrable. Thus truncation gives convergence of all three log integrals to the same limit. With two independent circle angles this limit is
\[
 \int\!\!\int \log(4-2\cos u-2\cos v)\,\frac{du\,dv}{(2\pi)^2}
 =\frac4\pi\int_0^{\pi/2}\!\operatorname{arsinh}(\sin z)\,dz
 \ \ge\ \frac{32}{9\pi}>\log 3 .
\]
The identity follows by taking the one-circle logarithmic average of \(a_0-2\cos v\), which is \(\log[(a_0+\sqrt{a_0^2-4})/2]\) for \(a_0>2\), and using \(a_0=4-2\cos u\). The inequality uses \(\operatorname{arsinh}(v)\ge v-v^3/6\) on \([0,1]\). Taking \(a\) first and then \(n\) proves the strict inequalities. Each finite instance also admits an exact check by field norms. The same strict inequalities exclude the three kernels and all raw equal-modulus pairs even on the full free chart \(R^2\) with these weights. The mixed witness still costs three and every raw reading is integral. On the full chart this argument only bounds the minimum above. These rank-two sources establish the limitation of the three raw kernels. The additional determinant constraints in the canonical two-factor presentation would require a separate verification. [Integral two-by-two objectives](../../HALF_FIELD_PRODUCT_ORDER.md)

## A two-line result at growing normalized minimum

Fix the standard subfield \(K_0=\mathbb Q(\eta)\) where \(\eta=\zeta^8\) has order at least four. Take any unary ideal \(I_0\) of \(K_0\), extend it to \(I=I_0R\), and use the three-edge congruence construction with \(\alpha=1\) and
\[
                 g=1+\zeta+\zeta^2+\zeta^3+\zeta^4,\qquad h=1-g .
\]
Write \(\mu_0=\mu(I_0,q_0)\), where \(q_0\) means the normalized unweighted trace in the relevant field. In the relative power basis \(I=\bigoplus_{j=0}^7\zeta^j I_0\), the trace metric is the orthogonal sum of the eight original metrics. Thus every nonzero packet coefficient costs at least \(\mu_0\). For a word set \(p=x,\ v=y/g,\ w=(x-y)/h\). All belong to \(I\) and \(p=gv+hw\).

Each of \(g,h,1/g,1/h,g/h,h/g\) has at least three nonzero packet coefficients. Indeed \(g,h\) have five and four, and
\[
  1/h=-\zeta^{-1}(1-\zeta)(1+\zeta^4)/(1-\eta),\qquad
  (1-\eta^5)/g=(1-\zeta)\sum_{j=0}^7\zeta^{5j}.
\]
The first expression has four distinct residues modulo eight. The coefficients of the sum on the right of the second expression, before multiplication by \(1-\zeta\), are \(1,\eta^3,\eta,\eta^4,\eta^2,1,\eta^3,\eta\) in order. Adjacent coefficients differ, including at the wrapped boundary where \(1-\eta^2\ne0\). Hence \(1/g\) has eight nonzeros. Finally \(g/h=1/h-1\) and \(h/g=1/g-1\).

If one raw reading vanishes, the other two normalized readings have ratio up to sign among these six elements. If one occupies a single packet, the other occupies at least three. If neither occupies a single packet, there are at least four occupied packets in total. Thus each kernel has minimum at least \(4\mu_0\).

Every nonzero original word of grade **strictly below \(4\mu_0\)** must therefore have precisely one packet in each of \(p,v,w\). The supports of \(gv\) and \(hw\) are translated cyclic intervals of lengths five and four modulo eight. To leave a single packet in their sum the shorter interval must lie inside the longer. Its first index is either the first or the second index of the longer interval. If \(v=\zeta^j b\) with \(b\in I_0\), write \(w=\zeta^j c\) or \(w=\zeta^{j-1}c\) as appropriate, absorbing any \(\eta\)-factor into \(c\). Cancellation at an overlapping index forces \(c=b\). Thus the only possibilities are
\[
         (x,y)=v(1,g)\qquad\text{or}\qquad (x,y)=v(\zeta^4,g).
\]
Both occur, since \(g+h=1\) and \(g+\zeta^{-1}h=\zeta^4\). The full first shell consists of these two types with \(v\) any first of \(I\). Each such \(v\) occupies a single packet. The common grade of the original firsts is \(3\mu_0\). At the embedding \(\zeta=\exp(\pi i/n)\) the three raw absolute values divided by \(|v|\) are \(1,|g|,|h|\), tending to \(1,5,4\). For all sufficiently large \(n\) they are distinct. This excludes every raw equal-modulus pair, including all root-twisted raw diagonals, on this high-minimum family as well.

The determinant scale is bounded independently of \(n\) whenever \(I_0\) has norm one. Indeed \(v,w\) range freely over \(I^2\), as \(g,h\in R\). At each embedding the metric is \(|v|^2+|w|^2+|gv+hw|^2\), with two-dimensional complex determinant \(1+|g|^2+|h|^2\le42\). Thus the squared ordinary determinant scale \((\det G_L)^{1/(2n)}\) is at most \(\sqrt{42}\). Taking canonical \(I_0\) of minimum \(\Omega([K_0:\mathbb Q])\) gives normalized minimum \(\Omega(n)\). [High-minimum canonical ideals](../../IDEAL_CLASS_MINIMUM.md)

The two-line readout persists for every Gram \(Q'\) on that same lattice satisfying \((1-\epsilon)Q\preceq Q'\preceq(1+\epsilon)Q\) with \(0\le\epsilon<1/7\). Its firsts have reference grade below \(4\mu_0\) by comparison with a reference first. Intersect the two displayed lines and their eight possible \(v\)-packet sections with the actual original lattice and solve the inherited unary \(K_0\)-problems. When \(Q'\) retains the full \(K\)-mark, simultaneous rotations identify the eight subproblems on each line, so two suffice. A general rational perturbation still gives at most sixteen ordinary subproblems in degree \(n/8\). In the written edge coordinates, compute \(I=x(L)\) and \(I_0=I\cap K_0\), verify \(I=I_0 R\) and equality with the displayed three-edge source, build its reference Gram, and test the two strict rational matrix inequalities below. No knowledge of \(\mu_0\) or of a first of \(I_0\) enters acquisition.

## A complete small first-shell list under perturbation

Return to the free starting ideal \(I=R\) and the exponents \(a\) passing the three geometric-mean tests. On its three-edge congruence lattice \(Q\) is integer valued. Every first has \(x,y/g,(x-y)/h\in\mu_{2n}\), since the only coefficient-norm-one words of \(R\) are signed powers of \(\zeta\). List the at most \((2n)^2\) pairs \(x=\xi, y=g\eta\) with roots \(\xi,\eta\), and keep those satisfying the third root test. This is the full reference first shell. For any original Gram \(Q'\) on the same written lattice with \((1-\epsilon)Q\preceq Q'\preceq(1+\epsilon)Q\), \(0\le\epsilon<1/7\), this list contains every \(Q'\)-minimum since \(3(1+\epsilon)<4(1-\epsilon)\). Minimizing \(Q'\) on the list returns an actual first. The promise can be recognized without the exponent or a reference as advice by trying the odd residues \(1<a<2n\), testing lattice equality, the three strict field-norm inequalities and the two rational Gram comparisons. Existence of a rational \(\epsilon<1/7\) is equivalently checked by strict positive definiteness of \(Q'-(6/7)Q\) and \((8/7)Q-Q'\). This final test uses the written coordinates, and its cost is polynomial in the input degree and bits.

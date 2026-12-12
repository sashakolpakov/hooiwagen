# Exact saturated coefficient embeddings over dyadic cyclotomic fields

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(F=K^+\). The input is a positive definite rational Gram matrix on a free abelian group \(L\) and its integral isometry \(J\) giving the action of \(\zeta_{2n}\). Let \(r=\operatorname{rank}_R L\). The module may be nonfree. On \(R^m\) use the sum of squares of all power-basis coefficients.

**Theorem.** A classical Las Vegas algorithm produces an \(R\)-linear injection \(f:L\longrightarrow R^{6r}\), a positive integer \(c\), and rational equations of its \(K\)-span \(V\), with
\[
       V\cap R^{6r}=f(L),\qquad
       \|f(x)\|_{\rm coeff}^2=c\,\|x\|_L^2\quad(x\in L).
\]
For fixed \(r\), the expected bit cost and output length are polynomial in the ordinary input length, uniformly in \(n\). Every grade and multiplicity is preserved on the plane. Its equations can subsequently be packed into [one prime check through a binary cutoff](EXACT_GRADE_ONE_CHECK.md). The embedding itself takes no cutoff.

## Recover an integral plane for module membership

Select \(r\) integer basis vectors whose \(J\)-orbits form a rational basis of \(L\otimes\mathbb Q\), greedily testing rank. Express the original generators in the resulting \(K^r\) chart and multiply all coordinates by a common positive integer denominator. This gives a full submodule \(L_0\subset R^r\). Transport the original metric by the inverse coordinate map, including its inverse scaling. These are polynomial-bit rational operations.

The [dual-generator algorithm](DYADIC_GRAPH_LIFT.md) constructs \(U\in K^{r\times r}\) with \(L_0=\{x\in R^r:Ux\in R^r\}\), using only its module-membership construction. Briefly, \(T=L_0^*/R^r\) has order \(D=[R^r:L_0]\), using the ordinary coefficient dual. At each prime a subset of at most \(r\) members of a lattice basis of \(L_0^*\) generates \(T\) locally, since the localization of \(L_0^*\) is free of rank \(r\). Enumerate \(r\)-subsets, compute annihilator ideals of their cokernels, split off the coprime prime-power factors of \((D)\) on which they generate, and combine their rows by CRT. This uses HNF, integral ideal arithmetic and \((rn)^{O(r)}\) polynomial-size operations. The conjugates of these dual generators give the rows of \(U\), since their coefficient evaluations test every scalar rotation. When \(D=1\), take \(U=0\). Thus \(e(x)=(x,Ux)\) belongs to \(R^{2r}\) for \(x\in K^r\) precisely when \(x\in L_0\).

## Four squares in the real dyadic tower

**Lemma.** In \(F_d=\mathbb Q(\xi+\xi^{-1})\), with \(\xi\) primitive of order \(4d\) and \(d\) a power of two, any supplied totally positive \(\delta\in F_d\) admits four field squares computable in unconditional expected polynomial bit time, uniformly in \(d\).

Use the integral basis \(1,T_1,\ldots,T_{d-1}\), where \(T_j=\xi^j+\xi^{-j}\). It suffices that these independent vectors span a full order, which follows from the monic Chebyshev recurrence. The identities \(T_0=2,T_d=0,T_{-j}=T_j,T_{j+2d}=-T_j\) and \(T_iT_j=T_{i+j}+T_{i-j}\) give coefficient bit growth of at most the sum of operand heights plus \(O(\log(2d))\). For \(d>1\) the involution \(\tau\) over \(F_{d/2}\) sends \(T_j\) to \((-1)^jT_j\). Down-extraction on the even basis selects coefficients. For an invariant fraction whose numerator and denominator may not be invariant, first multiply both by the conjugate of the denominator. This costs at most twice the operand height plus \(O(\log(2d))\).

Use Hamilton quaternions, with norm \(N(u)=\sum_{i=0}^3u_i^2\) and reduced trace \(\operatorname{trd}(u)=2u_0\). At \(d=1\) write \(\delta=A/B\) for positive integers. Find four integer squares summing to \(AB\) and divide the four integers by \(B\). The second algorithm of [Pollack and Treviño, *Finding the Four Squares in Lagrange's Theorem*](https://pollack.uga.edu/finding4squares.pdf) has unconditional expected polynomial bit cost, charging polynomial cost for its arithmetic and primality tests.

If \(\delta\in F_{d/2}\), recurse there. Otherwise recurse on \(\delta\tau\delta\) to obtain \(u\) over \(F_{d/2}\) with \(N(u)=\delta\tau\delta\). Put
\[
 h=\delta+\tau\delta+\operatorname{trd}(u)\in F_{d/2}.
\]
At every real embedding the conjugate values \(\delta,\tau\delta\) are positive and distinct, so their sum exceeds \(2\sqrt{\delta\tau\delta}\ge|\operatorname{trd}(u)|\). Hence a second recursive call finds \(v\) with \(N(v)=h\). Direct multiplication gives
\[
             N(\delta+u)=\delta h,\qquad
             N((\delta+u)\bar v/h)=\delta.
\]
To obtain a uniform time bound one needs the following normalization after each call.

### Constructive small representatives

Use the ordinary coefficient Euclidean metric on \(\Lambda=\mathbb Z^{5d}\) in the chosen basis. Write \(\delta=\alpha/\beta\) with integral numerator and denominator of bit height at most \(s\). Set
\[
 Q(z)=\beta\sum_{i=1}^4z_i^2-\alpha z_5^2 ,
\]
with associated bilinear form \(B\). Its signature at every embedding is \((4,1)\), up to sign, and a nonzero isotropic vector has nonzero last coordinate. A known quaternion representation gives an isotropic \(F_d\)-line. Let \(V_0\) be the real coefficient span of this line, of ordinary dimension \(d\), and let \(D_0\) be the ordinary covolume of \(\Lambda\cap V_0\).

Choose a nonzero LLL vector \(x\in\Lambda\cap V_0\) of length at most \(2^{d/4}D_0^{1/d}\). Orthogonally project \(\Lambda\) off \(V_0\). Its image has rank \(4d\) and determinant \(D_0^{-1}\), by completing a basis of the saturated kernel to a unimodular basis of \(\Lambda\). LLL there gives a nonzero projection \(w\) of length at most \(2^dD_0^{-1/(4d)}\). Retain an integral lift \(y\). HNF or SNF gives the kernel and a complement; the projection Gram and its LLL arithmetic are rational and exact. A lift using the complement and the LLL transformation has polynomial bit length.

The integral vector
\[
 z= Q(y)x-2B(x,y)y=Q(w)x-2B(x,w)w
\]
is isotropic. The cancellation uses \(y-w=\lambda x\) for \(\lambda\in F_d\otimes\mathbb R\) and \(Q(x)=0\). If \(z=0\), independence of \(x,y\) over \(F_d\) forces \(Q(y)=B(x,y)=0\). This would give an isotropic plane at a real place. Thus \(z\ne0\).

For the coefficient norm, \(\|ab\|\le4d\|a\|\|b\|\) by the basis product identity. Cauchy–Schwarz now gives
\[
 \|z\|\le3(4d)^3\max(\|\alpha\|,\|\beta\|)\|x\|\|w\|^2 .
\]
The \(d\) integral basis multiples of \(z\) bound the covolume of the next saturated line by \((4d\|z\|)^d\). For the computable integer
\[
 C=3(4d)^4\max(1,\|\alpha\|_1,\|\beta\|_1)2^{3d}
\]
this gives \(D_{\rm next}\le C^d\sqrt{D_0}\). While \(D_0>(2C)^{2d}\), replace the line by this next line. Each replacement decreases the covolume by at least a factor \(2^d\). Squared covolumes are exact Gram determinants. On termination LLL gives a nonzero integral isotropic representative of length at most \(2^{d/4}(2C)^2\). Its first four entries with its fifth as common denominator have projective coefficient bit length at most \(2s+O(d+\log(2d))\). The number of iterations and their bit cost are polynomial in the description of the original point and form. In particular each subsequent line can be presented using the displayed length bound on \(z\), regardless of the size of the chosen lift.

Keep all four integral quaternion numerators over a common **algebraic** denominator throughout recursion. The first child of an input of bit height \(s\) has input height at most \(2s+O(\log(2d))\). Its normalized output has height bounded as above. The second child's input is formed with a fixed number of field products and sums, so its height is \(O(s+d)\) with an absolute constant. Its normalized output and the raw quaternion for the current call also have this order of height. Normalize the current call before returning it, including when its initial answer came from a proper subfield. Along a path there are only \(\log_2 d\) constant-factor height increases. The bit height is consequently polynomial in \(d,s\) everywhere, and the entire tree has at most \(2d-1\) calls. This proves the lemma. [Koprowski's algorithm for general global fields](https://arxiv.org/abs/2111.08558) treats the separate question of representations with the minimum number of squares.

## Exact grading and saturation

Recover the Hermitian matrix \(H\) on \(K^r\) with squared norm \(\operatorname{ct}(x^*Hx)\), where constant coefficient is \(\operatorname{Tr}_{K/\mathbb Q}/n\). Its \((i,j)\)-entry has coefficient of \(\zeta^k\) equal to the transported inner product of \(\zeta^k e_i,e_j\), for standard basis vectors \(e_i,e_j\). Invariance verifies the identity on every pair of coefficient basis vectors. Positive definiteness for the real coefficient space is equivalent to positive definiteness at each conjugate pair of complex places by the decomposition of \(K\otimes\mathbb R\).

Write \(E=e^*e=I+U^*U\) for the Gram of the membership block. Double a positive integer \(\lambda\) until \(\lambda H-E\) is positive definite, testing the ordinary rational Gram by exact elimination. The smallest eigenvalue of a positive definite rational matrix \(G\) is at least \(\det G/\|G\|_{\rm op}^{rn-1}\), and operator norms have row-sum bounds. Thus the bit size and number of doublings are polynomial in the input length.

Hermitian LDL elimination writes \(\lambda H-E=A^*\operatorname{diag}(\delta_1,\ldots,\delta_r)A\), with every \(\delta_i\in F\) totally positive by Sylvester's criterion at each place. Field arithmetic and the pivots have polynomial bit size for fixed \(r\). Apply the lemma with \(d=n/2\). Since \(K=F(i)\), four real field squares give two relative norms by pairing coordinates. Applying the two factors for each pivot to the corresponding row of \(A\) gives \(B\in K^{2r\times r}\) with \(B^*B=\lambda H-E\). Convert to rational power coordinates and choose a positive integer \(D\) clearing the denominators of \(B\). At this final conversion inversion of an integral algebraic denominator costs polynomially many bits by rational linear algebra.

Find integers \(u_1,\ldots,u_4\) with \(\sum_j u_j^2=D^2-1\), using zeros if \(D=1\). Put \(a=u_1+i u_2\), \(b=u_3+i u_4\) in \(R\), and let \(W\) be the block diagonal matrix of \(r\) copies of
\[
 T=\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix}.
\]
The classical complex matrix representation of the quaternion norm gives \(T^*T=(a\bar a+b\bar b)I_2\). Hence \(W^*W=(D^2-1)I_{2r}\). [Keith Conrad, *Quaternion Algebras*, §2](https://kconrad.math.uconn.edu/blurbs/ringtheory/quaternionalg.pdf#page=5)

Three blocks of \(2r\) tracks define the map on \(K^r\).
\[
 f(x)=\big(e(x),We(x),DBx\big)\in K^{6r}.
\]
Every integral value of this map has \(x\in L_0\) by its first block. Every \(x\in L_0\) has integral image since \(L_0\subset R^r\). The map is injective and realizes the full integral intersection of its plane. Its Hermitian Gram is exactly
\[
   E+e^*W^*We+D^2B^*B=D^2(E+B^*B)=D^2\lambda H.
\]
Thus \(c=D^2\lambda\). Compute the span equations by linear algebra over \(K\). The inverse is projection to the first \(r\) entries followed by the inverse coordinate chart. The original chart scaling has already been incorporated in \(H\), so \(c\) refers to squared energies of the original input.

For the degenerate conductor \(n=1\), the action is \(-1\) and \(R=\mathbb Z\). Use the original integral coordinates as the first \(r\)-entry membership block, rational LDL, and four unpaired rational squares per pivot. Using four separate copies \(u_j e\) for the integer padding in this real case gives at most \(9r\) tracks.

## Alternative normalization with a rational denominator for integral targets

For integral totally positive \(a\), one can bound a *rational* denominator independently of \(a\). Start with a known representation \(x=P/D\) of \(a\) by four squares. Here \(P\) is an integral field four-tuple and \(D\) is any nonzero integral field element. Put \(k=4d\), concatenate all \(k\) rational coefficients of \(x\) as a vector \(v\), and apply ordinary LLL to
\[
 \{(q/N,qv-p):q\in\mathbb Z,\ p\in\mathbb Z^k\},\qquad N=(2^k64d)^{k+1}.
\]
Its determinant is \(1/N\). A first LLL vector has length at most \(2^{k/4}N^{-1/(k+1)}<1/(32d)\), so \(q\neq0\), and after a sign change \(1\le q<N\). Regard the four coefficient blocks of \(p\) as integral field elements. Since \(|\sigma T_j|\le2\), every \(|\sigma(qx_j-p_j)|<1/8\). If all four errors vanish, return \(p/q\). Otherwise take \(Q_0(X,Y)=\sum X_j^2-aY^2\) and form the integral isotropic vector
\[
 (P',D')=Q_0(p,q)(P,D)-2B_0((P,D),(p,q))(p,q).
\]
Its last component is \(D'=D\sum_j(p_j-qx_j)^2\). The sum is strictly positive and smaller than \(1/16\) at every real embedding. Thus \(0<|N_{F_d/\mathbb Q}D'|<16^{-d}|N_{F_d/\mathbb Q}D|\). Repeat with \(P',D'\) until exact. At every step \(|\sigma D|\) decreases and \(|\sigma P_j|\le |\sigma D|\sqrt{\sigma a}\). Orthogonality of the cosine basis under normalized trace gives \(\|w\|_{\rm coeff}\le\max_\sigma|\sigma w|\), so all coefficient bit sizes are polynomially bounded. Each LLL input can be rebuilt by exact rational division in polynomial time.

For general \(\delta=\alpha/\beta\), first multiply the known representation by \(\beta\) to represent \(a=\alpha\beta=\delta\beta^2\). Apply the integral procedure, then return its numerators \(p\) with common algebraic denominator \(q\beta\). Since \(p/q\) represents \(a\), numerator bit height is at most \(\log_2 N +\tfrac12\log_2\max_\sigma|\sigma a|+O(1)\). The normalized projective bit height is therefore at most \(s+O(d^2+d\log(2d))\). This yields a second proof of polynomial bit growth in the tower with one simultaneous-approximation LLL per normalization iteration.

The exact quartic replay represents \(4+\zeta_{16}+\zeta_{16}^{-1}\) through both quadratic layers. It also tests normalization of a second representation whose rational denominator has 1,339 bits. One LLL reflection reduces the algebraic denominator norm from 5,353 to 482 bits before the algorithm returns an exact rational denominator. The rational leaves use exhaustive integer four-square search. [PARI/GP replay](../code/experiments/dyadic_four_squares.gp)

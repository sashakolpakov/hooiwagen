# Product-ray centers computed from all coefficients of the multiplier

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\), \(\pi=1-\zeta_{2n}\), \(Q=n^2\), \(e=n\log_2Q\), and \(B=2nQ\). The graph is \(y\equiv Hx\bmod QR\), with squared energy \(q_0(x)+q_0(y)\) in the ordinary coefficient metric. Work at the unique dyadic completion \(\widehat R\), where \(v_\pi(2)=n\). A prefix fixes \(U=H+c\) at a unit \(U_0\) modulo a rational power of two, with \(c=0\) or \(1\). Take \(U_0=1+2\zeta_{2n}\), or any integral unit at two whose multiplication operator in the coefficient metric has bounded norm independently of \(n\).

A center is \(p_0(H)=b f(U)\) with \(b\in K^\times\) prescribed, \(K=\mathbb Q R\). Its \(n\) ordinary coefficient functions can be arbitrary rational functions of the \(n\) ordinary coefficients of \(U\), with dyadically integral coefficients and unit denominators on the given prefix. Require \(f(U)\) to be a unit of \(\widehat R\) there. This includes integral polynomial maps, linear coordinate readouts, Galois conjugation, and circuits with divisions by field elements that are units on the prefix. Multiplication by such an element is an invertible integral matrix over \(\mathbb Z_2\), so its inverse has regular ordinary coordinates. The center may use every remaining digit of \(U\). The bank of functions, subfields \(E\) and factors \(b\) is fixed conditional on the named prefix and any independent randomness. No bound on the degrees of the functions enters the counting argument.

For \(a=v_\pi(x)<e\), call a nonzero word a hit if, for some \(\theta\in E\otimes\mathbb Q_2\),
\[
                  x(y+cx)\equiv b f(U)\theta\pmod{\pi^{e+a}}.          \tag{1}
\]
All fields in the bank are subfields of \(K\) with degrees at most \(O(\log n)\); the bank has size \(2^{O(\log^2 n)}\). The multiplier is uniform above the prefix.

* Given \(U\equiv U_0\bmod4R\), the probability of any hit through \(B\) is at most \(n^{-n/3+o(n)}\).
* Put \(m=\max(3,\lfloor\sqrt{\log_2 n}\rfloor)\). Above the same \(U\equiv U_0\bmod4R\) prefix, the probability is at most \(n^{-n/2+o(n)}\) for sufficiently large \(n\). The estimate still holds if the bank is chosen after reading \(U\bmod 2^{4m}R\). It is uniform on every such disc above the original prefix.

Every graph has a nonzero word through \(B\). The \((n+1)^{2n}\) points of the integer cube \([0,n]^{2n}\) occupy at most \(Q^n=n^{2n}\) graph cosets, and their differences have the stated cost. With the complementary probability the bank therefore misses every shortest word. The single-field-variable derivative test uses two arms. Here several integral arms control the ordinary Jacobian of a genuinely multivariate center. [Single-variable adaptive rays](HOLOMORPHIC_PRODUCT_RAYS_IN_A_DYADIC_GRAPH.md#rays-computed-from-the-higher-digits-of-the-multiplier) · [Fixed local rays and physical valuation counts](FIXED_LOCAL_PRODUCT_RAY_BANKS.md)

## Physical arms and their derivatives

Write \(z=y+cx\), so \(z\equiv Ux\bmod Q\). Then \(x\notin QR\) for every affordable nonzero word at \(n>2\), and \(v_\pi(z)=a\). Besides \(v_\infty=x\), use \(v_j=z+2jU_0x\) for integers \(0\le j<m-1\). All these arms have valuation \(a\), since \(U+2jU_0\) is a unit, and \(q_0(v_j)\le C m^2 B\) for an absolute \(C\) when \(U_0=1+2\zeta_{2n}\). Their product congruences are
\[
 xz\equiv a_i(U)v_i^2\pmod{\pi^{e+a}},\qquad
 a_\infty(U)=U,\qquad a_j(U)=U/(U+2jU_0)^2 .
\]
They follow by substituting the graph congruence before squaring. Every error contains \(Q\) times an arm of valuation at least \(a\), or \(Q^2\). Thus a fixed \(v_i=\pi^a u\) makes (1) a restriction on \(A_i(U)=a_i(U)/f(U)\) modulo \(\pi^{e-a}\). If the valuation of \(b\theta\) cannot equal \(2a\), there are no hits. Otherwise the allowed values are one fixed coset of the image of the \(E\)-units. In particular, modulo \(2^h\) with \(h=\lfloor(e-a)/n\rfloor\), this coset has at most \(2^{h d}\) elements, \(d=[E:\mathbb Q]\).

Use \(\widehat R\simeq\mathbb Z_2^n\) in the coefficient basis. At a fixed center \(V\) of an ordinary coefficient disc, normalize tangent input by writing the differential argument as \(Vw\), and normalize each output by its unit value at \(V\). Put \(Dw=f(V)^{-1}df_V(Vw)\). The \(i\)-th normalized Jacobian is \(M_{\lambda_i(V)}-D\), where \(M_b\) means multiplication by \(b\) and
\[
       \lambda_\infty(V)=1,\qquad
       \lambda_j(V)=1-\frac{2V}{V+2jU_0}.
\]
All the changes of coordinates for these normalizations are integral and invertible at two.

The field-valued functions \(\lambda_i(V)\) can be replaced by ordinary scalar shifts on every disc above the prefix. Put \(M=M_{V/U_0}\equiv I\bmod4\). For \(b'=2j\), write \(J_{b'}=I-2M(M+b'I)^{-1}-D\) for the normalized Jacobian and \(J_\infty=I-D\). Define the matrix pencil
\[
 P(b')=(M+b'I)J_{b'}=b'(I-D)-M(I+D).
\]
The polynomial on the right can also be evaluated at \(-1\), giving \(P(-1)=-2L\) with \(L=I+((M-I)/2)(I+D)\equiv I\bmod2\). Thus \(L\) is unimodular. Subtracting \(P(-1)\) gives the identity
\[
 (b'+1)^{-1}P(b')L^{-1}=(I-D)L^{-1}-\frac{2}{b'+1}I .
\]
For all our even \(b'\), \(M+b'I\) and \(b'+1\) are units. The actual Jacobians are therefore integrally equivalent to the scalar shifts of a single matrix \(\widetilde D=(I-D)L^{-1}\), with shifts \(\lambda_\infty'=0\), \(\lambda_j'=2/(2j+1)\). This calculation allows an arbitrary integral \(D\), including one that does not commute with multiplication by \(V\).

## A rank bound for shifted ordinary Jacobians

Let \(D\) be any \(n\)-by-\(n\) matrix over \(\mathbb Z_2\) and \(\lambda_1,\ldots,\lambda_m\) distinct \(2\)-adic integers. Choose an integer \(s>\max_i\sum_{j\ne i}v_2(\lambda_i-\lambda_j)\). For each \(i\), let \(L_i\subseteq\mathbb Z_2^n\) be the saturated span of the right Smith basis vectors of \(D-\lambda_i I\) whose diagonal entries are divisible by \(2^s\), including zero entries. The sum of the \(L_i\) is direct over \(\mathbb Q_2\).

Indeed, in an integral relation \(\sum_i w_i=0\), \(w_i\in L_i\), apply \(\prod_{j\ne i}(D-\lambda_j I)\). Every other summand vanishes modulo \(2^s\). The surviving summand is \(\prod_{j\ne i}(\lambda_i-\lambda_j)w_i\bmod 2^s\). Thus \(2\mid w_i\) for every \(i\). Saturation permits division by two and repetition. Every integral relation vanishes, and clearing denominators handles rational ones. For some \(i\) there are therefore \(\rho\ge n(1-1/m)\) right Smith directions with elementary-divisor valuation at most \(s-1\). The number of such directions is unchanged by perturbing the matrix by a multiple of \(2^s\), since its reduction modulo \(2^s\) determines all Smith exponents below \(s\).

For three arms take \(j=0,1,\infty\). The scalar shifts \(2,2/3,0\) have pairwise difference valuations \(2,1,1\), so \(s=4\) suffices. Partition the original modulus-four prefix into its modulus-sixteen discs and condition on any one lift \(V\). The rank bound applies to this disc with \(\rho\ge2n/3\), even if \(V\) has large ordinary coefficients. Each physical arm still uses the original sparse \(U_0\).

For \(m\) arms condition on any disc of precision \(4m\) above \(U_0\bmod4R\). For finite \(i\ne j\), the scalar shifts differ by an element of valuation \(2+v_2(i-j)\), and their differences from the shift at infinity have valuation one. For each finite \(j\) the sum is \(1+2(m-2)+v_2(j!(m-2-j)!)<3m\). At infinity it is \(m-1\). Hence \(s=3m\) suffices uniformly on every conditioned disc.

## Conditional probability on the good directions

On a disc \(V+2^p\mathbb Z_2^n\), every regular integral vector-valued rational map \(A\) as above satisfies, for \(u,v\) in the disc,
\[
 A(u)-A(v)-dA_V(u-v)\ \in\
       2^{p+k}\mathbb Z_2^n,\qquad k=\min_i v_2(u_i-v_i).
\]
To see this, expand about \(V\). Unit denominators have convergent integral Taylor coefficients on the disc. In the difference of any monomial of total degree at least two, factor one coordinate difference and at least one further coordinate from \(u-V\) or \(v-V\). Integral invertible linear changes before and after the map preserve this containment.

Take the good \(i\) above and condition further on the \(n-\rho\) complementary right Smith coordinates. On the remaining \(\rho\) coordinates, the valuation of the linear change is at most \(k+s-1\), whereas the Taylor error has valuation at least \(k+p\). We use \(p=4=s\) for three arms and \(p=4m\ge s\) for growing \(m\). Two inputs with equal images modulo \(2^h\) must therefore agree in all retained coordinates modulo \(2^{h-s+1}\). A named image value has conditional probability at most
\[
                   2^{-\rho\max(0,h-s+1-p)}.                           \tag{2}
\]
Use Haar measure on the disc, then reduce to the original finite graph modulus. The chosen arm depends on the center function and the conditioned disc, and is fixed throughout this probability estimate. The complementary coordinates may be averaged out after applying (2).

## Counting all words through the cap

Let \(D_0=2^{\lfloor a/n\rfloor}\). Then \(Q/(2D_0)\le2^h\le Q/D_0\). For fixed \(a\) and a fixed arm \(v_i\), combining (2) with its at most \(2^{hd}\) target residues bounds the hit probability by
\[
                  2^{O((p+s)n)}(D_0/Q)^{\rho-d}
\]
for \(\rho>d\). Also \(D_0\mid v_i\) coefficientwise and \(D_0\le C m\sqrt{nQ}\). Counting integral coefficient points in the ball for \(v_i/D_0\), by disjoint unit cubes and the ball volume bound, gives at most \([C(1+m\sqrt Q/D_0)]^n\) arms at that valuation. Distinct graph words can contribute to the same arm; this count is a union bound for the existence of any word.

For \(D_0\le\sqrt Q\) the product is at most
\[
        2^{O((p+s)n)}(Cm)^n Q^{\,n/2-\rho+d}
\]
since \(\rho-d-n\le0\). For \(D_0>\sqrt Q\) it is at most
\[
        2^{O((p+s)n)}(Cm)^{2n}(n/Q)^{(\rho-d)/2}.
\]
Sum over at most \(e\) valuations and all bank entries. At \(Q=n^2\), \(m=3\), both bounds are \(n^{-n/3+o(n)}\). At \(m=\max(3,\lfloor\sqrt{\log_2n}\rfloor)\), \(2^{O(mn)}m^{O(n)}=n^{o(n)}\) and \(\rho\ge n(1-1/m)\), giving the second probability bound. The estimates are uniform in the coefficients of the regular maps.

This obstruction includes computations mixing all embeddings through the ordinary integral coordinates. It also permits \(t\) further bits of arbitrary adaptive branching among regular banks by taking the union over the at most \(2^t\) possible transcripts before conditioning on any of their answers. At \(t=o(n\log n)\) the leading probability exponents are unchanged. Divisions by nonunits and unrestricted extraction of binary digits can violate the Taylor estimate. The result gives a family of inputs on which regular centers miss the whole affordable ball. Acquisition using more general access to the higher digits or a different invariant remains open.

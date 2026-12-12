# Optimizing Gaussian projections of a two-track dyadic module

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta)\) with \(\zeta\) of order \(2n\), \(R=\mathbb Z[\zeta]\), \(\pi=1-\zeta\), and \(i=\zeta^{n/2}\). Let \(q_0\) be squared coefficient norm. A written integer basis specifies a full \(R\)-module \(2^kR^2\subseteq L\subseteq R^2\), with squared minimum \(\mu\) for \(q_0(x)+q_0(y)\). The exponent of \(R^2/L\) supplies the smallest \(2^k\) by Smith form. The input length \(\beta\) includes the embedded basis.

For a relative rotation \(0\le j<n\) and a nonzero Gaussian row \(a,b\in\mathbb Z[i]\), write \(f(x,y)=a x+b\zeta^j y\) and \(S=|a|^2+|b|^2\). Define the size of its projected ball by

\[
   N_f(B)=\#\{t\in f(L):q_0(t)\le SB\}.
\]

There is a deterministic exact SVP algorithm with bit cost

\[
           \operatorname{poly}(\beta,n)\left(1+\min_{j,a,b}N_f(\mu)\right).
           \tag{1}
\]

Each projection counted has an integral lift to \(L\). Its cheapest lift can exceed the cap. Both the row and a cap are acquired from the input. Rational Gaussian rows give the same optimum after clearing denominators. Previous searches priced a supplied determinant row, optimized the population of real-arm orientations, or used Gauss reduction on a scalar prefix. Here the two tracks are \(R\)-valued, both Gaussian coefficients can vary independently, and a polynomial catalogue and a polynomial-delay decoder suffice. [Determinant readings](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) · [Real-arm orientation and population](REAL_GLUE_CARRY_SEARCH.md) · [Scalar-prefix algorithm](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md)

## A catalogue valid at every budget

Divide a common Gaussian divisor from \(a,b\). Its squared similarity occurs in both the image norm and \(S\), so \(N_f(B)\) is preserved. For a primitive row, \(f(R^2)=R\). Thus \(2^kR\subseteq f(L)\subseteq R\), and total ramification gives \(f(L)=\pi^{h_f}R\), \(0\le h_f\le nk\).

For every \(j\) and \(0\le h\le nk\), form the rank-four integer lattice

\[
  D_{j,h}=\{(a,b)\in\mathbb Z[i]^2:
               a x+b\zeta^j y\in\pi^hR\text{ for every }(x,y)\in L\}.
\]

It suffices to impose these linear conditions on the input basis. Use integer normal forms, with \(\pi^hR=2^{\lfloor h/n\rfloor}\pi^{h\bmod n}R\). Intersect with each of the three nonzero residue pairs modulo \(1+i\). In each nonempty translate a four-dimensional Euclidean CVP finds a least \(S\). Keep the least of the returned rows, omitting the level if all three translates are empty. The row is primitive. Any common nonunit Gaussian divisor would be coprime to \(1+i\), and division would preserve the inclusion and the selected residue pair while strictly reducing \(S\). The congruence bases and returned rows have polynomial bit length. For instance, \(D_{j,h}\) contains \(2^{\lceil h/n\rceil}\mathbb Z[i]^2\), and its intersection with the zero residue pair contains twice that lattice.

Compare an arbitrary primitive \(f\) with the row kept at \(h=h_f\). The latter has no larger \(S\), and its image is contained in \(f(L)\). Its value of \(N(B)\) is therefore no larger for **every** \(B\ge0\). At most \(n(nk+1)\) rows suffice for the minimum in (1).

## Ordering projections and solving a whole fiber

Rotate the second track first, so the row reads \(a x+b y\), and put \(v=(-b,a)^{\mathsf T}\). Bézout over \(\mathbb Z[i]\) gives \(\ker(f|_{R^2})=Rv\). Compute \(A=\{z:vz\in L\}\) by integer normal form. It lies between \(2^kR\) and \(R\), so \(A=\pi^uR\), with \(u=\log_2[R:A]\). For \(t\in f(L)\), the same normal form gives a lift \(w_t\in L\). Every lift is \(w_t+vz\), \(z\in A\), and its squared physical length is

\[
       \frac{q_0(t)}{S}
         +S\,q_0\!\left(z+\frac{v^*w_t}{S}\right).
         \tag{2}
\]

Indeed, the matrix with rows \((a,b)\) and \((-\bar b,\bar a)\) has orthogonal columns of squared length \(S\). The repeated-root ideal decoder solves the rational-target closest-vector problem in (2) in polynomial bit time. At \(t=0\) set \(w_0=0\) and use the nonzero minimum of \(A\). This gives an incumbent with a source witness. [Unary affine and nonzero decoder](../../manuscript/src/dyadic-decoding/ramified.tex)

Enumerate \(P=f(L)=\pi^{h_f}R\) in order of \(q_0(t)\). In \(P=2^s\pi^uR\), \(0\le u<n\), each prescribed coordinate parity of \(2^{-s}t\) restricts \(t_i\) to one arithmetic progression. With an additional integer interval on \(t_i\), round to the cheapest allowed member or mark the parity infeasible. The repeated-root recursion then returns the cheapest word in any coordinate box and its cost. Start with \(|t_i|\le\lfloor\sqrt{SB_0}\rfloor\) on each coordinate, where \(B_0\) is the zero-fiber incumbent. Keep each feasible box in a heap keyed by its minimum. On removing a minimizing vector, partition the other points of its box by the first differing coordinate and the direction of the difference. These at most \(2n\) disjoint boxes can each be priced in polynomial time. Ties may be resolved arbitrarily. Key bit lengths and the logarithm of the heap size are polynomial in the written data since all coordinates lie in the initial finite box.

Stop when the next projected lower bound \(q_0(t)/S\) reaches the best physical cost or the heap is empty. Formula (2) proves that the returned word is shortest. Every processed projection has lower bound at most \(\mu\). While the incumbent is larger, an as-yet unpriced minimizing fiber has lower bound at most \(\mu\). Run the catalogue searches in round-robin order, one heap extraction and its fiber calculation per active row per round. The first completed search gives (1), including all failed boxes, zero, ties and the work on other rows. Thus \(N_f(\mu)=2^{O(\log^2 n)}\) for even one row suffices. A simpler sufficient bound is \(\mu S/2^{\lfloor2h_f/n\rfloor}=O(\log n)\), by \(\pi^{h_f}R\subseteq(1+i)^{\lfloor2h_f/n\rfloor}R\) and enumeration of sparse signed-unit sums.

## Rows from a supplied subfield

For a named row \(a,b\in O_E\) in a standard dyadic cyclotomic subfield \(E\subseteq K\) of degree \(d\ge2\), write \(C=(a,b)O_E\) and \(\gamma=a\bar a+b\bar b\). With the same track rotation, its image is \(C R\,\pi^h\) and its kernel parameters along \(v=(-b,a)^{\mathsf T}\) form \(C^{-1}R\,\pi^u\) for \(0\le h,u\le nk\). These equalities follow by sandwiching between the respective image and kernel of \(R^2\) and their \(2^k\)-multiples. They include nonprincipal \(C\). For \(q_\alpha(z)=\operatorname{Tr}_{K/\mathbb Q}(\alpha z\bar z)/n\), (2) becomes \(q_{1/\gamma}(t)+q_\gamma(z+v^*w_t/\gamma)\).

Both scalar terms have an exact \(2^{O(d)}\operatorname{poly}(\beta,\text{written row and target bits})\) affine decoder on their indicated ideal. Put \(g=n/d,\ Y=\zeta^g\). For an ideal \(D R\,\pi^m\) extended from an \(E\)-ideal \(D\) and modified at two, absorb \((1-Y)^{\lfloor m/g\rfloor}\) into \(D\), leaving \(0\le m'<g\). The equality \(\pi^gR=(1-Y)R\) follows from total ramification. In the \(g\) coefficient blocks over \(E\), the weight \(\alpha\in E\) gives a direct sum of the same \(d\)-dimensional form. Each block of \(D R\) has a bit in \(D/(1-Y)D\simeq\mathbb F_2\), with the two affine costs obtained by dimension-\(d\) CVP. The allowed bits for \(\pi^{m'}D R\) form the length-\(g\) repeated-root code of exponent \(m'\), since multiplication by \(\zeta\) cyclically permutes the blocks modulo \((1-Y)D R\). Binary merges finish the calculation. The homogeneous zero fiber uses a nonzero flag, with dimension-\(d\) SVP for a zero-coset leaf. This prices a supplied subfield row's fibers. The budget-independent polynomial catalogue in (1) uses Gaussian rows. [Ramified block transfer](../../RAMIFIED_BLOCK_TRANSFER.md) · [Within-block metrics](../../manuscript/src/dyadic-decoding/fixed-rank.tex)

## A local obstruction on the same two physical tracks

For every sufficiently large dyadic \(n\) there exist literal binary slopes \(S_0\in R\) with \(v_\pi(S_0)=1\) such that \(L=\{(x,y):y=S_0x\bmod 4nR\}\) has \(\mu>n/32\). Here \(4n\) is dyadic. The binary-distance proof gives such slopes with positive constant probability and proves the bound on this integral graph. [Binary slopes and true minima](HALVING_AND_BINARY_TRELLIS.md)

For any nonzero row over \(K\), clear a common denominator and absorb the rotation in its second coefficient. Put \(J=(a,b)R\). Its image is

\[
       (a+bS_0,\ 4n b)R=J\pi^h .
\]

Away from two \(4n\) is a unit. At \(\pi\), compare \(v_\pi(a+bS_0)\) with \(\min(v_\pi(a),v_\pi(b))\). Unless \(v_\pi(a/b)=1\), the two summands have distinct valuations and \(h\le1\). The two axes also give \(h\le1\). If \(a/b\) belongs to any proper subfield of \(K\) up to a root of unity, its valuation is a multiple of a ramification index at least two. Thus all those rows have \(h\le1\), at every coefficient height.

There is a second implication for full-field rows. Put \(F=K^+\) and \(\lambda=\pi\bar\pi=\pi+\bar\pi\), a uniformizer of \(F\) above two. If \(h>1\), then \(z=a/b\) has \(v_\pi(z)=1\). At that place \(1+z\bar z\) equals \(1+\lambda\) modulo \(\lambda^2\), which is outside the local norm group of \(K/F\). Indeed an integral local unit has the form \(A+B\pi\) with \(A,B\in O_F\) locally and \(A\equiv1\bmod\lambda\), since \(R=O_F[\pi]\). Its norm is \(A^2+\lambda B(A+B)\equiv1\bmod\lambda^2\), using the residue field \(\mathbb F_2\). Every \(1+\lambda^2 t\) is a norm, by solving \(u+u^2=\lambda t\) by Hensel lifting and taking \(N(1+\pi u)\). A norm of valuation zero comes from a unit. [Earlier dyadic norm calculation](SERRE_SCALAR_CERTIFICATE_CEILING.md)

Every nonzero element of a proper subfield \(F_0\subsetneq F\) is a local norm here. Its local units are \(1\bmod\lambda^2\) by total ramification. The real dyadic Galois group is cyclic, so \(F_0\) is the maximal real subfield at a lower conductor. A uniformizer there is the norm of \(1-\zeta_{\rm lower}\). For \(F_0=\mathbb Q\) use \(2=N(1+i)\). Consequently \(\gamma=b\bar b(1+z\bar z)\) cannot be made an element of any proper real subfield by multiplication by \(c\bar c\), \(c\in K^\times\), when \(h>1\). This restricts the exact kernel weight even after changing the scalar chart on its line.

For every row with \(h\le1\), choose either nonzero coefficient \(c\) from \(a,b\). The image contains \((1+i)cR\). Every binary coefficient word \(u\) therefore supplies a distinct projection with

\[
               q_{1/\gamma}((1+i)c\,u)\le2q_0(u),
\]

by the pointwise inequality \(|\sigma c|^2\le\sigma\gamma\). Words of weight \(\lfloor n/128\rfloor\) give \(\exp(\Omega(n))\) actual projections with lower bound strictly below \(\mu\), simultaneously for every such row. More generally the image contains \((1+i)^{\lceil2h/n\rceil}cR\). All binary words of weight at most \(\lfloor\mu/2^{\lceil2h/n\rceil}\rfloor\) supply distinct projections through \(\mu\). A bound \(2^{O(\log^2 n)}\) on their number forces that weight bound to be \(O(\log n)\), by the binomial coefficient bound. Thus \(2^{\lceil2h/n\rceil}=\Omega(n/\log n)\) is necessary for that one-sided cost on these graphs. This leaves open rejection of entire sets of projected values using their joint completion costs, and unrestricted optimization of the full-degree weighted kernel.

## A primitive minimum in a supplied exact projector

The coefficient-space projector can be given explicitly, together with the guarantee that **every** minimum lies in its image and has a \(\pi\)-primitive first arm. Exact SVP for arbitrary fixed marked rank \(r\) reduces to this promised problem on \(2r\)-track graphs by at most \(n/2\) oracle calls. The graph modulus is dyadic and its multiplier is zero modulo \(2R\). A vector of \(R^r\) is \(\pi\)-primitive here if at least one coordinate is a unit at the dyadic prime. For \(r=1\) its first residue is then the specified bit one.

**Computing the valuation preimages.** For a full coefficient lattice \(L\subseteq R^s\), let \(A_t\subseteq(R/\pi^{m_t}R)^s\) be a supplied submodule at any chosen precision \(m_t\). Write \(\widetilde A_t\) for its integral inverse image. The source words of common ambient valuation \(t\) whose divided vector lands in \(A_t\) form

\[
 M_t\setminus (M_t\cap\pi^{t+1}R^s),\qquad M_t=L\cap\pi^t\widetilde A_t .
\]

Normal forms supply at most \(2^s-1\) affine translates of the second lattice, with one integral representative of each. For a coefficient cap \(B\ge1\), it suffices to take \(0\le t\le(n/2)\log_2 B\): a nonzero coordinate has absolute norm at least \(2^t\) and at most \(B^{n/2}\) by AM–GM. This gives polynomial bit cost at fixed \(s\) and written precisions. On a graph \(y=Hx\bmod\pi^K\) with \(H=0\bmod\pi\), if \(x\) has ambient valuation \(t<K\), the divided word already satisfies \(y'=Hx'\bmod\pi^{K-t}\) with \(x'\) primitive. Testing this degraded graph precision accepts every such word. The following reduction concerns the global grade even with a full-precision projector.

**Making the starting module odd at two.** The coefficient reduction sends the input to an integral \(R\)-module \(J\subset R^r\) with squared coefficient norm, preserving shortest-vector answers. Choose \(r\) columns from an integer basis of \(J\) giving a basis of \(J/\pi J\simeq\mathbb F_2^r\), and put them in the \(K\)-matrix \(T\). These columns generate \(J\) locally at \(\pi\) by Nakayama. Hence \(T\) is invertible, \(T^{-1}J\) contains \(R^r\), and \(d=[T^{-1}J:R^r]\) is odd. Then \(I=dT^{-1}J\subseteq R^r\) has odd index and \(J=(T/d)I\). HNF computes these data. In unary rank one can instead write \(J=\pi^t I\) directly with \(I\) an integral ideal of odd index. [Coefficient reduction and decoder](../../COEFFICIENT_REDUCTION.md)

For \(0\le j<n/2\), put \(M_j=\pi^j T/d\). Its image on \(I\) is \(\pi^jJ\). Each shortest word of \(J\) lies outside \((1+i)J=\pi^{n/2}J\) since division by \(1+i\) halves its squared cost. Let \(j_*\) be the largest \(j\) for which \(\pi^jJ\) contains a shortest word of \(J\). Every minimizer \(M_{j_*}x\) on this branch is shortest in \(J\), and \(x\notin\pi I\). As \(I\) has odd index, \(I\cap\pi R^r=\pi I\), so \(x\) is primitive in the ambient coordinates. The algorithm tries all \(j\). [Earlier ramified-layer reduction](../../RAMIFIED_ROUTE.md)

**Preserving grades and primitivity simultaneously.** For a given \(j\), choose a basis cap \(B_j\ge1\) on the positive integer grades \(q_j(x)=q_0(M_jx)\), \(x\in I\). From the rational coefficient matrix of \(M_j^{-1}\) compute an integer \(L_j\ge\max(1,\|M_j^{-1}\|_{\rm op})\), for instance by rounding up its Frobenius norm. Choose a multiple \(c\) of \(2d\) at least \(16L_j(B_j+1)\) and set \(V=1_r+cM_j\), with \(1_r\) the identity matrix. Then \(V\equiv1_r\bmod2R\), and for every \(x\),

\[
 \left|c^{-2}q_0(Vx)-q_j(x)\right|
 \le \epsilon q_j(x),\qquad \epsilon=2L_j/c+(L_j/c)^2 .
\]

This follows by expanding \(q_0(M_jx+x/c)\). In particular \(V\) is invertible, \(I'=VI\) is integral of odd index, and \(\epsilon(2B_j+1)<1\). Since distinct integer grades differ by at least one, every minimum of \(I'\) decodes to a \(q_j\)-minimum by \(V^{-1}\). At \(j_*\) each such vector in \(I'\) remains primitive since \(V=1_r\bmod\pi\). Matrix powers, index computations, rational inverses and both caps have polynomial bit length since \(j<n/2\).

**An even multiplier and its exact projector.** Set \(D=[R^r:I']\). The fixed-rank check construction gives \(U\in D^{-1}\operatorname{Mat}_r(R)\) with \(X\in I'\) iff \(UX\in R^r\) for \(X\in R^r\). Use a positive basis cap \(B'\) for \(I'\), put \(C=rn\), choose an even \(a\ge16C(B'+2)\) of polynomial bit length, and set \(K_0=1+a^2\), \(\Delta=2aC+C^2\), \(T_0=K_0(B'+1/2)\). Take a dyadic \(Q>D(1+a+C)\sqrt{T_0}\) of polynomial bit length using integer comparisons. Round the coefficients of \(QU\) to nearest **even** integers to obtain \(A\), and put

\[
        H=a1_r+A,\qquad E=A-QU,\qquad \rho=H-QU .
\]

The coefficient operator norm of \(E\) is at most \(C\). For \(X\in I'\) the intended lift is \((X,\rho X)\) and its squared cost differs from \(K_0q_0(X)\) by at most \(\Delta q_0(X)\). Conversely, for any graph word \((X,Y)\) of cost below \(T_0\), put \(Z=(HX-Y)/Q\). Then

\[
        \|UX-Z\|=\|Y-\rho X\|/Q
             <(1+a+C)\sqrt{T_0}/Q<1/D .
\]

As \(UX-Z\in D^{-1}R^r\), it vanishes. Thus \(X\in I'\) and \(Y=\rho X\). The choice \(\Delta(B'+2)<K_0/4\) places all intended grades through \(B'\) below \(T_0\), the higher ones above it, and orders any two distinct source grades through that cap correctly. Every graph minimum therefore comes from a minimum of \(I'\). These are the separation estimates of the graph compiler with an even rounding prescription. [Graph check construction and energy bounds](../../DYADIC_GRAPH_LIFT.md)

The matrix \(\rho=H-QU\) is integral at \(\pi\) as \(D\) is odd. It is congruent to \(H\bmod Q\) there and to zero modulo two. With \(W=\binom{1_r}{\rho}\) the explicitly supplied matrix

\[
                P=W(1_r+\rho^*\rho)^{-1}W^*
\]

is an exactly Hermitian idempotent on \(K^{2r}\). The inverse exists by positivity at each embedding, and is integral at \(\pi\) since \(1_r+\rho^*\rho\) is the identity there modulo \(\pi\). All coefficients of \(P\) have odd denominators and polynomial bit length. Its reduction modulo \(Q\) projects onto the graph of \(H\). It fixes every graph minimum on every branch. At \(j_*\) every minimum also has primitive first arm.

Run the promised solver on each branch, clocking it at its stated worst-case promised running time on inputs of that size. Discard timeouts and malformed outputs. For an output \((X,Y)\), verify \(0\ne X\in I'\), \(Y=\rho X\), and the decoded \(M_jV^{-1}X\in J\) by exact arithmetic. Reprice the decoded words in the source and take the least. Arbitrary behavior on the other branches can contribute only verified source words. Success on \(j_*\) supplies a shortest one, so bounded-error success needs only the probability for that branch. The construction supplies both an exact preimage representative and the entire winning field subspace. Determining its cheapest nonzero integral lift still suffices to solve the unrestricted marked problem.

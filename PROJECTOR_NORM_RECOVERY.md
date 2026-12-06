# Recovering higher-rank vectors from a Hermitian value

Let \(K=\mathbb Q(\zeta_{2n})\), \(M=K^+\), \(R=O_K\), \(O=O_M\), and \(d=[M:\mathbb Q]=n/2\), with dyadic \(n\ge2\). Let \(L\) be a projective \(R\)-module of fixed rank \(r\ge2\) with positive definite Hermitian form \(H\) at every embedding. An invariant rational input Gram and its scalar action determine \(H\) through the normalized trace pairing. Use the convention that \(H\) is linear in its second argument. Put
\[
     \nu=\langle H(x,x):x\in L\rangle_O,\qquad
     \kappa=(N_M\nu)^{1/d},\qquad
     q(x)=\operatorname{Tr}_{M/\mathbb Q}H(x,x)/d.
\]
Here \(N_M\) is the absolute element or ideal norm. Given a totally positive \(b\in M\), use \(m_b=(N_M b)^{1/d}\). The following bounded-error quantum algorithms list all \(x\in L\) with \(H(x,x)=b\) in \(n^{O_{r,c}(\log n)}\operatorname{poly}(\beta)\) time, where \(\beta\) includes the supplied value.

* In every fixed rank, the projector algorithm suffices when \(m_b\le c\kappa\), for any fixed \(c<\sqrt{r/(r-1)}\).
* At rank two, homogeneous binary forms suffice for any fixed \(c<\sqrt e\) in the same inequality.

For an unknown value both algorithms list every nonzero vector through a supplied \(B\le c\kappa\) in their respective ranges. The supplied-value statements allow arbitrarily large arithmetic mean at the indicated geometric mean. These promises compare against the value ideal of the input module.

## The Hermitian pairing and its dyadic denominator

For every \(x,y\in L\) and \(s\in R\), quadratic expansion gives \(\operatorname{Tr}_{K/M}(sH(x,y))\in\nu\). Consequently \(H(L,L)\subseteq\nu\mathfrak D^{-1}\), where \(\mathfrak D\) is the different of \(R/O\). The basis \(1,\zeta\) of \(R\) over \(O\), with \(\zeta=\zeta_{2n}\), gives \(\mathfrak D=(\zeta-\zeta^{-1})R\). This equals \(\mathfrak p R\) for \(\mathfrak p=(2-\zeta-\zeta^{-1})O\), of absolute norm two. Indeed \(1-\zeta\) and \(1+\zeta\) generate the same unique prime of \(R\) over two. Thus \(N_K\mathfrak D=4\). Both inclusions
\[
 \nu R\ \subseteq\ \langle H(L,L)\rangle_R\ \subseteq\ \nu\mathfrak p^{-1}R
\]
hold for nonfree modules as well. The first uses the diagonal pairings.

The second inclusion can be sharp. On \(R^2\) put \(t=(\zeta-\zeta^{-1})^{-1}\) and take the Hermitian matrix with both diagonal entries \(n\) and upper right entry \(t\). It is positive definite since \(|\tau t|\le1/(2\sin(\pi/n))<n\). Its values lie in \(O\), and \(\operatorname{Tr}_{K/M}(\zeta t)=1\) gives \(1\in\nu\) by polarization. Its pairing ideal is exactly \(\mathfrak D^{-1}\). The projector of the first basis vector has upper row \((1,t/n)\) and lower row zero, exhibiting the denominator beyond its value \(b=n\). Multiplying the form by two gives an integral rational Gram and preserves the ratio of the pairing ideal to the value ideal.

## One list of orthogonal projectors

Write \(V=L\otimes_R K\), \(E=\operatorname{End}_R(L)\), and \(A^\dagger\) for the \(H\)-adjoint. Define the \(O\)-lattice and its \(R\)-span
\[
   E_0=\{A\in E:A=A^\dagger,\ \operatorname{tr}_K A=0\},\qquad U=R E_0.
\]
Here \(\operatorname{tr}_K\) denotes matrix trace over \(K\). Adjoint and trace are rational linear operations. An integral basis of \(E\) is obtained by imposing commutation with the scalar action on endomorphisms of the given integer lattice. Integral kernels compute \(E_0\), and HNF applied to its scalar multiples computes \(U\). Its \(K\)-span is the entire trace-free endomorphism space. In fact each trace-free matrix \(A\) decomposes as \((A+A^\dagger)/2+i(A-A^\dagger)/(2i)\), and both selfadjoint parts have some nonzero integer multiple in \(E_0\). This argument takes place over the field. The integral lattice used in the decoder is exactly \(R E_0\).

Use the real inner product
\[
 (A,B)_{\rm F}=\frac1n\operatorname{Tr}_{K/\mathbb Q}\operatorname{tr}_K(A^\dagger B).
\]
This is positive definite and its Gram on \(U\) is integral. Indeed \(A^\dagger,B\in E\) there, \(\operatorname{tr}_K(A^\dagger B)\in R\) by localization of the projective module, and normalized trace takes integer values on the cyclotomic power basis. Every nonzero integer sublattice of \(U\) therefore has normalized determinant at least one. Normalized determinant here is Euclidean covolume to the reciprocal of integer rank.

Set \(\mathfrak a=\nu\mathfrak p^{-1}/(b)\), an ideal of \(O\). A solution gives the orthogonal projector
\[
       P_x(v)=xH(x,v)/b\in\mathfrak a E,\qquad
       P_x^2=P_x=P_x^\dagger,\qquad \operatorname{tr}_K P_x=1.
\]
At every complex embedding its eigenvalues are \(1,0,\ldots,0\), so \(\|P_x-\mathrm{Id}/r\|_{\rm F}=\sqrt{1-1/r}\). Solve rational linear equations on an integer basis of \(\mathfrak a E\) for any selfadjoint \(P_0\) with trace one. Failure excludes the supplied value. Differences of such solutions lie in \(\mathfrak a E_0\): at every prime of \(O\) a local generator of \(\mathfrak a\) is fixed by the adjoint, and division identifies the two homogeneous lattices. This equality includes the dyadic localization. Thus all candidate differences are in \(\mathfrak a U\).

Multiplication by \(\zeta\) is an isometry of \(\mathfrak a U\). The rational span \(W\) of its first canonical filtration term is therefore \(K\)-linear. Localization gives \((\mathfrak a U)\cap W=\mathfrak a(U\cap W)\). For a \(K\)-space of dimension \(s\), multiplication of its lattice by \(\mathfrak a\) scales covolume by \((N_M\mathfrak a)^{2s}\), including for a nonprincipal fractional ideal. Taking the \(ns\)-th root yields
\[
   \operatorname{nd}_{\min}(\mathfrak a U)
     =(N_M\mathfrak a)^{1/d}\operatorname{nd}_{\min}(U)
     \ge 2^{-1/d}\kappa/m_b.
\]
Equality follows by using the same \(K\)-linear subspace calculation for the first term of \(U\) in the reverse comparison. For fixed \(c<\sqrt{r/(r-1)}\) choose \(\gamma>1\) with \(\gamma c\sqrt{1-1/r}<1\). In sufficiently large degrees the guaranteed list radius of \(\mathfrak a U\) exceeds \(\sqrt{1-1/r}\). Decode at \(\mathrm{Id}/r-P_0\), add \(P_0\), and test adjoint, trace and idempotence exactly. Each retained matrix has a \(K\)-line as its image, and the list contains the line of every solution. On a particular input the computed \(\operatorname{nd}_{\min}(U)\) can also certify this line search at a larger \(m_b\). The auxiliary ring rank is \(r^2-1\). Clearing rational Gram denominators scales both lengths and normalized determinants alike. [Radius decoder and canonical filtration](PUBLISHED_BOUNDARY.md)

## A larger interval for two coordinates

Write \(g(C)\) for the squared normalized determinant of a Hermitian module \(C\) in its normalized trace metric. On any saturated \(K\)-submodule \(C\subseteq L\) of rank \(s\), let \(\Delta_C\) be the product of the Hermitian Gram determinant in a \(K\)-basis and the relative norm to \(M\) of the coefficient ideal of \(\bigwedge^s C\) in that basis. It is basis independent and \(g(C)=(N_M\Delta_C)^{1/(ds)}\), by the determinant of an orthonormal coefficient chart. Localizing the bound on the pairings and taking determinants gives \(\Delta_C R\subseteq(\nu\mathfrak p^{-1}R)^s\). Hence \(g(C)\ge2^{-1/d}\kappa\). In particular the same lower bound holds for \(\operatorname{nd}_{\min}(L)^2\), because the first term is saturated and its rational span is \(K\)-linear. On replacing \(H\) by \(H/b\) the bound becomes \(2^{-1/d}\kappa/m_b\).

At rank two form the coefficient module \(\mathcal M=\operatorname{Sym}^k(L^\vee)\) of homogeneous binary forms with the averaged Bombieri metric induced by \(H/b\). Put \(A_k=(\prod_{j=0}^k\binom{k}{j})^{1/(k+1)}\). Its determinant obeys \(\operatorname{nd}(\mathcal M)^2=g(L,H/b)^{-k}/A_k\), and \(A_k^{1/k}\to\sqrt e\). This follows by multiplying the pseudo-basis coefficient ideals and taking the mean of the binary entropy function on \([0,1]\). For fixed \(c<\sqrt e\), choose fixed \(k\) with \(A_k^{1/k}>c\). At all sufficiently large \(d\), \(\operatorname{nd}(\mathcal M)<1\). [Binary-form metric and determinant](BINARY_FORM_DESCENT.md#why-such-a-form-can-be-found)

Compute the first canonical filtration term \(S\) of \(\mathcal M\). It is semistable and \(\operatorname{nd}(S)\le\operatorname{nd}(\mathcal M)\). A vector of value \(b\) has \(H(x,x)/b=1\) at every embedding, so evaluation at \(x\) has local operator norm at most one by the binomial formula. If evaluation on \(S\) is nonzero, its image is a nonzero integral ideal of \(R\). The quotient lattice by the evaluation kernel has normalized determinant at most \(\operatorname{nd}(S)\), by covolume multiplicativity and semistability. Evaluation contracts its covolume, contradicting the image's normalized determinant of at least one. Every member of \(S\) therefore vanishes at every solution. Factor any nonzero member to find at most \(k\) projective lines, including the direction at infinity when it is a root. This construction uses fixed auxiliary ring rank \(k+1\).

## Returning the vectors and acquiring the scalar

For a returned line write \(C=L\cap Kw=Iw\) by saturation, with \(I\) a fractional \(R\)-ideal. The value ideal on it is \(H(w,w)N_{K/M}I\). Indeed in each real localization \(I\) is principal over the semilocal ring above it, so the ideal generated by \(t\bar t\) for \(t\in I\) is \(N_{K/M}I\). This line value ideal is contained in \(\nu\). The prescribed rank-one value is \(h=b/H(w,w)\). Reject a nonintegral relative cofactor ideal. Its norm \(X_0\) is at most \((m_b/\kappa)^d\le c^d\). In both ranges above \(c<\sqrt3\), so cubic Frobenius completion with any fixed \(1<\gamma<3/c^2\) returns all representations on the line. Multiply by \(w\) and check \(H(x,x)=b\) and membership in the original lattice. [Prescribed rank-one recovery](FROBENIUS_NORM_COMPLETION.md)

For completeness the scalar acquisition needed by these ranges uses ordinary Laguerre polynomials. On polynomials of degree at most \(k\), put coefficients of \(z^j\) in \((\nu R)^{-j}\) and use the norm with \(L_j(kz/B)\) orthonormal at each embedding. Its moment Gram is rational because the moments of the weight \(e^{-t}\) are factorials. The leading coefficients give normalized determinant \((B/(k\kappa))^{k/2}(\prod_{j=0}^k j!)^{1/(k+1)}\). For a positive \(b\in\nu\) of mean at most \(B\), the geometric mean of the local evaluation norms is at most \(\sqrt{k+1}e^{k/2}\) by \(|L_j(t)|\le e^{t/2}\) for \(t\ge0\). This bound also follows from the diagonal matrix coefficient of the unitary displacement operator. If evaluation on the first canonical term is nonzero, its quotient has one complex dimension at each conjugate pair. Its normalized determinant scales to that of its image by at most this geometric mean, whereas the image is an integral ideal. Stirling's formula shows that the product of the evaluation bound with the module determinant is below one for fixed sufficiently large \(k\) whenever \(B\le c\kappa\) and \(c<\sqrt e\). Thus any nonzero polynomial in that first term contains all eligible scalars among its at most \(k\) roots. Check field, ideal membership, positivity and the trace cap before applying the prescribed-value algorithm. [Laguerre displacement matrix elements](https://arxiv.org/pdf/quant-ph/0402024#page=4)

For the finitely many degrees below a fixed cutoff use direct LLL and exact ellipsoid enumeration in integer dimension \(nr\). With an unknown value every nonzero squared length is at least \(\kappa\) by AM–GM. With a prescribed \(b\), use \(H/b\), giving lower bound \(\kappa/m_b\) and squared search radius one, even if \(q(x)\) in the input metric is large. In both cases the ratio of squared radius to the lower bound is at most \(c\). LLL bounds its successive Gram–Schmidt lengths below by \(2^{-(nr-1)/2}\) times the minimum length. This gives a constant-size search tree at fixed degree and rank, independently of coefficient heights. All other auxiliary module ranks, polynomial degrees and numbers of decoder outputs are bounded in terms of \(r,c\). Integer linear algebra, fixed-degree coefficient constructions and number-field factorization have polynomial bit cost on these inputs. The rank-one calls and the first-term and radius algorithms give the claimed total time.

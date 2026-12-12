There is a polynomial-query reduction from exact primitive-coset
decision to primitive-coset search, preserving the cyclotomic ring and
never increasing module rank. The mathematical argument has passed
independent architect review; it is not a Lean-verified implementation.
It does not construct the decision oracle or prove the full exact-SVP
algorithm. Its purpose is to remove the separate recovery obligation
from a possible exact tensor/SOS value algorithm.

Let \(L=\mathbb Z^D\), \(D=rn\), \(J^n=-1\), and let \(G\)
be a positive integral \(J\)-invariant Gram matrix. Put
\(K=(1-J)L\), \(C=\delta+K\ne K\), and assume
\(\lambda_1(K,G)^2>B\ge1\). The decision oracle answers whether
\(C\) contains a point of energy at most \(B\); it is available
uniformly for every input in this class, including nonfree modules,
with a prescribed cutoff on every call.

Use covectors \(\ell=e_i\) and \(\ell=e_i+e_j\), \(i<j\),
and form the positive semidefinite integral invariant quadratic forms

\[
F_\ell(x)=\sum_{b=0}^{n-1}(\ell^{\mathsf T}J^b x)^2.
\]

There are \(p=D(D+1)/2\) forms. With
\(T=\operatorname{tr}(G^{-1})\), every \(q_G(x)\le B\) satisfies
\(F_\ell(x)\le2nTB\). Fix an order of the forms, and set

\[
H=1+\lceil2nTB\rceil,\quad A=H^p,\quad
R=\sum_{s=0}^{p-1}H^s F_{\ell_s},\quad G_*=AG+R,
\quad B_*=A(B+1)-1.
\]

Here \(R\) denotes either its quadratic form or Gram matrix.
All coefficients have polynomial bit length. On \(q_G\le B\),
\(0\le R<A\); everywhere \(R\ge0\). Therefore
\(\lambda_1(K,G_*)^2\ge A(B+1)>B_*\). The new decision problem
is promised and is positive exactly when the original problem is.
In the positive case, binary search below \(B_*\) gives the exact
coset minimum \(E_*\). Every minimizer of \(G_*\) in \(C\)
is an original minimizer, and

\[
E_*=Am+R_*,\qquad m=\min_C q_G,
\quad 0\le R_*<A.
\]

The base-\(H\) digits of \(R_*\) recover every
\(F_{\ell_s}(v_*)\), for one common minimizing profile. Recover
the entire integer matrix

\[
\Gamma=\sum_{b<n}J^bv_*v_*^{\mathsf T}(J^{\mathsf T})^b
\]

from its diagonal and
\(2\Gamma_{ij}=F_{e_i+e_j}-F_{e_i}-F_{e_j}\).
Every surviving minimum of \(G_*\) has this same matrix.
Its rational range is \(\operatorname{span}_{\mathbb Q}
\{J^b v_*:b<n\}\), of dimension exactly \(n\), by irreducibility
of \(X^n+1\). Thus integer kernels construct the saturated
rank-one module \(L_1=L\cap\operatorname{range}_{\mathbb Q}\Gamma\).

The intersection \(C\cap L_1\) is a computable primitive coset of
\(\pi L_1\). Indeed \(L_1\cap\pi L=\pi L_1\): dividing a
point in the intersection by \(\pi\) stays in its rational
\(K\)-line and in \(L\). An integer linear system finds a coset
representative. The inherited \(G_*\) remains integral; its kernel
minimum is still greater than \(B_*\).

Identify \(L_1\) with a fractional ideal \(I\subset K\) using a
cyclic rational basis. Choose a known nonzero \(w\in\operatorname{range}\Gamma\),
let \(P=[w,Jw,\ldots,J^{n-1}w]\), and compute a rational left
inverse \(N\), so \(NP=1\). Then
\(\Gamma_K=N\Gamma N^{\mathsf T}\). In the coefficient
basis, this is the multiplication matrix of \(s=x_*\bar x_*\):
the columns of multiplication by \(x_*\) are \(J^bx_*\), and
its transpose is multiplication by \(\bar x_*\). The first column
therefore recovers \(s\). No generator of \(I\) is assumed.

Factor the integral ideal

\[
\mathfrak D=(s)(I\bar I)^{-1}
 =\mathfrak A_{x_*}\bar{\mathfrak A}_{x_*},\qquad
\mathfrak A_x=(x)I^{-1}.
\]

Quantum integer factorization and finite-field/ideal arithmetic provide
this factorization in polynomial time. Since \(x_*\) is primitive,
\(\mathfrak D\) has no prime above two. Every \(G_*\)-minimizer
remaining in this line has the same \(s\) and hence the same
\(\mathfrak D\).

Maintain \(\mathfrak J=I\mathfrak A\) containing at least one
such minimizer, starting with \(\mathfrak A=R\). For each prime
\(\mathfrak p^e\Vert\mathfrak D\), use binary search and the
decision oracle at threshold \(E_*\) to maximize
\(0\le a\le e\) while retaining a minimum in
\(\mathfrak J\mathfrak p^a\cap C\); then replace
\(\mathfrak J\) by that subideal. These remain valid primitive
queries: the ideals have odd index locally at \(\pi\), so their
intersection with \(C\) is a computable nonzero primitive coset,
and their \(\pi\)-kernels are sublattices of the original kernel.

At the end some surviving minimum \(x\) generates \(\mathfrak J\).
For if its exponent at any processed prime were larger than the chosen
exponent, that same \(x\) would contradict maximality at that step.
No other prime can occur because
\(\mathfrak A_x\bar{\mathfrak A}_x=\mathfrak D\).
Consequently \(\mathfrak J\bar{\mathfrak J}=sR\), and the
norm-prescribed generator algorithm supplies a generator \(y\) with
\(y\bar y=s\). It has the same profile, energy, and primitive
residue. Mapping back produces the required original shortest coset
point, which is checked exactly.

The number of oracle calls and all intermediate bit lengths are
polynomial in the original input length. Ideal products stay bounded
by \(\mathfrak D\); oracle ranks are first \(r\), then one;
all fields are unchanged. Bounded-error decision calls and arithmetic
can be amplified over this polynomial work budget. This is a
mathematical algorithmic reduction, not a Lean-verified implementation.

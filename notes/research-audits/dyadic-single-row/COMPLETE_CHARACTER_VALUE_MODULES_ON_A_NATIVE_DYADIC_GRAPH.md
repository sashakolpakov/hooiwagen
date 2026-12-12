# Actual character values on every homogeneous native dyadic graph

Alexander Kolpakov · 9 December 2026

Let \(O=\mathbb Z[\zeta_{2n}]\) have dyadic degree \(n\ge2\), with field \(K\) and Galois group \(G\). Give \(H\in O\) and an ordinary binary integer \(Q=2^k\). Consider the entire graph lattice
\[
 \Gamma=\{(x,y)\in O^2:y-Hx\in QO\}.
\]
Supply \(P\) distinct pairs of nonnegative exponent vectors on \(G\), with physical characters and degrees
\[
 N_i(x,y)=\prod_{\sigma\in G}\sigma(x)^{a_{i,\sigma}}\sigma(y)^{b_{i,\sigma}},
 \qquad d_i=\sum_\sigma (a_{i,\sigma}+b_{i,\sigma}),\qquad m=\max_i d_i .
\]
Use \(0^0=1\). In deterministic classical bit time \(\operatorname{poly}(n,P,m+1,\beta)\) one can compute the exact \(O\)-span \(V(\Gamma)\) of their simultaneous value vectors, its bilinear integer-valued coefficient dual, and a polynomial list of **actual graph pairs** whose values generate it. Here \(\beta\) counts the written graph, bank and binary heights. With \(P,m\le 2^{O(\log^2 n)}\) the cost is strict quasipolynomial times \(\operatorname{poly}(\beta)\). A constant bank alone is immediate.

The unary theorem supplies actual value generators at arbitrary binary heights. The earlier unit-order theorem supplies finite-ring multiplication and module closure on one prescribed unit stratum. Here all graph strata, including both nonunit arms and axes, are acquired from \(H,Q\). The output concerns the entire graph. It does not assert existence of a vanishing relation on its first shell or compute a shortest word. [Deterministic unary value modules](DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) · [Unit-order value modules](../global-unconditional-audit-2026-12-06/DYADIC_UNIT_ORDER_VALUE_MODULES.md)

## A known submodule with actual generators

Let \(V_0=V(O^2)\). Apply the unary theorem separately to the distinct first-arm and second-arm characters. Duplicate each resulting value coordinate according to its original row index. Let \(S_x,S_y\subset O\) be the two lists of actual inputs. The coordinatewise product of the two lists of value vectors over \(S_x\times S_y\) generates \(V_0\), by bilinearity and independence of the input arms. In particular every pair \((Qx,Qy)\), \(x\in S_x,\ y\in S_y\), belongs to \(\Gamma\). Their values generate
\[
 E_0=\operatorname{diag}(Q^{d_i})V_0\ \subseteq V(\Gamma)\ \subseteq V_0 .
\]
At every odd rational prime \(p\), the source scaling \((x,y)\mapsto (Qx,Qy)\) is a bijection on the completed source \(O_p^2\). Original integral inputs are dense there and submodules of the finite-rank completion are closed. Thus \((E_0)_p=(V_0)_p\), even if the two arms have different column degrees.

Put \(D=m!n^m\). Then \(D O^P\subset V_0\). Indeed substitute independent ordinary power-basis coordinates for \(x\) and \(y\) into any bilinear-dual coefficient combination. Newton differences clear its ordinary coefficients by \(m!\) in total degree. Each of the two inverse Fourier changes has denominator \(n\); the combined degree remains \(m\), giving denominator \(n^m\). The *paired* monomials are distinct, so each original coefficient becomes integral after multiplication by \(D\). Full rank and biduality give the inclusion, allowing repeated subcharacters on either arm. In particular \(Q^mD O^P\subset E_0\).

Let \(\pi=1-\zeta_{2n}\) and \(e=v_\pi(Q)=nk\). At two it is enough to compute the complete value span modulo \(\pi^T\) for
\[
 T=me+n v_2(D).
\]
For \(m\ge1\) we have \(T\ge e\). If \(Q=1\), the Cartesian list already solves the problem. Otherwise work in \(A=O/(\pi^T)\), where all Galois automorphisms act. Reduced tuples satisfying the graph equation modulo \(\pi^e\) are exactly the images of original graph pairs. Indeed arbitrary integral lifts of both entries satisfy \(y-Hx\in(\pi^e)=QO\) because \(T\ge e\).

## All valuation cases

Write \(u=\min(e,v_\pi(H))\), taking \(u=e\) if \(H=0\). For \(x,y\in A\), use the truncated valuations \(i,j\in\{0,\ldots,T\}\). An entry of valuation \(T\) is zero. There are two cases.

* If \(i+u\ge e\), the exact condition is \(j\ge e\). For each allowed \(i,j\), all tuples are \((\pi^i t,\pi^j t')\) for independent \(t,t'\in A^\times\). Interpret \(\pi^T=0\). This includes both axes and the simultaneous zero.
* If \(i+u<e\), the condition forces \(j=i+u<e\). Put \(h=H/\pi^u\), a dyadic unit. The tuples are precisely
\[
       (x,y)=(\pi^i t,\pi^j h\,t\,w),\qquad
       t\in A^\times,\quad w\in 1+\pi^{e-j} A .
\]
Indeed after writing \(y=\pi^j t'\), the congruence is \(t'\equiv h t\bmod\pi^{e-j}\). Division is by units at this step. Lifting representatives in \(A^\times\) proves the description also when an arm has fewer remaining digits than the ambient precision.

In the first case take the base tuple \((\pi^i,\pi^j)\) and the two independent coordinate-unit actions. In the second take \((\pi^i,\pi^j h)\) and the actions \((t,t),(1,w)\). The image of each action under the bank multiplies every value coordinate. The residue field is \(\mathbb F_2\), so generators of the full unit group are \(1+\pi^\ell\) for \(1\le\ell<T\). Starting this list at a depth \(v\ge1\) generates \(1+\pi^v A\), since each nonzero consecutive principal-unit quotient has order two. At depth \(T\) the subgroup is trivial. These statements use no dyadic logarithm.

For each nonempty stratum start at its actual base tuple in \(A^2\). From each retained tuple try multiplication by each prescribed action generator. Keep a new tuple exactly when its value lies outside the current \(A\)-span; the initial value is inserted even if zero. If it is zero, every value on its orbit is zero. Upon exhausting the queue the span is stable under the action generators and contains the whole orbit by multiplicativity. Every retained vector is an evaluation on its recorded tuple. Ordinary additive normal forms with scalar multiplication by an \(O\)-basis implement these module tests. The additive group \(A^P\) has order \(2^{TP}\), so at most \(1+TP\) tuples are retained per stratum. Inverse actions are generated by positive powers in the finite unit groups.

There are at most \((T+1)^2\) strata, each with at most \(2T\) action generators. Thus \(O((T+1)^3(1+TP))\) membership tests and action applications include all rejections. Sum the resulting local modules. Lift the retained tuples to integral representatives modulo \((\pi^T)\) by HNF. They are actual graph pairs by the lifting argument above. Their global values together with the initial scaled Cartesian list generate \(V(\Gamma)\). At two this follows from the finite computation and \(\pi^T O_2^P\subset(E_0)_2\); at every odd prime the initial list already suffices. Compute the bilinear dual of their span by HNF.

Here \(T=O(nm(\log(2Q)+\log(2nm)))\). The ideal \((\pi^T)\) has ordinary index \(2^T\), so reduced ordinary representatives have \(O(T+1)\) bits per entry. Global powering, degree-\(m\) evaluation and HNF act on inputs of polynomial height, with an absolute exponent of \(\beta\). If \(H\) is given only modulo \(Q\), any integral lift yields the same lattice. Changing that lift can change representatives for the second parametrization but leaves the represented strata unchanged.

# Stable quadratic addresses for cyclotomic root orbits

Let an integral positive lattice \(L\) have a written isometric mark \(J\) with \(J^n=-1\), where \(n\ge2\) is a power of two. Write \(R=\mathbb Z[J]\), let \(r\) be the ring rank, and put \(q(x)=\langle x,x\rangle\). There is an input-computable homogeneous quadratic function \(M:L\to\mathbb Z/n\mathbb Z\) with
\[
                  M(Jx)=M(x)+q(x)\pmod n.                         \tag{1}
\]
Consequently **one fixed nonzero address \(M(x)=1\bmod n\) selects exactly one opposite pair from every root orbit at every odd grade**. At the prescribed even grade \(n/8\) on a canonical unary source, a single explicit nonzero interval selects one orbit of \(J^8\) from each full root orbit. Its normalized parity is one. Both conclusions use the original physical grade. The previously established additive section instead uses a dyadic valuation, a pivot and selected linear digits. [Affine representatives on primitive strata](ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md) · [Prescribed positive shell](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md)

## Computing the quadratic function in a written basis

Put \(\pi=1-J\). Choose \(u_1,\ldots,u_r\in L\) whose images are a basis of \(L/\pi L\) over \(\mathbb F_2\); Smith normal form gives such lifts. The completion of \(R\) at two is the discrete valuation ring with uniformizer \(\pi\). The local module is free of rank \(r\), and Nakayama's lemma shows that these lifts form a local module basis. Therefore the ordinary square matrix \(V\) with columns \(J^j u_a\), \(0\le j<n\), has odd determinant in an integral basis of \(L\). The columns can have a nontrivial global index.

Let \(P_j=V E_j V^{-1}\), where \(E_j\) retains the \(r\) columns with exponent \(j\). These rational projectors preserve the lattice over \(\mathbb Z_2\), sum to the identity and satisfy \(JP_jJ^{-1}=P_{j+1\bmod n}\), including at the signed wrap. Define
\[
    t_j(x)=\langle P_jx,x\rangle,\qquad M(x)=\sum_{j=0}^{n-1}j\,t_j(x)\pmod n.
\]
The rational \(t_j\) have odd denominators. They sum to \(q(x)\), and rotation permutes them cyclically by isometry. The difference of the two moments in (1), before reduction, is \(q(x)-nt_{n-1}(x)\). For the canonical coefficient chart one may simply take \(t_j(x)=x_j^2\), since the ideal equals the ordinary power-basis lattice locally at two. Oblique projectors on a general input also give (1).

All operations have polynomial bit cost in the written input, including at a binary-large grade. There are \(rn\) ordinary columns, powers through \(J^{n-1}\) have polynomial bit length, and determinant and inverse computations preserve a polynomial bit bound. One may invert \(V\) directly modulo \(n\). Evaluating the moment only requires the coordinates of a candidate word modulo \(nL\). For a rational Gram, clearing one common positive denominator gives the same minimizing words; the grades and congruences refer to this integral choice of scale.

## Nested conditions on one shell

For a positive grade \(g\), put \(h=\gcd(g,n)\) and \(d=n/h\). Use the least nonnegative representative of \(M\) and write \(M=s+hu\), \(0\le s<h\), \(0\le u<d\). Equation (1) fixes \(s\) along each root orbit and adds the odd unit \(g/h\) to \(u\bmod d\) when \(d>1\). For each divisor \(e\mid d\), prescribe
\[
              M(x)\bmod (he)\ \in [(e-1)h,eh).                     \tag{2}
\]
At successive dyadic \(e\) these sets are nested. For every positive-grade root orbit, (2) selects exactly one \(\langle J^e\rangle\)-orbit, of size \(2n/e\). Indeed it sets \(u=-1\bmod e\), and the full root orbit is free. Thus the selected word count divided by \(2n/e\) equals the original orbit count as an **integer**. Any fixed value of \(u\bmod e\) gives the same integer. If \(n\mid g\), then \(d=1\) and this moment supplies no phase distinction.

For odd \(g\) one can prescribe \(M=1\bmod n\) at every odd grade at once. For \(n\ge8\) and \(g=n/8\), take instead \(M\in[g,2g)\bmod n\). Here \(d=8\), so each root orbit contributes \(2n/8\) physical words. On every canonical unary source the quotient at this explicit interval is odd. At \(n\ge16\) the same statement holds after requiring \(x\in\pi^{n/4-1}I\), by the level-two result for the same physical grade. The nonzero interval is a condition on a quadratic residue of the word. [Zero digits at the prescribed grade](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md)

Two moments \(M,M'\) computed from different choices of lifts satisfy \((M'-M)(Jx)=(M'-M)(x)\bmod n\). More generally adding any integral mark-invariant quadratic form to a moment preserves (1). At a fixed grade all readings on one orbit lie on the same simultaneous translate by \((g,\ldots,g)\bmod n\). A joint address therefore checks the relative invariant readings as well as one phase. Equation (1) computes the phase multiplicities and the nested conditions (2); it gives no prescribed value of a general difference \(M'-M\) on an unknown winning orbit. Even after the entire nesting, every original orbit at that grade is still represented. Extracting an original word, or dividing a word population according to a further invariant, needs information about the actual lattice.

## Two exact checks

In \(R=\mathbb Z[X]/(X^8+1)\), take \(L=R^2\), \(q(x,y)=q_0(x+(1+X)y)+q_0(y)\), and use the index-\(3^8\) frame \((1,0),(X,3)\). For \(w=(0,1)\), the two nonzero contributions are \(t_0=10/3\) and \(t_1=-1/3\). They sum to three and give \(M(w)=5\bmod8\). The successive residues through the first eight rotations are \(5,0,3,6,1,4,7,2\); \(M=1\) selects \(J^4w\) and \(-J^4w\) from the full orbit.

In the degree-64 cubic ideal, \(w=2(1+J^{32})\) has squared grade eight and \(M(w)=128\equiv0\bmod64\). Its 128 rotations take precisely the values \(0,8,\ldots,56\), each sixteen times. The nonzero interval \([8,16)\) selects exactly the sixteen words of one \(J^8\)-orbit.

## What actual joint readings determine

For a word of known grade \(g\), write \(c_l(x)=\langle J^l x,x\rangle\). Then \(c_0=g\), \(c_{l+n}=-c_l\) and \(c_{-l}=c_l\). In a canonical unary ideal these are the integral coefficients of \(x\bar x\). The joint readings below determine **every \(c_l\) modulo \(n/2\) at the original conductor**. At \(g\le n/4\) they give the exact integers. This includes every word on the prescribed \(n/8\) shell and works for every integral invariant Gram at any ring rank. It is a decoding statement with the measured addresses as input.

Work modulo \(n=2^t\). The operator \(D=X\,d/dX\) on \((\mathbb Z/n)[X]/(X^n+1)\) is a derivation, since \(D(X^n+1)=nX^n\) vanishes there. In the chosen module basis the operator \(D_0=\sum jP_j\) applies this derivation to every coordinate. Replacing every local generator \(u_a\) by \(s(J)u_a\), for a scalar unit \(s\) modulo \(n\), gives the moment of \(sD_0s^{-1}\). The product rule thus gives the exact joint difference
\[
 M_s(x)-M(x)=-\langle ((Ds)/s)(J)x,x\rangle\pmod n.             \tag{3}
\]
Each difference in (3) is invariant under the full mark. In the canonical unary chart it equals minus the constant coefficient of \(((Ds)/s)x\bar x\) in the reduced power basis. For a real scalar unit \(s=\bar s\), conjugation anticommutes with \(D\) modulo \(n\). Hence \((Ds)/s\) is anti-invariant. In its constant coefficient after multiplication by the real \(x\bar x\), the opposite nonfixed coefficients cancel, the central coefficient of \(x\bar x\) is zero, and the constant coefficient of the anti-invariant factor is zero or \(n/2\). In this case (3) is a known scalar multiple of \(g\), zero at every even grade.

For each \(1\le l<n\) take \(s_l=1+2X^l\), a unit in this quotient. The finite geometric expansion of its inverse gives
\[
 \Delta_l(x):=M_{s_l}(x)-M(x)
  =-2l\sum_{j\ge1}(-2)^{j-1}c_{jl}(x)\pmod n.                    \tag{4}
\]
Put \(r_l=t-1-v_2(l)\). For \(r_l>0\), divide the known residue by \(2^{1+v_2(l)}\) and invert the remaining odd factor of \(-2l\) to obtain the sum in (4) modulo \(2^{r_l}\). It yields \(c_l\) to that precision by induction on the number of recovered bits. At precision \(b\le r_l\), the term with \(j\ge2\) needs only \(b-j+1<b\) bits whenever it contributes. For \(jl\not\equiv0\bmod n\) the available precision at its reduced index is \(r_l-v_2(j)\), sufficient since \(j-1\ge v_2(j)\). Signed wrap is used when reducing the index, and at a multiple of \(n\) use the known signed \(g\). The first induction step is simply (4) modulo two. In particular all odd-index readings give \(c_l\bmod n/2\).

Measure the same frame differences on \(y=(1+J)x\), which is a word of the same lattice. For odd \(l\),
\[
             c_l(y)=2c_l(x)+c_{l-1}(x)+c_{l+1}(x).
\]
Starting with \(c_0(x)=g\), subtract the known terms for \(l=1,3,\ldots,n-3\) to recover successively every positive even-index coefficient modulo \(n/2\). The auxiliary grade is \(q(y)=2g+2c_1(x)\); the computations of odd coefficients of \(y\) use at most its residue modulo \(n/2\), already available from the first measurements. Each \(0<l<n\) satisfies \(|c_l(x)|<g\) because equality in Cauchy–Schwarz would give \(J^lx=\pm x\). Therefore the residues uniquely determine these integers at \(g\le n/4\), including the endpoint.

There is a second construction that preserves the grade up to a fixed factor and determines the coefficients modulo \(n\). In the doubled cyclotomic conductor take \(L'=L\oplus L\) with sum metric and mark \(J'(a,b)=(Jb,a)\). Its dyadic degree is \(2n\) and its ring rank is \(r\). The map \(x\mapsto y=(x,x)\) gives \(q'(y)=2g\) exactly. For all \(k\),
\[
                c'_{2k+1}(y)=c_k(x)+c_{k+1}(x).
\]
Use (4) with modulus \(2n\) on this one image to obtain all the sums modulo \(n\). Successive subtraction from \(c_0=g\) recovers every coefficient modulo \(n\), or exactly at \(g\le n/2\). The image and its \(J'\)-translate are distinct diagonal sections of \(L'\) meeting only at zero: their intersection would force \(Jx=x\). Together they contain one full \(J'\)-orbit for each original \(J\)-orbit at a nonzero grade. An unrestricted shell calculation on \(L'\) can also contain other words. The decoding uses the specified diagonal image.

Each construction uses \(O(n)\) frame readings. Forming the operators, processing the geometric sums and decoding all outputs take polynomial time in the original dimension and binary input length, even when \(g\) is binary-large and only the stated residue precision is returned. The known shell parity fixes neither the individual invariant readings (3) nor the parity in a chosen joint bucket. Even an acquired exact profile can have several locally admissible phase allocations on a canonical ideal. [Original shortest profiles with many local allocations](CANONICAL_SHORTEST_PROFILE_WITH_MANY_ALLOCATIONS.md)

For an integer replay take \(n=64\) and \(x=2+J^2+J^5+J^8\). Its original grade is seven and \((1+J)x\) has grade fourteen. Computing the changed-frame moments by direct application of \(s_lD_0s_l^{-1}\) and the modular reconstruction gives, at indices zero through fifteen, the nonzero coefficients \((l,c_l)=(0,7),(2,2),(3,2),(5,2),(6,1),(8,2)\). Both constructions reproduce the direct dot products at all 64 indices.

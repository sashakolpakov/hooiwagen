# Polynomial cycle filters: joint reconstruction and its cost

Alexander Kolpakov

This extends the [scalar cyclic filter](MONIC_CYCLIC_FILTER.md) to polynomial outputs. A small-field output admits exact block reconstruction without enumerating its norm-sized seam quotient. Filtering the entire residual also gives a bounded-support algorithm for arbitrary outputs. Neither cost parameter is uniformly small: one compiler family forces a large parameter in every dyadic subfield. These are proved costs, not lower bounds against arbitrary algorithms.

## Integral joint residual and finite alphabet

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\), let \(\gamma\in\mathbb Z\), and let \(c\in\mathbb Z^k\) be primitive. The physical lattice is
\[
 \Gamma=\{(x,z)\in R\oplus R^k:(X+\gamma)x+c\cdot z=0\},
 \qquad q(x,z)=q_0(x)+\|z\|^2.
\]
Put \(B=X+\gamma\), \(M=\|c\|^2\), \(\omega=1+(|\gamma|-1)^2/M\). Suppose nonzero \(A,h\in R\) satisfy \(BA=h+MD\), with \(D\in R\). Use the ordinary rank-\(k\) lattice
\[
 T_- =\{(s,v):s\in\mathbb Z,\ c\cdot v=0,\ v-cs/M\in\mathbb Z^k\},
 \quad g(s,v)=\omega s^2+\|v\|^2,\quad \lambda=\min_{T_-\setminus\{0\}}g.
\]
Its rational basis and minimum have polynomial bit cost at fixed \(k\). For a legal word set \(e=z+cBx/M\). Then
\[
 c\cdot e=0,\qquad q(x,z)=q_0(x)+q_0(Bx)/M+\|e\|^2
                         \ge\omega q_0(x)+\|e\|^2.       \tag{1}
\]
Every site of \(\Psi(x,z)=(hx,Ae)\) belongs to \(T_-\), because \(Ae-c(hx)/M=Az+cDx\) is integral. This map is injective on the legal rational kernel. It uses the actual residual, not independently minimized torus representatives.

For a shortest \((s,v)\in T_-\), put \(u=v-cs/M\in\mathbb Z^k\). The word \(x=As,z=hu-cDs\) is integral, legal and nonzero, including when \(s=0\); its residual is \(hv\). Since \(1+(|\gamma|+1)^2/M\le5\omega\),
\[
       \mu(\Gamma)\le B_0\lambda,\qquad B_0=\max(5q_0(A),q_0(h)). \tag{2}
\]
Set \(m_0=\max(q_0(A),q_0(h))\). Coefficientwise Cauchy--Schwarz and (1) give
\[
                     g((hx)_i,(Ae)_i)\le m_0q(x,z).       \tag{3}
\]
Thus every winning filtered scalar coefficient lies in the first-coordinate projection \(\mathcal L\) of the complete \(T_-\)-ball through \(m_0B_0\lambda\). Choose integer \(J>2\sqrt{m_0B_0}\). Each coset of \(JT_-\) contains at most one ball point, found by exact fixed-dimensional CVP if present. All \(J^k\) cosets, including empty ones, are charged. With \(H=\max(\lceil\|A\|\rceil,\lceil\|h\|\rceil)\), we have \(m_0B_0\le5H^4\) and \(|\mathcal L|\le(1+H)^{O(k)}\). Zero and both signs are included.

## Small-field outputs close the seam

Let \(d\mid n\) be dyadic, \(\ell=n/d\), \(Z=X^\ell\), and \(S=\mathbb Z[Z]\) of degree \(d\); for \(d=1\), interpret \(S=\mathbb Z\). Suppose \(h\in S\). Write \(x=\sum_{j<\ell}X^j x_j(Z)\). Enumerate \(\mathcal L^d\), divide each vector by \(h\) exactly in the degree-\(d\) field, and retain it if its coefficients are integral. The resulting list \(\mathcal V\) has size at most \(|\mathcal L|^d\) and contains every block of every shortest word. Exact division has polynomial bit complexity; it does not enumerate \(S/hS\).

Compute \(\phi(t)=\min_{c\cdot u=t}\|u\|^2\), with a witness, by fixed-dimensional affine CVP. The exact block edge is
\[
                    K(s,t)=q_0(t)+\sum_{a<d}\phi((\gamma t+s)_a).
\]
Use \(K(x_{j-1},x_j)\) for \(j>0\), and \(K(Zx_{\ell-1},x_0)\) to close. This is the original signed seam, since \(Z^d=-1\). Try each initial block and run the finite shortest-path dynamic program with a nonzero scalar-track flag. For \(\ell=1\), test \(K(Zx_0,x_0)\) directly. Separately compare the shortest nonzero pure \(\ker_{\mathbb Z}c\) word on one site, when that kernel has positive rank. Negate each witness returned by \(\phi\) to obtain companion coordinates satisfying \(c\cdot z=-(\gamma t+s)\); evenness of \(\phi\) preserves the displayed price.

At most \(\ell|\mathcal V|^3\) transfer operations suffice. One exact global shortest word is obtained in
\[
                       (1+H)^{O(kd)}\operatorname{poly}_k(n,\beta). \tag{4}
\]
This includes failed block divisions, all initial states and edges, and the pure-kernel test. Listing all ties has its additional output cost. Scalar outputs have \(d=1\); Gaussian outputs \(u+vX^{n/2}\) have \(d=2\), regardless of their norm-sized quotient.

### Acquisition

Let \(H_d\) be the least height of a nonzero pair \((A,h)\) with \(h\in S\) and \(BA=h\pmod{MR}\). It is at most \(M\), since \(A=h=M\) works. At bound \(U\), enumerate nonzero \(h\) through norm \(U\) in its \(d\) coefficients, and seed residues represented by \(A_{n-1}\in[-U,U]\). Propagate
\[
 A_{i-1}=h_i-\gamma A_i\pmod M\quad(n-1\ge i\ge1),\qquad
 \gamma A_0-A_{n-1}=h_0\pmod M.
\]
Center every coefficient of \(A\), minimizing its norm for those residues. If all residues vanish, use the least-norm nonzero representative \(A=M\), if it meets the bound. Check both norms and the original congruence. Only one minimum-norm representative per output and seed is needed; uniqueness of all small lifts is not asserted.

Double \(U\) from one with final cutoff \(M\). The first successful pass includes a height-minimal pair; selecting the best tested pair gives \(H_d\). All passes cost \((1+H_d)^{O(d+1)}\operatorname{poly}(n,\beta)\), including failures. Together with (4), this is an input-only algorithm of cost \((1+H_d)^{O(kd)}\operatorname{poly}_k(n,\beta)\).

## Arbitrary outputs: sparse joint sections

For general \(h\), put \(\kappa=\max(\|A\|_1^2,\|h\|_1^2)\). Young's inequality and (1) give \(\sum_i g(\Psi(x,z)_i)\le\kappa q(x,z)\). Every occupied site costs at least \(\lambda\). A winner therefore has at most \(s=\min(n,\lfloor B_0\kappa\rfloor)\) occupied joint sites. For each size-\(s\) support containing zero, impose the original monic equation and, outside that support,
\[
                        (hx)_i=0,\qquad [A(Mz+cBx)]_i=0.
\]
Integer kernel computation gives the saturated section. Injectivity of \(\Psi\) bounds its ordinary rank by \(ks\). Exact Euclidean SVP costs \(2^{O(ks)}\operatorname{poly}(n,\beta)\) there; discard zero sections. Rotation and padding put a winner in a tested support. Total cost is
\[
                    {n-1\choose s-1}2^{O(ks)}\operatorname{poly}(n,\beta), \tag{5}
\]
with \(s=n\) handled by one unrestricted call. Every failed support is charged. Integer coefficients imply \(s\le5m_0^3\). Increasing support size and stopping at the incumbent bound \(\kappa U/\lambda\) can use the actual ratio instead.

This extends the [projected sparse-tape section method](MONIC_SPARSE_COMPANION_CYCLE.md#an-arbitrary-integral-direction) to a convolutional joint map. It bypasses the seam quotient through genuine integer sections, but supplies no universally small support parameter.

## A Gaussian output is available on every input

Set \(g=\gcd(M,\gamma^n+1)\). Evaluation identifies \(R/(MR+(X+\gamma)R)\) with \(\mathbb Z/g\). Thus an output \(h\) is admissible exactly when \(h(-\gamma)=0\pmod g\); integer linear algebra supplies a preimage \(A\) in polynomial bit time, without promising small norm.

In the Gaussian subring put \(i=X^{n/2}\) and \(\theta=(-\gamma)^{n/2}\pmod g\), so \(\theta^2=-1\pmod g\). Gaussian Euclid computes a generator \(h=u+iv\) of \((g,i-\theta)\). This is the kernel of evaluation to \(\mathbb Z/g\), so \(h\bar h=u^2+v^2=g\). It supplies a two-tap admissible output without factoring \(g\). Its seam is covered by (4) at \(d=2\). The preimage height and winning coefficient acquisition remain charged.

This output also minimizes the constant in any literal tight-frame identity \(\sum_j\bar h_jh_j=C>0\) among admissible outputs: evaluation at \(-\gamma\) gives \(g\mid C\), hence \(C\ge g\). The Gaussian output attains equality. This statement does not bound the filters \(A_j\) or price selection of compatible winning products.

## One family forces large cost parameters in every subfield

Use the [existing exact unary compiler](MONIC_SPARSE_COMPANION_CYCLE.md#the-order-of-a-winners-fractional-seam-can-be-large) with \(s_0=2^n\), \(m=s_0^n+1\), and source numerator \(m(s_0-X)^{-1}R\). Its constants obey \(m\mid M\) and \(\gamma=-s_0\pmod m\). Every admissible output, for every \(A\), satisfies \(h(s_0)=0\pmod m\).

For the degree-\(d\) subfield put \(a=s_0^\ell\). Literal evaluation gives
\[
           \{h\in S:h(a)=0\pmod m\}=(Z-a)S,\qquad m=a^d+1.
\]
For \(d\ge2\), this ideal has exact squared coefficient minimum \(a^2+1\). Signed root multipliers attain it. Every other nonzero integral multiplier \(f\) has \(q_0(f)\ge2\), and
\[
                 q_0((Z-a)f)\ge2(a-1)^2>a^2+1
\]
since \(a\ge4\). Consequently \(H_d\ge\sqrt{1+s_0^{2n/d}}\). For \(d=1\), any nonzero constant output has magnitude at least \(m\). Simultaneously for every dyadic subfield,
\[
                          d\log_2 H_d\ge n\log_2 s_0=n^2.         \tag{6}
\]
Adaptive choice of subfield cannot make the parameter in (4) quasipolynomial on this family. Its shortest generator is explicit: (6) is not a runtime lower bound and does not exclude recognizing the source or changing representation.

The naive half-field identity also gives an exact formula, but with rank growth. Writing \(Y=X^2\) and separating even and odd tapes yields
\[
 (\gamma^2-Y)x_1-c\cdot z_0+\gamma c\cdot z_1=0,\qquad
 q=q_0(x_1)+q_0(\gamma x_1+c\cdot z_1)+\|z_0\|^2+\|z_1\|^2.
\]
Both companion tapes and the cross term are necessary; the ring rank doubles. This is not the small-field block algorithm above.

## Verification and scope

The residual map, block seam, acquisition, section rank and all-subfield bound were independently checked algebraically. No new numerical experiments were run. Existing compiler formulas were used symbolically. The published manuscript release was not edited. The unrestricted exact-SVP bound remains open: no required uniform bound on \(d\log(1+H_d)\) or on joint filtered support has been obtained.

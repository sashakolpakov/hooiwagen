# What a Fourier transform of the cube cosets recovers

Alexander Kolpakov

On the canonical unary cyclic presentation, the Fourier transform of the cube's coset masses gives a Gaussian mass on a union of \(q\) cells for every output label. Exactly one of those cells belongs to the target ideal. The mark identifies it in polynomial bit time. Below are the exact selection probability in the finite Fourier register and a separate bound for physical Gaussian sampling at every temperature.

## The two subgroups and the mark

Use the ordinary coefficient inner product on \(R=\mathbb Z[\zeta_{2n}]=\mathbb Z^n\), with \(n\) dyadic. The canonical construction produces an ideal \(B=\ker(R\to\mathbb Z/q,\ \zeta\mapsto\rho)\) of odd index \(q>1\), and a marked isometry from the input to \(I'=B/\bar B\). Write \(A=B^\#/B\) with pairing \(b(u,v)=\langle u,v\rangle\bmod1\). Since \(B^\#=\bar B^{-1}\), both \(R\) and \(I'\) lie in \(B^\#\). They are self-dual, and their intersection is \(B\), as \(B\) and \(\bar B\) are coprime. Hence
\[
 A=X\oplus Y,\qquad X=R/B,\quad Y=I'/B,\qquad |X|=|Y|=q .
\]
Both subgroups are their own annihilators and \(b\) pairs them perfectly. The mark \(J\) acts by \(\rho\) on \(X\) and by \(\rho^{-1}\) on \(Y\). Indeed \(Y\) is annihilated by \(\bar B\), so the scalar action factors through \(R/\bar B\). At each prime dividing \(q\), \(\rho\) has order \(2n\). Thus the explicit endomorphism \((J-\rho^{-1})/(\rho-\rho^{-1})\) projects onto \(X\) along \(Y\). One modular inverse suffices. [Canonical presentation and transport](CANONICAL_UNITARY_LOW_RANK_GRAM.md#one-ordinary-cyclic-quotient)

## The scalar transform and the quantum register

Put \(e(t)=\exp(2\pi i t)\) and \(\Theta_S(t)=\sum_{w\in S}\exp(-\pi t\|w\|^2)\). For every \(y\in Y\) and \(t>0\), Poisson summation on the self-dual cube gives
\[
 \frac1{\sqrt q}\sum_{x\in X}e(-b(x,y))\,\Theta_{x+B}(t)
   =\frac{t^{-n/2}}{\sqrt q}\Theta_{y+R}(1/t)
   =\frac{t^{-n/2}}{\sqrt q}\sum_{x'\in X}\Theta_{y+x'+B}(1/t).
\]
In the first equality the sum on the left unfolds over all of \(R\). The target summand in the last expression has \(x'=0\). Assigning the transformed scalar to the label \((0,y)\) retains the entire column sum. The degree-32 canonical example has cube minimum one and target minimum three. [Exact cubic graph and degree-32 check](CUBIC_REAL_ARM_GLUE.md#exact-checks)

There is a normalization-independent statement about a single full Weil Fourier gate. Grant preparation of any normalized state \(\sum_{x\in X}|x,0\rangle|\psi_x\rangle\), allowing arbitrary auxiliary registers, unequal norms and source-dependent vectors. The Fourier gate on \(A\) has coefficient \(q^{-1}e(-b(u,v))\). Its vector amplitude at \((x',y)\) is \(q^{-1}\sum_x e(-b(x,y))|\psi_x\rangle\), independent of \(x'\). The \(X\)-register consequently factors as the normalized uniform state. Measuring the mark projector to accept \(x'=0\) has probability **exactly \(1/q\)**. Unitaries acting only on \(y\) and the auxiliary registers preserve that factor. A Fourier gate on the \(q\)-element register \(X\) alone implements the character sum without this measurement. The scalar identity specifies which physical mass that procedure computes.

The full Fourier gate fixes both normalized subgroup indicators individually. Every mark-polynomial quadratic phase \(e(\sum_{ij} b(z_i,F_{ij}(J)z_j))\) also fixes the uniform indicators of \(X^k\) and \(Y^k\), since each subgroup is isotropic and \(J\)-stable. Invertible row operations preserving both supports permute each indicator. The labels can still be distinguished by the explicit projector above. Earlier finite-circuit comparisons concerned marked local isometry between different inputs. Here the two subgroups and the auxiliary-register statement concern one written discriminant module. [Earlier finite quadratic circuit result](TWISTED_SHELL_AND_QUADRATIC_WALKS.md#what-exact-modular-traces-and-local-walks-can-distinguish) · [Gaussian duplication and conditional preparation](PARITY_THETA_DUPLICATION_AUDIT.md)

The same partial transform and exact logical probability apply in any dimension to commensurable integral self-dual lattices \(L_1,L_2\). Use \(B=L_1\cap L_2\), \(X=L_1/B\), \(Y=L_2/B\) and replace \(q\) by \([L_1:B]=[L_2:B]\). Covolume one gives equality of the indices, and counting then gives \(X\oplus Y=B^\#/B\). The groups can be noncyclic.

## Reciprocal Gaussian selection at every width

Suppose the target squared minimum satisfies \(\mu(I')\ge\alpha n\) for fixed \(\alpha>0\). Give the sampler the stronger ability to draw a nonzero point of \(B^\#\) with probability proportional to \(\exp(-\pi t\|w\|^2)\). Uniformly over \(t>0\), for sufficiently large \(n\),
\[
 \Pr[w\in I']=\frac{\Theta_{I'}(t)-1}{\Theta_{B^\#}(t)-1}
       \le \frac{C_\alpha^n}{q}.
\]
Packing balls of radius \(\sqrt\mu/2\) around the points of \(I'\) bounds the population of the shell with radii \(j\sqrt\mu\) to \((j+1)\sqrt\mu\) by \((2j+3)^n\). Summation against \(e^{-\pi\alpha n j^2}\) gives \(\Theta_{I'}(1)\le C_\alpha^n\). Poisson gives \(\Theta_{B^\#}(t)\ge q t^{-n/2}\). If \(t\le1\), self-duality gives \(\Theta_{I'}(t)=t^{-n/2}\Theta_{I'}(1/t)\le t^{-n/2}C_\alpha^n\), while subtracting one from the denominator loses at most a factor two.

For \(t\ge1\) the numerator is at most \(C_\alpha^n e^{-\pi(t-1)\mu}\). If \(q t^{-n/2}\ge2\), divide by \((q/2)t^{-n/2}\) and use \(\sup_{t\ge1}t^{1/2}e^{-\pi\alpha(t-1)}<\infty\). If \(q t^{-n/2}<2\), the \(2n\) signed coefficient axes in \(R\subset B^\#\) give a denominator of at least \(2n e^{-\pi t}\). In this case \(q<2t^{n/2}\) and \(\mu-1\ge\alpha n/2\). Using the same supremum with \(\alpha/2\) proves the bound.

On a proportion \(1-e^{-\Omega(n)}\) of canonical unitary classes, the linear-minimum hypothesis holds and **every** such presentation has \(q\ge n^{(1/4-o(1))n}\). Indeed the unitary class count is \(n^{n/4}e^{-O(n)}\); a single integral \(B\) accounts for at most one class \([B/\bar B]\). For \(s=1+1/\log n\), the count of ideals of norm at most \(U\) is at most \(U^s\zeta_K(s)\le U^s\zeta(s)^n\). Taking \(U=n^{n/4}/(C\log n)^n\) with sufficiently large absolute \(C\) makes the resulting fraction exponentially small. Intersect with the linear-minimum family. Thus even conditioning away the zero word leaves at most \(n^{-(1/4-o(1))n}\) probability per draw on these inputs. This prices direct membership rejection from the reciprocal Gaussian; it leaves open other measurements and Gram-dependent ways to acquire a target cell. [Class counts, high minima and bit sizes](../../IDEAL_CLASS_MINIMUM.md)

For prime \(q\) there is an exact scalar alternative. Give \(C=B^\#\) the squared metric \(q\|\cdot\|^2\), and write \(a_j(M)\) for a squared-grade count. Modulo one the native norm on \((x,y)\) is \(2b(x,y)\). For odd prime \(q\) this vanishes exactly on \(X\cup Y\), with the two subgroups meeting at zero. Hence
\[
 a_j(I')=a_{qj}(C)-a_j(R)+a_j(B).
\]
This identity identifies the coefficient required from the physical reciprocal lattice. Its index \(qj\) depends on \(q\) numerically, and no bit-polynomial acquisition of that coefficient follows from the finite Fourier gate.

## A bounded measurement of the common-lift heat kernel

Let a full lattice \(L\) have a written rational orthogonal cut \(U\oplus V\) for its physical inner product. Put \(M=L\cap U\), \(P=\pi_V L\) and \(D=\dim L\). For \(v\in P\), the \(U\)-components of its lifts in \(L\) form one coset \(c(v)+M\). Rational projection and integer normal forms give bases of \(M,P\) and one lift for every basis vector of \(P\). Extending these lifts linearly computes \(c(v)\) in polynomial bit time. For a positive precision form \(A\) write \(\Theta_C(A)=\sum_{x\in C}\exp(-\pi\langle x,Ax\rangle)\), and \(D_C(A)\) for the probability obtained by normalizing those weights. Duals and inverses use the physical inner product.

For arbitrary positive precisions \(A\) on \(U\) and \(B\) on \(V\), draw \(v\sim D_P(B)\) and \(y\sim D_{M^\#}(A^{-1})\) independently. Then
\[
 \mathbb E\cos(2\pi\langle y,c(v)\rangle)
  =\frac{\Theta_L(A\oplus B)}{\Theta_M(A)\Theta_P(B)}
  \ \in (0,1].
 \tag{1}
\]
Indeed Poisson summation on \(M\) gives the conditional expectation at \(v\) as \(\Theta_{c(v)+M}(A)/\Theta_M(A)\). This quotient is positive and at most one. Summing over \(v\) counts every physical word once, with both energies evaluated on that word. Changing the lift changes the phase by an integer. The range also explains a limitation of additive precision when the normalized mass is small.

Take \(A=aI_U,\ B=bI_V\), and let \(g_1,g_2\) be the largest Gram–Schmidt lengths of the computed bases of \(M^\#,P\), respectively. A zero-dimensional arm contributes only the zero sample and imposes no width condition. For \(0<\epsilon<1/4\), take
\[
       \sqrt a\ge C g_1\sqrt{\log(2D/\epsilon)},\qquad
       1/\sqrt b\ge C g_2\sqrt{\log(2D/\epsilon)}
\]
with an absolute sufficiently large \(C\). Dyadic choices have polynomial bit length. The basis sampler draws each child to total variation at most \(\epsilon/16\). In each one-dimensional step Poisson bounds the relative variation of the shifted Gaussian normalizer by \(O(\epsilon/D)\) with an arbitrarily small absolute constant by increasing \(C\). Truncating tails and random bits to total error \(O(\epsilon)\) costs polynomial time in the input length and \(\log(1/\epsilon)\). Reduce the rational phase modulo one before evaluating its cosine. Averaging \(O(\epsilon^{-2})\) samples gives additive error \(\epsilon\) at constant confidence, adjusting the internal constants to account for the two sampling errors. [Gentry, Peikert and Vaikuntanathan, Theorem 4.1](https://web.eecs.umich.edu/~cpeikert/pubs/trap_lattice.pdf)

The same regime admits \(O(\epsilon^{-1})\) reversible sampler calls. Put the finite random coins in uniform superposition and retain the work registers. Mark a second uniform binary register by comparing it with \((1+\cos(2\pi\langle y,c(v)\rangle))/2\) rounded to \(O(\epsilon)\). The resulting circuit and its inverse implement amplitude estimation with constant success probability. For \(\log(1/\epsilon)=O(\log^2(2D))\), both algorithms take \(2^{O(\log^2(2D))}\) times a polynomial in the written input length. The identity (1) holds at other widths too. Using that quantum query count there requires reversible access to the corresponding samplers. [Brassard, Høyer, Mosca and Tapp, Theorem 12](https://arxiv.org/abs/quant-ph/0005055)

For example, on \(R^2\) with its coordinate cut, (1) is one. On the marked lattice \(\{(u,v)\in R^2:u\equiv v\bmod(1-\zeta)R\}\), it tends to \(1/2\) as \(a\) increases and \(b\) decreases to zero at fixed degree. The two classes of \(v\) become equiprobable by Poisson summation, and the nonzero left class has strictly positive minimum. The observable therefore detects a congruence shared by the two coordinates.

## First-shell contribution at every pair of temperatures

Use the certified unary ideals whose physical squared minimum is one, whose only shortest words are the \(2n\) signed coefficient axes, and whose normalized squared minimum is \(\eta=(\operatorname{covol}L)^{-2/n}=\Theta(n/\log n)\). Pair each coefficient axis \(e_j\) with \(e_{j+n/2}\), and use their sum and difference lines for the two rational arms. Every winning axis has half its squared norm on each arm. [Construction and complete-shell certificate](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#one-visible-factor)

For \(S=aI_U\oplus bI_V\), all winning axes have transformed squared energy \(h=(a+b)/2\ge\sqrt{ab}\). The zero word and the zero term of the Poisson dual sum give
\[
       \Theta_L(S)\ge\max\{1,(\eta/\sqrt{ab})^{n/2}\}.
\]
Hence their combined probability under the **full physical Gaussian on \(L\)** satisfies
\[
       p_{\min}\le2n\, e^{-\pi h}\min\{1,(h/\eta)^{n/2}\}
                   \le 2n\,e^{-\pi\eta}.
\]
For sufficiently large \(n\), \(\eta\le n/(2\pi)\). The first expression on the right increases up to \(h=\eta\) and decreases thereafter. The same bound holds for every positive precision commuting with the signed shift, since all diagonal entries then equal \(h=\operatorname{tr}(S)/n\ge(\det S)^{1/n}\). The normalization in (1) is at least \(\Theta_L(S)\). Thus the positive contribution of the entire first shell to (1) is at most \(\exp(-\Omega(n/\log n))\) at every pair of scalar arm temperatures, including mixtures. Direct sampling of this orbit takes exponentially many draws in \(n/\log n\), even with exact preparation of the common-lift law. The family has an independent marked arithmetic decoder. The all-input reduction that reads a parity at constant accuracy uses a different normalization, the Gaussian conditioned on a nonzero physical word. [Punctured Gaussian parity](GLOBAL_THETA_PARITY_BIT.md)

# One modular second difference on the original unary ideal

A single dyadic residue of a multiplicative second difference of a shortest word gives at most four exact fixed-field sections to solve. The residue can be computed without knowing the first difference when the latter is known up to a unit fixed by the chosen automorphism. The degree of the finishing solve is explicit. Coverage of a shortest word by an input-generated bank is the remaining hypothesis.

## The residue and the two product ideals

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(R=O_K\), \(\pi=1-\zeta_{2n}\), and \(\gamma\zeta=\zeta^5\). Write \(h=n/2\), \(E=K^\gamma=\mathbb Q(i)\), and choose \(1\le u<h\). Put \(\sigma=\gamma^u\), \(k=h/\gcd(h,u)\), and \(F=K^\sigma\) of degree \(d=2\gcd(h,u)\). An input consists of a fractional ideal \(I\) and positive weight \(\alpha\in K^+\), with grade \(q_\alpha(z)=\operatorname{Tr}(\alpha z\bar z)/n\), squared determinant scale \(g=\operatorname{GM}(\alpha)(NI)^{2/n}\), and squared minimum \(\mu\le\gamma_n g\le ng\).

Choose a generator \(b\) of \(I_{(\pi)}\) over \(R_{(\pi)}\), for example a written basis entry of minimum valuation. Take \(b=1\) if \(I_{(\pi)}=R_{(\pi)}\). For \(M\) a positive integral power of two, the required input is a unit \(c\in(R/MR)^\times\). It hits a nonzero \(x\in I\) when, with \(w=x/b\),
\[
    c\equiv\frac{\sigma(t)}{t},\qquad t=\frac{\gamma w}{w}\pmod M.
\]
All automorphisms preserve the unique dyadic valuation, so \(t\) and the displayed second difference are local units even when \(w\) vanishes modulo \(M\). A known \(v\in(R/MR)^\times\) with \(t/v\) fixed by \(\sigma\) supplies \(c=\sigma(v)/v\). This includes a first difference known only up to the units of a local subfield fixed by \(\sigma\).

Use the rank-two marked module with the following two summands and their respective weights,
\[
     A=I\,\gamma\sigma I,\quad \alpha_A=\alpha\,\gamma\sigma\alpha,
     \qquad B=(\gamma I)(\sigma I),\quad \alpha_B=(\gamma\alpha)(\sigma\alpha).
\]
Both summands have squared determinant scale \(g^2\). In their orthogonal sum take the congruence submodule
\[
 \Omega_c=\left\{(a,b')\in A\oplus B:
   \frac{a}{b\,\gamma\sigma b}
        \equiv c\,\frac{b'}{(\gamma b)(\sigma b)}\pmod M\right\}.
\]
The two denominators generate the corresponding local ideals. The first summand alone maps onto \(R/MR\) by localization, so \([A\oplus B:\Omega_c]=M^n\). The ordinary rank is \(2n\) and the squared determinant scale of \(\Omega_c\) is \(M g^2\). Construct the module by integer normal form. Locally integral fractions have integral representatives modulo \(M\), obtainable by solving a denominator-ideal congruence.

On a hit, \(\Omega_c\) contains
\[
       X=(x\,\gamma\sigma x,\;(\gamma x)(\sigma x)).
\]
Let \(l_\eta=\eta(\alpha x\bar x)\) over the \(n\) embeddings. The grade of each component of \(X\) is an average of \(l_\eta\) times a permutation of the same list. It is bounded by \(\sum l_\eta^2/n\le n q_\alpha(x)^2\). Thus a shortest \(x\) gives \(q(X)\le2n^3g^2\).

Take \(M>2n^3\). The marked canonical filtration prefix of \(\Omega_c\) through squared slope \(2n^3g^2\) contains every word of at most that grade, by the first slope of its quotient. Its field rank is at most one since the full determinant scale exceeds the threshold. Discard an empty prefix or a coordinate axis. For any vector \((a,b')\) spanning the remaining line, set \(C=a/b'\). On a hit this is the exact *global* mixed difference \(x\,\gamma\sigma x/((\gamma x)(\sigma x))\), including the known chart factors when \(b\ne1\). The filtration costs bounded-error expected quasipolynomial time in \(n\) and polynomial time in the written bit length. Threshold comparisons can be made after taking powers to clear norm radicals. [Canonical filtration algorithm](HN_DECODING_INDEX.md) · [Single first-difference address](ONE_DYADIC_ADDRESS_IN_THE_ORIGINAL_MARKED_LATTICE.md)

Alternatively, take ordinary \(3/4\)-LLL in the exact Gram of \(\Omega_c\), with
\[
              M>2^{(2n-1)/2}\,2n^3 .
\]
On a hit its first vector \(Y\) has length at most \(2^{(2n-1)/2}\|X\|\). If \(X,Y\) were independent over \(K\), their \(2n\) power-basis rotations would span an ordinary sublattice of \(\Omega_c\). Hadamard would give \((Mg^2)^n\le(\|X\|\,\|Y\|)^n\), contradicting this choice. Thus \(Y\) gives the same exact ratio. This is deterministic polynomial bit work for the acquisition itself.

## Exact sections, branches and ties

Put \(s=\sigma x/x\). Commutation gives \(\gamma s=C s\). Solve this equation by rational linear algebra. Reject an empty nonzero solution space, otherwise write its solutions \(s_0a\), \(a\in E\). Since \(N_{K/F}(\sigma x/x)=1\),
\[
                 a^k=\bigl(N_{K/F}s_0\bigr)^{-1}.
\]
Check that the right side lies in \(E^\times\) and extract all its \(k\)-th roots there. There are at most \(\gcd(k,4)\). Repeated exact Gaussian rational square-root tests suffice, as \(k\) is dyadic and each level has at most four retained candidates. For each resulting \(s\), solve \(\sigma z=sz\). Its nonzero solutions, when present, form one \(F\)-line \(z_0F\). Intersect it with \(I\) by integer normal form and minimize the actual restricted Gram. This costs \(2^{O(d)}\operatorname{poly}(n,\beta,\log M)\) per residue, in addition to acquisition, where \(\beta\) is the written input size. All equations, relative norms and section bases have polynomial written height by multiplication and minors in the original power basis.

Every returned word is an original nonzero competitor. Take the least original grade over a bank hitting at least one shortest word. One hit gives one optimum. To return all ties, cover every winning section or its verified symmetry orbit. All ties of each winning section can be obtained by one exact CVP per nonzero class modulo three in that section. No shortest nonzero vector is in the zero class, and two distinct shortest vectors in one class would have a nonzero difference of length at least three times the first minimum. All failed residues pay the same acquisition and section budgets. For \(d=O(\log^2 n)\) the complete cost per residue is strict quasipolynomial, including the classical option at the larger modulus.

For larger \(d\), a section is again a unary ideal over the standard dyadic subfield \(F\), with metric obtained by normalized relative trace of \(\alpha z_0\bar z_0\). In particular \(u=h/2\) halves the degree. A conditional recursion with polynomial-size banks per node, paid construction of those banks, and uniform coverage along a winning path has at most \(\exp(O(\log^2 n))\) nodes. Reset each child *before* applying its supplier by marked height compression and retain its integral injection. This preserves all shortest words. Every next node then starts from dimension-polynomial bit size, and along one path the composed injections have polynomial bit height by the bit bound for products of \(O(\log n)\) integer matrices. The coverage promise in this formulation refers to those actual refreshed charts. [Exact marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)

For \(u=1\), applying \(\gamma\) to the previously studied exact neighboring product gives the global \(C\) used here. That work already recovers the Gaussian lines from an exact field value and constructs examples with small second difference. Here the coefficient can be an arbitrary local residue, and \(u\) determines the cost of the final section. The earlier decoder for nonprincipal split-window models instead acquires an original word whose raw local coordinates fall in a small specified subspace. Neither such raw support nor an exactly guessed field value is an input to the two-product test. [Exact neighboring products and examples](GALOIS_RATIO_MENUS_ON_A_SAMPLED_INVERSE_PRIME.md#a-product-or-a-line-on-the-two-neighbors-of-the-pole) · [Raw modular eigenspace on prime twists](A_MODULAR_ONLY_EIGENSPACE_ON_NONPRINCIPAL_PRIME_TWISTS.md)

## Less precision by solving two finite unit equations

Let \(M_0\) be the least power of two strictly greater than \(2n\). It suffices to supply \(c\) modulo \(M=kM_0\). To see this, seek one solution \(s'\) in the finite group \((R/MR)^\times\) of
\[
         \gamma s'/s'=c,\qquad
         \prod_{j=0}^{k-1}\sigma^j(s')=1 .
\]
On a hit the true \(s=\sigma w/w\) solves both equations even for a nonunit \(w=x/b\). For depth \(N=n\log_2 M\), express finite units in the generators \(1+\pi^j\), \(1\le j<N\), by successively removing their binary digits. Express the square of each generator in the later ones. The resulting triangular abelian presentation is exact, since its order \(2^{N-1}\) equals the order of the unit group. Express the conjugations in this presentation and solve the two simultaneous integer congruences by normal form. An inconsistent system is discarded. A single solution is enough, obtained deterministically in \(\operatorname{poly}(n,\log M)\) bit operations. [Finite dyadic unit presentation](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md#3-an-explicit-finite-unit-group-presentation)

For the ratio \(v\) of two finite solutions, \(\gamma v=v\bmod M\). Then \(\sigma^jv=v\bmod M\) for every \(j\), so the norm equation gives \(v^k=1\bmod M\). Lift \(v\) to a local unit and choose \(\omega\in\mu_k\subset K\) maximizing \(v_\pi(v-\omega)\). If \(v\) is an exact root, use that root directly. Otherwise each other \(\omega'\) satisfies \(v_\pi(v-\omega')\le v_\pi(\omega-\omega')\) by the ultrametric inequality and maximality. The sum of the right sides is \(v_\pi(k)\) by the derivative of \(T^k-1\) at \(\omega\). It follows that \(v\equiv\omega\bmod M_0\). Since \(\gamma v=v\bmod M_0\) and \(M_0>2\) distinguishes all distinct dyadic roots of unity, \(\gamma\omega=\omega\). Indeed \(v_\pi(1-\epsilon)\le n\) for every nontrivial dyadic root \(\epsilon\). Thus the at most \(\gcd(k,4)\) residues \(s'\omega\bmod M_0\), \(\omega\in\mu_k(E)\), cover the true \(s\).

For each such residue \(a\) form the local graph on \(I\oplus\sigma I\) given by \(y/(\sigma b)\equiv a z/b\bmod M_0\). The weights are \(\alpha,\sigma\alpha\), so its squared scale is \(M_0 g\). The pair \((x,\sigma x)\) of a captured first word has grade \(2\mu\le2ng\). Its canonical prefix through \(2ng\) is therefore proper. A non-axis line gives an exact ratio \(\rho=y/z\) in the original field chart; solve \(\sigma x=\rho x\) on \(I\) as above. The two-stage reader trades one marked two-product computation for up to four marked first-difference computations at the lower modulus.

The finite-unit step is also classical at larger precision. Taking \(M_0>2^{(n+1)/2}n\), one ordinary LLL call per residue \(a\) suffices on the rank-\(n\) integer kernel \(\sigma z/(\sigma b)-az/b=0\bmod M_0\). For two words \(x,y\) there, \(D=x\,\sigma y-y\,\sigma x\) belongs to \(M_0 I\,\sigma I\). At every embedding use two-column Hadamard with the row weights \(\sqrt\alpha,\sqrt{\sigma\alpha}\), then use geometric mean bounded by arithmetic mean for the lengths of each column. This gives \(\operatorname{GM}(\alpha)|N D|^{1/n}\le2\|x\|_\alpha\|y\|_\alpha\). If \(D\ne0\), the left side is at least \(M_0g\). A first LLL vector \(y\) on a hit satisfies \(\|y\|_\alpha\le2^{(n-1)/2}\sqrt\mu\), forcing \(D=0\) by the chosen \(M_0\). Minimize on \(yF\cap I\). This retains the same fixed-dimensional finishing cost on false residues.

### Numerical modulus independent of the order of \(\sigma\)

A further observation from headless exchange 313 removes the factor \(k\) when using canonical filtration. Take the least dyadic \(M_0>2n\) and supply \(c\) at this precision itself. Solve just \(\gamma s'/s'=c\bmod M_0\). All solutions are one translate of the units fixed by \(\gamma\) in the finite ring. These can be listed from the signed cycles of \(\gamma\) on the power basis. There are exactly
\[
                     M_0^2 n^2/8
\]
such units. Indeed \(1\) and \(i=\zeta^{n/2}\) give the two positive singleton cycles. For each remaining stratum write the exponent \(j=2^v j'\), \(j'\) odd, and set \(2^l=n/2^v\ge4\). The odd positions modulo \(2^l\) form two cycles of multiplication by five. Each accumulates a negative sign because \(v_2(5^{\,2^{l-2}}-1)=l\). There are \(2(\log_2 n-1)\) negative cycles. Once a coefficient in such a cycle is chosen as \(0\) or \(M_0/2\), the rest are forced. The two singleton coefficients range freely modulo \(M_0\); precisely half the pairs have odd sum, which is the unit condition since \(M_0/2\) is even and reduction modulo \(\pi\) substitutes \(\zeta=1\). This proves the count and gives a direct enumerator. The norm equation can further filter the list. Each surviving residue is processed by the same graph on \(I\oplus\sigma I\). Thus a single residue at numerical modulus \(O(n)\), independently of \(u\), costs only polynomially many filtration calls before the rank-\(d\) finishing solves. The \(kM_0\) version above keeps the list of residues bounded by four even when the numerical classical modulus is large. [Joint finite-image calculation for general character rows](PROJECTED_DYADIC_CHARACTER_EQUATIONS_FOR_SHORTEST_WORDS.md)

Solving **both** equations directly at \(M_0>2k\) gives a count independent of the numerical modulus. In the homogeneous kernel every fixed unit has the unique form \(v=z+(M_0/2)w_0\) where \(z\) is Gaussian modulo \(M_0\) and \(w_0\) is determined by the negative-cycle bits. As \(k\) is even and \(\sigma v=v\bmod M_0\), its norm is \(v^k=z^k\bmod M_0\). Apply the closest-root argument to \(z^k=1\bmod M_0\) to get \(z=\omega\bmod M_0/k\), with \(\omega\in\mu_k(E)\) because \(\gamma z=z\) and \(M_0/k>2\). Conversely every one of the \(k^2\) Gaussian lifts of each \(\omega\) satisfies the congruence. Indeed for \(a=\log_2(M_0/k)>1\), the \(j\)-th nonconstant binomial term at \(\omega+2^a b'\) is divisible by \(2^{v_2(k)-v_2(j)+aj}\), hence by \(M_0\). The residue classes for distinct \(\omega\) are disjoint. All negative-cycle bits are free. The joint kernel, and thus every nonempty solution coset, has exact size
\[
                      \frac{n^2}{4}\,\gcd(k,4)\,k^2 .
\]
Use the finite presentation to find one solution, then enumerate precisely these Gaussian lifts and cycle bits. Consequently even the larger classical LLL threshold requires input precision only \(M_0>2^{(n+1)/2}n\) itself and polynomially many scalar LLL calls per residue. The smaller list at precision \(kM_0\) remains available when fewer calls are preferable.

## A nonunit first shell in degree eight

Let \(n=8\), \(u=1\), \(I=R\), \(b=1\), \(\alpha=1/(\pi\bar\pi)\). The lattice is isometric to \(\pi^{-1}R\) with its coefficient metric. Its nonintegral coset has all eight coefficients half-integral, so its minimum grade is two. The original first words are exactly \(\pi\zeta^j\), \(0\le j<16\), of grade one. For \(x=\pi\), the power-basis coefficients of its mixed ratio are
\[
    (-3,-1,2,3,0,-3,-2,1).
\]
They follow by reducing \((1-\zeta)(1-\zeta^9)/(1-\zeta^5)^2\). Rotation by \(\zeta^j\) multiplies a mixed ratio by \(\zeta^{j(5-1)(5^u-1)}\), which here is one for all \(j\). The sixteen words give four distinct values of \(\gamma x/x\) and four Gaussian lines. An exact PARI/GP Gram-LLL check with \(M=2^{20}\) gave first-vector grade two and the displayed exact ratio. The graph basis used the blocks \((M\,\mathrm{Id},\,[C];0,\,\mathrm{Id})\), where \([C]\) is coefficient multiplication by the displayed residue. A separate finite-unit calculation constructed the 55 triangular generators at \(M=128\), solved both modular equations, and found that its four Gaussian phases modulo \(M_0=32\) exactly matched the residues of the sixteen first words. With the input precision reduced to \(32\) itself, the exact index of the two-equation image in the 39-generator presentation gave \(1024\) kernel residues, as predicted.

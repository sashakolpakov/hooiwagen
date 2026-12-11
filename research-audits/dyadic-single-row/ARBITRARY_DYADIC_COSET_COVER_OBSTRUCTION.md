# Exponentially many coset tests at an actual empty grade

Alexander Kolpakov

Local research note, 8 December 2026. This is a counterexample to a uniform small-coset-cover bound for a specified native half-field cut. It allows **all** affine module cosets and fractional covers, including predicates chosen adaptively from the whole input. The parent is homogeneous, has fixed ring rank two, and has an explicitly proved minimum. Its planar structure gives an easy exact solver, so this is not an SVP hardness result or an obstruction to preprocessing or changing the cut.

The construction arose while auditing [conflict-driven glue partitions](CONFLICT_DRIVEN_GLUE_PARTITIONS.md). The module action, minimum, and local Smith-form counting argument were independently checked. No experiments or published-manuscript changes are used.

## 1. A native marked parent

Let \(E=\mathbb Q(\eta)\) be a dyadic cyclotomic field of degree \(m\ge2\), with \(\eta^m=-1\), and \(O=\mathbb Z[\eta]\). Put \(K=E(\zeta)\), \(\zeta^2=\eta\), and \(R=O[\zeta]\). The coefficient metric is \(q_0(\sum_{j<m}a_j\eta^j)=\sum_j a_j^2\).

Choose a dyadic integer \(T\ge4\), set \(M=T^2\), and define
\[
 K_0=\begin{pmatrix}0&\eta\\1&0\end{pmatrix},\qquad
 A=\begin{pmatrix}0&\eta(1+T)\\1-T&0\end{pmatrix}.
 \tag{1}
\]
Use the homogeneous lattice
\[
 \Lambda_T=\{(u,v)\in O^2\oplus O^2:v\equiv Au\pmod{MO^2}\},
 \qquad q(u,v)=q_0(u)+q_0(v).
 \tag{2}
\]
Since \(A^2=\eta(1-T^2)I\), the isometry \(J(u,v)=(v,\eta u)\) preserves (2). It is multiplication by \(\zeta\) under the identification \((u,v)\mapsto v+\zeta u\in R^2\). Thus (2) is a genuine rank-two \(R\)-module with its native even/odd half-field cut.

Both arm projections are \(O^2\), both pure sublattices are \(MO^2\), and the common glue is
\[
 C=(O/MO)^2,\qquad \phi_1(u)=u\bmod M,\qquad
 \phi_2(v)=A^{-1}v\bmod M.
 \tag{3}
\]
The inverse exists modulo \(M\). These are written data, with no hidden chart or unknown ideal. In graph coordinates \((u,z)\), where \(v=Au+Mz\), the mark is the integral matrix
\[
                  \begin{pmatrix}A&MI\\\eta I&-A\end{pmatrix}.
 \tag{4}
\]
Its entries and the Gram have polynomial bit length in \(m\) and \(\log T\).

## 2. The exact first grade

Pair \(u_1\) with \(v_2\), and \(u_2\) with \(\eta^{-1}v_1\). Multiplication by \(\eta\) is a signed coefficient permutation. The lattice becomes an orthogonal sum of \(2m\) ordinary planar lattices with slopes \(1-T\) or \(1+T\) modulo \(T^2\).

For slope \(1-T\), a basis is \((1,1-T),(T+1,1)\). For slope \(1+T\), use \((T-1,-1),(1,T+1)\). Their determinants have absolute value \(T^2\), and their Grams are
\[
 \begin{pmatrix}a&\pm2\\\pm2&b\end{pmatrix},
 \qquad a=T^2-2T+2,\quad b=T^2+2T+2.
 \tag{5}
\]
A nonzero vector with second basis coefficient zero costs at least \(a\). If that coefficient is nonzero, completing the square gives cost at least \(b-4/a>a\). Hence
\[
 \mu(\Lambda_T)=T^2-2T+2,\qquad B=\mu(\Lambda_T)-1=(T-1)^2
 \tag{6}
\]
is a genuinely empty nonzero cap. The pure-arm minima are \(M^2=T^4>B\).

The ordinary dimension is \(4m\), and the index in the coefficient cube is \(M^{2m}=T^{4m}\). Thus
\[
             g(\Lambda_T)=\operatorname{covol}(\Lambda_T)^{2/(4m)}=T^2.
 \tag{7}
\]
The normalized minimum tends to one. This family deliberately retains easy planar ancestry.

## 3. Cheap incompatible pairs with distinct low residues

Choose an integer \(R_0\) with \(2R_0<T\) and \(4mR_0^2\le B\). Let \(\mathcal X\) be the nonzero \(x\in O^2\) whose \(2m\) coefficient coordinates lie in \([-R_0,R_0]\). Then
\[
                     |\mathcal X|=(2R_0+1)^{2m}-1.
 \tag{8}
\]
For each \(x\), the physical arm words \(x,K_0x\) have total cost \(2q_0(x)\le4mR_0^2\le B\). Their labels are
\[
 c_x=x\bmod M,\qquad
 d_x=A^{-1}K_0x=
           \begin{pmatrix}1+T&0\\0&1-T\end{pmatrix}x\bmod M.
 \tag{9}
\]
These labels differ: equality would force \(x\in TO^2\), impossible for a nonzero point of the displayed box. However, \(c_x=d_x\pmod{TC}\). Distinct \(x\)'s have distinct common prefixes in \(C/TC\), since \(2R_0<T\).

These are actual critical pairs of arm minima, not an abstract cost table. Both representatives have centered coefficient coordinates modulo \(M\), so they minimize their respective arm cosets. The upper bounds alone would also suffice for the argument. No pair is a compatible parent word, consistently with (6).

## 4. Every affine coset separates few pairs

Let \(H=h+U\) be **any** affine \(O\)-coset in \(C\). It separates a pair when precisely one endpoint lies in \(H\). If \(TC\subseteq U\), it separates none of the pairs.

Otherwise put \(e=v_\pi(T)\), where \(\pi=1-\eta\); then \(2^e=N_E(T)=T^m\). The ring modulo \(T^2\) is a finite principal chain ring of length \(2e\). Smith form for the arbitrary submodule \(U\subseteq C\) has two exponents \(a_1,a_2\in[0,2e]\), including zero summands at the endpoint \(2e\). The ambient coordinate change preserves \(TC=\pi^eC\). Because \(TC\nsubseteq U\), at least one exponent exceeds \(e\), and that coordinate vanishes modulo \(TC\). Consequently
\[
                  |\operatorname{im}(U\longrightarrow C/TC)|
                           \le |O/TO|=T^m.
 \tag{10}
\]
The affine image of \(H\) has the same cardinality bound. Both endpoints of a pair have the same prefix. If \(H\) separates them, that prefix lies in its affine image. There is only one chosen pair per prefix. Thus **every affine coset separates at most \(T^m\) of the pairs in (8)**. Nonfree submodules and arbitrary input-dependent orientations are included.

## 5. Fractional and integral certificate costs

For any nonnegative weights on affine cosets satisfying
\[
              \sum_{H\text{ separates }(c_x,d_x)}z_H\ge1
                           \quad(x\in\mathcal X),
\]
summing (10) gives
\[
                 \kappa:=\sum_Hz_H
                     \ge\frac{(2R_0+1)^{2m}-1}{T^m}.
 \tag{11}
\]
Equivalently, weight \(T^{-m}\) on each implicit grid pair is a feasible fractional-packing certificate. The proof does not enumerate the grid.

Every empty-cap certificate based on a bank of these predicates and independently minimized arm costs on its cells must separate these pairs. Otherwise the cell containing both labels has arm floors summing to at most \(B\). The same necessity holds for an indicator-matching LP: point masses at an unseparated pair are feasible at cost at most \(B\). Arbitrary functions of the same predicate vector cannot separate such a pair either.

Naming \(s\) additional literal classes removes at most \(s\) pairs, because different pairs have different prefixes. Hence the remaining cover still requires \(\kappa\ge(|\mathcal X|-s)/T^m\). Root-orbit exceptions must be charged by the number of labels removed.

## 6. Growing degree with polynomial numerical height

For every dyadic \(m\ge2\), take
\[
                      T=16m,\qquad R_0=\lfloor4\sqrt m\rfloor.
\]
Then \(2R_0<T\) and
\[
             4mR_0^2\le64m^2=T^2/4<(T-1)^2.
\]
Also \(2R_0+1\ge8\sqrt m-1\ge7\sqrt m\), so
\[
                  \kappa\ge(49/16)^m-(16m)^{-m}>2^m.
 \tag{12}
\]
The parent field degree is \(n=2m\). Thus every certifying affine-coset bank has more than \(2^{n/2}\) predicates, on a ring-rank-two family with polynomial numerical basis, Gram and mark entries. This is not caused only by enormous binary-written coefficients at fixed degree.

For a separate fixed-degree height control, set \(m=2\), let dyadic \(T\to\infty\), and take \(R_0=\lfloor T/4\rfloor\). Then \(4mR_0^2\le T^2/2<B\), and (11) gives \(\kappa=\Omega(T^2)\), with ordinary dimension eight and entry bit length \(O(\log T)\).

## 7. Scope and verification

The lower bound holds at the actual last empty integer grade against all affine \(O\)-cosets for the displayed native cut. It includes fractional covers, adaptive predicate selection, indicator LPs and cell-floor certificates. It does not bound a different representation, another cut, a direct computation using the full Gram, or preprocessing that recognizes the planar decomposition. Formula (5) itself solves this family.

The construction, exact minimum, determinant and fractional-cover count were independently audited algebraically. No fresh empirical inputs, timing runs or numerical success rates are claimed. The published manuscript is unchanged.

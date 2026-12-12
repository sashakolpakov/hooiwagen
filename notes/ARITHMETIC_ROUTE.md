The target remains the full exact-SVP algorithm stated in
[RESEARCH.md](RESEARCH.md). The constructions here supply exact arithmetic
preprocessing and a complete quartic solver. They do not cover every integral
cyclotomic module, and they establish no universal quasipolynomial quantum bound.

Suppose the **given** integral basis is the free coefficient basis of
\(R_k^r\), with its standard negacyclic scalar action. Write a basis index as
\((a,i)\), \(0\le a<r\), \(0\le i<n\). Compute

\[
d=\gcd\bigl(n,\{i-j:G_{(a,i),(b,j)}\ne0\}\bigr),\qquad n'=n/d.
\tag{1}
\]

Because \(n\) is a power of two, so is \(d\). Group the coefficient indices by
their residue modulo \(d\). Cross-residue Gram entries vanish by (1), and
\(J\)-invariance identifies the \(d\) diagonal blocks. The full permutation
identity is

\[
P^{\mathsf T}GP=I_d\otimes G',\qquad
E(x)=\sum_{j=0}^{d-1}E'(x_j),\qquad
(n,r)\longmapsto(n',r).
\tag{2}
\]

This preserves ring rank while reducing field degree when \(d>1\).
A shortest vector in one block, inserted with zeros elsewhere, solves the
original SVP. Any nonzero block of a shortest original vector solves the smaller
problem. [OrthogonalBlocks.lean](../formalization/OrthogonalBlocks.lean) proves these two
maps for every finite number of identical positive integral-energy blocks.
The coordinate reindexing and extraction of (2) from \((G,J)\) are mathematical
arguments and exact Python checks, not Lean constructions of the original
`IntegralCyclotomicLattice` type.

[arithmetic_descent.py](../code/experiments/arithmetic_descent.py) computes \(d\),
extracts \(G'\), and checks **every entry** of (2). It also tests a full-support
form for which \(d=1\), so this criterion supplies no smaller instance.
An arbitrary basis or nonfree module requires an additional certified
identification before this branch applies. Quantum Fourier diagonalization
alone does not provide that identification or an integral block decomposition.

For a quartic free rank-one coefficient metric, put

\[
T^4=-I,\qquad
G(c,a)=cI+a(T+T^{\mathsf T})
=\begin{pmatrix}
c&a&0&-a\\a&c&a&0\\0&a&c&a\\-a&0&a&c
\end{pmatrix},
\qquad c>0,\quad c^2>2a^2.
\tag{3}
\]

These are exactly the symmetric positive-definite integral metrics invariant
under the standard quartic scalar action. This classification and the
positive-definiteness equivalence are not formalized. The algorithm below is
proved directly for every integer pair satisfying the two displayed inequalities.

Set \(s=T-T^3\), so \(s^2=2I\), and

\[
U_+=I+s,\qquad U_-=s-I,\qquad U_+U_-=U_-U_+=I.
\tag{4}
\]

They are integral unimodular maps, multiplication by \(1+\sqrt2\) and its
inverse. Their exact transported metrics are

\[
\begin{aligned}
q_{c,a}(U_-v)&=q_{3c-4a,\,-2c+3a}(v),\\
q_{c,a}(U_+v)&=q_{3c+4a,\,2c+3a}(v).
\end{aligned}
\tag{5}
\]

Call a pair reduced when \(c\ge2|a|\). For reduced pairs,
\(\lambda_1^2=c\), attained by the coordinate unit. An elementary certificate is

\[
\|v\|^2\ge1,\qquad
\|v\|^2+\langle v,Tv\rangle\ge1,\qquad
\|v\|^2-\langle v,Tv\rangle\ge1
\quad(v\ne0).
\tag{6}
\]

The latter two inequalities follow from the positive even integer energies
\(\|v+Tv\|^2\) and \(\|v-Tv\|^2\).

For a nonreduced pair, use the first line of (5) if \(a\ge0\), and the second
otherwise. Write the new pair as \((c',a')\). Then

\[
0<c'<c,\qquad c'^2-2a'^2=c^2-2a^2>0,
\qquad
c'<2|a'|\Longrightarrow5c'<c.
\tag{7}
\]

Thus all nonterminal reductions contract geometrically. Accumulate the maps
\(U_\pm\), stop at a reduced pair, and transport its coordinate-unit solution
back to the original form. The coordinate algorithm, its correctness, both
metric identities, and the contraction estimates are kernel-checked in
[QuarticReduction.lean](../formalization/QuarticReduction.lean). In particular the actual
Lean solver uses a binary-length fuel bound:

```lean
def budget (c a : ℤ) : ℕ :=
  if Reduced c a then 1 else c.toNat.log2 + 2

def exactSVP (c a : ℤ) : Vec := solve (budget c a) c a

theorem exactSVP_correct (c a : ℤ) (hv : Valid c a) :
    IsShortest c a (exactSVP c a)
```

The number of iterations is bounded in Lean. Polynomial bit complexity follows
mathematically: parameter sizes decrease, each change-of-basis matrix has fixed
small entries, and the accumulated output has \(O(\log(c+1))\)-bit coordinates.
There is no formal bit-operation cost model. This is a coordinate realization
of known unit reducibility at conductor eight; no novelty is claimed for that
property. See [Porter--Ling--Sarti--Leibak](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.1327/).

The [retained implementation checks](../code/experiments/arithmetic_descent.json) include
45 independently enumerated quartic forms, 11,024 checked integer vectors,
18 unit-transformed forms with inputs up to 5,211 bits, and ten exact block
descent cases through degree 64. The full Gram transport and an explicit integer
inverse of the accumulated transformation are checked on every quartic case.

For the spectral benchmark family
\(G=7I+4(T^{n/4}+T^{-n/4})\), (2) reduces directly to \((c,a)=(7,4)\), and one
unit step gives \((5,-2)\). A shortest vector is

\[
-1+X^{n/4}-X^{3n/4},\qquad q_G=5.
\tag{8}
\]

These inputs therefore have an exact arithmetic solution before any
Hamiltonian evolution. They remain checks of the spectral construction, with
no evidence about the general quantum runtime.

Unit-only optimization cannot extend to every conductor. An explicit family,
also appearing in the [unit-reducibility literature](https://arxiv.org/pdf/2311.16870),
is

\[
B=I+T,\quad A=2B^{-1}=\sum_{j=0}^{n-1}(-T)^j,\quad G=A^{\mathsf T}A
\qquad(n=2^k\ge4).
\tag{9}
\]

Here \(AB=BA=2I\), every entry of \(A\) is odd, and \(A\mathbb Z^n\) consists
of vectors whose coordinates all have the same parity. Consequently

\[
\lambda_1(G)^2=4,\quad q_G(1+X)=4,\qquad
\min_{u\in R_k^\times}q_G(u)=q_G(1)=n.
\tag{10}
\]

For even coordinate parity the least nonzero squared norm is four; odd parity
costs at least \(n\). Every unit has odd image under \(R_k\to\mathbb F_2\),
\(X\mapsto1\). Thus the restriction to units loses exactness for \(n\ge8\).
The integer matrix certificates for degrees four through 64 are retained in
the same experiment output; the all-degree argument is mathematical, not Lean.

An investigated rank-one hypothesis allowed the ramified prime
\(\pi=1+\zeta\) as well as units:

\[
\boxed{\quad
\min_{0\ne x\in R_k}q_G(x)
\stackrel{?}{=}
\min_{0\le j<n}\ \min_{u\in R_k^\times}q_G(\pi^ju).
\quad}
\tag{11}
\]

This statement is **false**, already in degree 16 and ring rank one. The
[counterexample](DYADIC_COUNTEREXAMPLE.md) has minimum ten and excludes every
dyadic unit from the minimum. The bounded degree-eight searches below did not
detect this obstruction. The range \(j<n\) would be necessary for a shortest
vector, since \(\pi^n\) is associated to \(2\), and twice another nonzero vector
cannot be shortest. The ramified-prime reduction already proved in
[RAMIFIED_ROUTE.md](RAMIFIED_ROUTE.md) permits all primitive affine-coset tails;
it does not prove that these tails may be restricted to global units.

[sunit_probe.py](../code/experiments/sunit_probe.py) exhausts all degree-eight forms
\(G=I+B^{\mathsf T}B\) with an integral scalar operator polynomial satisfying
\(\|B\|_{\rm coeff}^2\le8\). There are 665 distinct such Gram forms.
The bound \(G\ge I\), with coordinate-unit energy at most nine, makes a complete
integer ball of 33,808 nonzero points sufficient for every input. Every tested
form has a shortest vector of algebraic norm a power of two, checked by exact
multiplication determinants. [The output](../code/experiments/sunit_probe.json) contains
no counterexample to (11) in this bounded family. This is finite evidence, not
a proof of (11) for arbitrary metrics or growing degree.

A [second probe](../code/experiments/unit_cone_probe.py) searches beyond the
\(I+B^{\mathsf T}B\) family by optimizing 879 non-dyadic autocorrelation
objectives against the dyadic-unit candidates. Its
[floating-point linear programs](../code/experiments/unit_cone_probe.json) found no
counterexample with \(1\le c\le4\), \(|a_i|\le4\), and the imposed spectral
margin \(\lambda_{\min}\ge1/9+0.005\). A proposed counterexample would require
the independent integer energy, determinant, and Sylvester checks in the
script before being reported. No counterexample was obtained, so this search
provides no exact cone-coverage theorem.

Exact minimization over the unit group would also have been a separate
problem. The [Lenstra--Silverberg algorithm](https://arxiv.org/abs/1706.07373)
recovers a generator when its polarized ideal and exact relative norm are
specified. It does not supply the minimizing norm required here. Neither a
computed unit-group basis nor principal-ideal recognition is being used as an
unproved shortest-vector oracle.

The full universal quasipolynomial quantum construction remains incomplete.

A subsequent [prime-17 scalar descent](PRIME17_DESCENT.md) gives an explicit
metric-independent shortening identity and membership test for eight scalar
divisors. Its checked Hermitian-module theorem allows arbitrary degree and rank
once a primitive sixteenth-root scalar is present. It does not assume (11).

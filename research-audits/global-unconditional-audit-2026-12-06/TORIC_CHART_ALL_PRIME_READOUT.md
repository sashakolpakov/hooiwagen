# All-prime readout of supplied scalar toric closures

**Status.** Analytic continuation, 2026-12-07. The mathematical construction
received pre-write checks from the root, proof auditor, results auditor,
and Socratic peer. The base theorem passed full saved-text reviews by the
root, proof auditor, and Socratic peer. The affine-closure strengthening
also passed full saved-text reviews by the proof auditor and Socratic
peer. No mathematical executable, import, experiment, verifier,
or frozen replay was run.
Only this new note was written.

A supplied scalar Laurent-monomial family of ordinary exponent rank $q$
has a covering list of reductions modulo **every** prime $p$, of total
cost $(1+Np)^{O(q)}$ times a fixed polynomial in its written data.
The list covers every integer point of the family's **affine Zariski
closure**, including boundary points with zero coordinates. Parameters or
written constants may have nonzero $p$-adic valuation. There is no separate
good-prime or parameter-denominator coverage assumption, and no extra
zero-support enumeration.

Composing this list with the existing original-frame readouts gives
original lattice words in the same cost regime. This is a theorem for a
**supplied family**. It does not acquire a minimum-containing family, bound
the scalar rank of one on arbitrary lattice inputs, or establish global
unconditional quasipolynomial exact SVP.

## 1. Input, scalar rank, and the precise output

There are $N$ scalar coordinates and $s$ nonzero algebraic parameters:

$$
 z_i=C_i\prod_{j=1}^s u_j^{a_{ij}},\qquad
 u_j\in\overline{\mathbb Q}^{\,\times},\qquad
 C_i\in\mathbb Q^\times,\qquad
 A=(a_{ij})\in\mathbb Z^{N\times s}.                         \tag{1}
$$

The exponents are signed binary integers. Put
$q=\operatorname{rank}_{\mathbb Q}A$. This is an ordinary **scalar
exponent-matrix rank**, not a module rank over a cyclotomic field.
The constants may be written explicitly as nonzero rationals, or as
compact products

$$
                  C_i=\prod_\ell c_\ell^{b_{i\ell}},
 \qquad c_\ell\in\mathbb Q^\times,\quad b_{i\ell}\in\mathbb Z, \tag{2}
$$

with explicit rational seeds and signed binary exponents. All these written
bits are charged. There is no additive arithmetic-circuit constant oracle:
computing the valuation and leading unit of a large cancellation is not
silently included. General compressed exponent circuits are likewise not
part of the signed-binary exponent interface.

Let $T_C$ be the image of (1) over $\overline{\mathbb Q}$ and let
$X_C=\overline{T_C}^{\,\mathrm{Zar}}\subseteq
\mathbb A^N_{\overline{\mathbb Q}}$ be its affine Zariski closure.
The algorithm uses the written matrix and constants; it does not construct
an expanded ideal of equations for $X_C$.

Given any prime $p$, the algorithm constructs a finite list
$\mathcal L_p\subseteq\mathbb F_p^N$ such that

$$
 z\in X_C\cap\mathbb Z^N
 \quad\Longrightarrow\quad
 z\bmod p\in\mathcal L_p.                                  \tag{3}
$$

The list can contain additional residues. It is a covering list, not a
test for membership in the exact characteristic-zero image or its closure.
A coordinate
prescribed identically zero can be removed first and restored as zero in
every output. In (1) all remaining constants and the parameters defining
the torus are nonzero. Their finite affine boundary points are included
through $X_C$. In particular, zero parameters in a polynomial monomial
map are covered at no extra cost. A Laurent expression with a zero
parameter in a negative power is not assigned a value by this statement;
any finite affine limit that belongs to $X_C$ is nevertheless covered.
Sections 2--4 first establish the torus-point specialization, and Section
4a proves the extension to all integer points of $X_C$.

## 2. Computing valuations and leading units without expanding constants

Write

$$
                  C_i=p^{w_i}c_i,\qquad
                  w_i=v_p(C_i)\in\mathbb Z,                 \tag{4}
$$

where $c_i$ is a rational $p$-unit. Compute its nonzero residue
$\bar c_i\in\mathbb F_p^\times$.
For an explicitly written rational, divide its numerator and denominator
by powers of the known prime $p$; no integer factorization is needed.
For (2), compute

$$
 w_i=\sum_\ell b_{i\ell}v_p(c_\ell),\qquad
 \bar c_i=\prod_\ell
 \overline{p^{-v_p(c_\ell)}c_\ell}^{\,b_{i\ell}}.             \tag{5}
$$

The second formula uses finite-field binary exponentiation and inversion.
The first uses integer arithmetic on the binary exponents. The bit lengths
of the valuations are polynomial in the written input, even when their
numerical values are large. The expanded rational $C_i$ need never be
constructed. These operations have a fixed polynomial bit cost.

If $z$ is an integral target in $T_C$, extend $v_p$ to a number
field containing its parameter witness and put
$\lambda_j=v_p(u_j)\in\mathbb Q$. Then

$$
        t=w+A\lambda\in\mathbb Q_{\ge0}^N,\qquad
        t_i=v_p(z_i).                                     \tag{6}
$$

Its active set is $I=\{i:t_i=0\}$. The other coordinates have positive
valuation and reduce to zero. Actual target valuations are integers, but
allowing all rational feasible vectors in (6) only enlarges the covering
list.

## 3. Enumerating all active sets in exponent rank $q$

Compute a rational column basis $F\in\mathbb Q^{N\times q}$ of $A$.
The relevant affine space is $w+\operatorname{col}_{\mathbb Q}A$, with
coordinate forms

$$
                        \ell_i(x)=w_i+F_i x,\qquad x\in\mathbb Q^q.
$$

Enumerate subsets $J\subseteq\{1,\ldots,N\}$ of size at most $q$ whose
rows $F_j$ are linearly independent. Include the empty subset. For each:

1. Solve $\ell_j(x)=0$ for $j\in J$; discard an inconsistent system.
2. Let $H_J$ be its affine solution space. Compute the set $I_J$ of
   coordinates whose affine forms vanish identically on $H_J$.
3. Test whether $H_J$ contains a point with
   $\ell_i(x)>0$ for every $i\notin I_J$.

The last step is an exact rational linear-programming feasibility problem.
For example, add a variable $\epsilon$, require
$0\le\epsilon\le1$ and $\ell_i(x)\ge\epsilon$ off $I_J$, and test whether
the optimum is positive. If there are no off-set coordinates, ordinary
affine feasibility suffices. The bounded objective attains its optimum
when feasible, and rational LP has polynomial bit complexity in the
written matrix and valuation data.

Every feasible active set occurs. To prove this, take a point of (6) with
active set $I$ and choose $J\subseteq I$ whose rows form a basis of the
linear span of the active rows. Consistency at the given point shows that
every active affine form vanishes on $H_J$. An inactive form cannot vanish
identically there, since it is positive at that point. Thus $I_J=I$, and
the strict feasibility test succeeds. This also handles zero rows of
$F$: identically zero affine forms are automatically active, positive
constant forms inactive, and negative constants forbid feasibility.

Deduplicate the successful sets. The number of trials is at most

$$
                  \sum_{j=0}^q\binom Nj\le(N+1)^{O(q)}.     \tag{7}
$$

All linear solves, identity tests, and LP computations have fixed
polynomial bit cost. At $q=0$ there is just one trial. This is active-face
enumeration in a $q$-dimensional affine space; it is not enumeration of
all $2^N$ supports.

## 4. Coherent normalization and the saturated residue torus

Fix a true target and its active set $I$. Choose a positive integer $E$
clearing the denominators of every $\lambda_j=v_p(u_j)$. In an algebraic
extension choose one element $\rho$ with $\rho^E=p$ and write

$$
                        u_j=\rho^{E\lambda_j}\eta_j,
                        \qquad v_p(\eta_j)=0.               \tag{8}
$$

The common choice of $\rho$ matters. For $i\in I$, (6) makes the total
power of $\rho$ equal to $-Ew_i$, so it cancels the factor $p^{w_i}$
in $C_i$ exactly. Hence

$$
             z_i=c_i\prod_j\eta_j^{a_{ij}},\qquad
             \bar z_i/\bar c_i
                =\prod_j\bar\eta_j^{a_{ij}}\quad(i\in I).    \tag{9}
$$

The parameter residues $\bar\eta_j$ can lie in an algebraic extension of
$\mathbb F_p$. Nevertheless each normalized target coordinate on the
left lies in $\mathbb F_p^\times$, because $z_i$ is an ordinary integer.
The witness field, $\lambda$, $\rho$, and the $\eta_j$ are used only in
this coverage proof; the algorithm need not acquire them.

Let $A_I$ be the submatrix on the active rows and let
$q_I=\operatorname{rank}_{\mathbb Q}A_I\le q$.
Compute a basis matrix

$$
 B\in\mathbb Z^{|I|\times q_I},\qquad
 B\mathbb Z^{q_I}
   =\operatorname{col}_{\mathbb Q}(A_I)\cap\mathbb Z^{|I|}.   \tag{10}
$$

Integer normal forms compute this saturation and an integer matrix
$D\in\mathbb Z^{q_I\times|I|}$ with $DB=I_{q_I}$. Such a left inverse
exists because the saturated column lattice is a primitive direct
summand. Their bit lengths and construction costs are polynomial in the
written exponent matrix. Also $A_I=BC$ for an integral matrix $C$ of full
row rank $q_I$.

Over $\overline{\mathbb F}_p$, the torus map defined by $C$ is surjective.
Indeed Smith form reduces it to independent positive power maps, and
every nonzero algebraic element has a root of each positive order. This
remains true when $p$ divides a Smith invariant: inseparability does not
prevent surjectivity on algebraically closed points. Thus the geometric
image of $A_I$ is exactly the image of

$$
 \phi_B:(\overline{\mathbb F}_p^\times)^{q_I}
           \longrightarrow(\overline{\mathbb F}_p^\times)^{|I|},
       \qquad \phi_B(v)_i=\prod_jv_j^{B_{ij}}.               \tag{11}
$$

Every $\mathbb F_p$-rational point of this image already has
$\mathbb F_p^\times$ parameters. If $r=\phi_B(v)$ has coordinates in
$\mathbb F_p^\times$, then

$$
                  v_j=\prod_{i\in I}r_i^{D_{ji}}
                         \in\mathbb F_p^\times,             \tag{12}
$$

because $DB=I$. This is the reason for saturating. Enumerating the
original parameters of $A_I$ only over $\mathbb F_p^\times$ could miss
targets; the map $u\mapsto u^2$ over an odd prime is the simplest example.

For this active set, therefore, enumerate
$v\in(\mathbb F_p^\times)^{q_I}$ and output

$$
       a_i=
       \begin{cases}
       \bar c_i\prod_{j=1}^{q_I}v_j^{B_{ij}},&i\in I,\\
       0,&i\notin I.
       \end{cases}                                       \tag{13}
$$

Equations (9)--(12) prove that every target with this active set occurs.
This includes $I=\varnothing$ and $q_I=0$: the empty parameter list gives
one fixed output tuple. All arithmetic in (13) uses signed binary
exponents, reduced modulo $p-1$ when convenient.

There is also a low-degree chart presentation of the same residue family.
Replace each $B_{ij}$ by its residue in $\{0,\ldots,p-2\}$. On nonzero
parameters the resulting monomials agree with (13), and their total
degree is at most $q_I(p-2)$. These charts can be supplied to an existing
finite-field prefix algorithm. Extending their parameter domain to include
zero can add candidates and is safe for covering readout, but it does not
strengthen the coverage claim about the original characteristic-zero
family.

## 4a. The same compiler covers the full affine closure

Take an arbitrary $z\in X_C\cap\mathbb Z^N$ and let
$J=\{i:z_i\ne0\}$, with complement $O$. Coordinatewise division by the
nonzero constants $C_i$ identifies $X_C$ with the affine closure of the
untranslated monomial image. Put $r_i=z_i/C_i$.

First, the surviving tuple $r_J$ lies in the torus image of $A_J$ over
$\overline{\mathbb Q}$. Every integer relation between the exponent rows
indexed by $J$ gives a binomial involving only these coordinates. It
vanishes on the monomial image, hence on its affine closure. Since all
$r_j$ on $J$ are nonzero, it gives the corresponding multiplicative
identity for $r_J$. Smith form shows that these character relations
characterize the torus image over an algebraically closed field: the
remaining independent power maps are surjective. Consequently there
are nonzero algebraic $u_1,\ldots,u_s$ such that

$$
                    z_i=C_i\prod_j u_j^{a_{ij}}\quad(i\in J).
$$

For $J=\varnothing$ this is an empty condition, and one may take all
$u_j=1$. No witness is computed by the algorithm.

Second, there is a rational vector $\kappa\in\mathbb Q^s$ such that

$$
                     A_J\kappa=0,\qquad A_O\kappa>0.
$$

If $O$ is empty, take $\kappa=0$. Otherwise the alternative for a strict
homogeneous linear system says that failure of this system gives
$0\ne b\in\mathbb Q_{\ge0}^{O}$ and $a\in\mathbb Q^J$ with
$A_O^{\mathsf T}b+A_J^{\mathsf T}a=0$. Clear denominators. This integer
relation yields a binomial $X^{v^+}-X^{v^-}$ vanishing on the monomial
image. Its positive monomial has an outside factor, because $b$ is
nonzero and nonnegative, while its negative monomial is supported
entirely on $J$. At $r$, the first side is zero and the second is
nonzero, contradicting $r$ being in the affine closure. This proves the system feasible.
Scaling permits $\kappa$ to be integral.

Fix the prime $p$, extend its valuation to the witness field, and set
$\lambda_j=v_p(u_j)$. For a sufficiently large positive integer $M$,
replace the witness by

$$
                         u'_j=p^{M\kappa_j}u_j.
$$

On $J$, the outputs remain **exactly** the original integers $z_i$ because
$A_J\kappa=0$. On $O$, the new monomial outputs have valuation
$w_i+A_i\lambda+M A_i\kappa>0$. Thus the vector
$w+A(\lambda+M\kappa)$ is feasible for the same face enumeration, with
active set precisely

$$
                         I=\{i\in J:v_p(z_i)=0\}.
$$

The new outside outputs need not be ordinary integers; they are
$p$-integral algebraic numbers of positive valuation. That suffices:
their reductions are zero, while the active outputs are the original
integers $z_i$ and have residues in $\mathbb F_p^\times$.
Apply the coherent normalization (8)--(9) to $u'$. The normalized active
residue tuple lies in the same saturated torus (11) and has
$\mathbb F_p^\times$ parameters by (12). Therefore (13) contains exactly
$z\bmod p$ among its outputs.

This is a coverage proof for the **unchanged algorithm**. It neither
enumerates $J$ nor computes $u,\kappa,M$ or the defining binomials.
Its successful active set is already among the trials of Section 3.
It includes zero-atom values of ordinary polynomial monomial maps and
all other finite affine boundary points, without a separate $2^s$ or
$2^N$ support loop.

## 5. Total cost and exact family coverage

There are at most $(N+1)^{O(q)}$ successful active-set trials, each with
at most $(p-1)^{q_I}\le p^q$ parameter tuples. Therefore

$$
 |\mathcal L_p|\le (1+Np)^{O(q)},\qquad
 T_p\le(1+Np)^{O(q)}
       \operatorname{poly}(N,s,\text{written bits}).         \tag{14}
$$

The polynomial exponent on written bits is absolute and fixed. It
includes the constant seeds, binary exponents, the prime, normal forms,
exact LP, and modular powering. In particular the numerical sizes of the
exponents, expanded constants, and $p$-adic valuations do not occur as
loop bounds. The numerical prime $p$ is charged by (14).

When $q$ is polylogarithmic and $N,p$ are bounded polynomially, or more
generally quasipolynomially, in the dimension parameter, (14) is
quasipolynomial in dimension times a fixed polynomial in the original
written bits. A bank of supplied families costs the sum of these bounds,
including construction of the bank. No successful prime has to be selected
after learning a target: (3) holds for every prime, even when $p$ divides
written constant numerators, denominators, or nonzero exponent minors.

The theorem does not assert that every tuple in (13) lifts to an ordinary
integral characteristic-zero target in the supplied closure. Extra
algebraic or residue solutions may remain. In the lattice applications
below they only produce additional original words that pass the physical
checks. Consequently an empty passing list excludes the covered family
through the tested cap, but exact semantic family membership is not
computed.

## 6. Original-frame and modular-power applications

The [original short frame](ORIGINAL_FRAME_POWER_READOUT.md) gives integral
scalar readings of every word through the original cap, with known
coefficient bound $U\le121D^3$, an exact rational inverse, and original
membership and energy checks. Suppose a supplied family (1), together
with any prescribed zero coordinates, has affine closure containing the
scalar coefficient tuple of the desired readings. Choose an input-acquired
prime $p>2U$ of
dimension-polynomial size. Generate $\mathcal L_p$, center each output
coefficient modulo $p$, reject coefficients outside $[-U,U]$, and invert
the original frame. Check original integrality, membership, nonzeroness,
and energy.

Every capped original word whose reading tuple belongs to that
characteristic-zero closure is recovered. This is the exponent-$e=1$ or
$h=0$ readout. The preceding
all-prime proof supplies the missing good-reduction guarantee for this
specific multiplicative chart class; no reduction of arbitrary rational
charts is asserted.

There is a second application when the closure of (1) contains the
**scalar power-basis coefficients** of the integral common-pivot power tuple

$$
                    Z_i=y_j^{e-1}y_i,\qquad e=2^h,           \tag{15}
$$

where $y$ is the original short-frame reading tuple. Use the prime
$p\equiv3\bmod8$, $p>(nU)^2$, acquired by
[ORIGINAL_FRAME_MODULAR_POWER_READOUT](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md).
For every generated residue tuple, that decoder returns at most $4n^2$
original-cap words for its named nonzero pivot. It handles binary-written
$h$ without numerical-$e$ expansion. Trying the $r$ pivots and every
supplied toric family gives the complete covering list of represented
capped words, up to allowed extra physically valid outputs. Its additional
cost is polynomial per residue tuple, plus the existing frame acquisition.

The toric chart descriptions remain charged exactly as in (1)--(2).
The decoder's implicit representation of $2^h$ does not grant an
uncharged general exponent circuit inside $A$ or the constant products.
If an application supplies those data by another compact interface, its
valuation, normal-form, and bit-cost operations require their own proof.

Both applications retain arbitrary invariant metrics and nonfree input
modules through the original frame and its inverse. If the supplied bank
contains at least one global minimum, the least verified output energy
is that global minimum: extra valid words cannot have energy below it.
Without that bank-coverage statement, the algorithm supplies verified
candidates and exact exclusions only for its covered family. It does
not prove the requested global exact-SVP theorem.

## 7. Scalar product tensors, including their boundary points

As a concrete compositional family, index $N=2^\ell$ scalar outputs by
binary strings $b\in\{0,1\}^{\ell}$ and set

$$
                   z_b=c_b\prod_{j=1}^{\ell}u_{j,b_j},
                 \qquad u_{j,0},u_{j,1}\ne0.                \tag{16}
$$

This is a known entrywise mask of a full-support rank-one binary
tensor-train parametrization over the scalars. An arbitrary mask $c_b$
need not itself factorize, so the resulting array need not have tensor-train
rank one. Its scalar exponent matrix still has $2\ell$ columns and rank
$\ell+1$ for $\ell\ge1$: the columns span the constant function one and
the $\ell$ independent bit-coordinate functions. Thus its whole
characteristic-zero integral affine closure has the all-prime
covering-list bound
$(1+Np)^{O(\ell)}$, with arbitrary allowed written heights of the $c_b$.
The one-output case is immediate.

For $\ell\ge1$, the same bound includes rank-one product arrays whose
scalar factors vanish, and the zero array. Replace zero factors by a
variable tending to zero to see that these polynomial product values
belong to the affine closure. Section 4a supplies their all-prime coverage
without enumerating zero-factor patterns.

One may also prescribe signed binary powers on these factors, or append
polylogarithmically many scalar monomial masks
$\prod_\nu t_\nu^{m_{b\nu}}$. Regardless of their numerical exponents,
the scalar rank is at most the total number of atom columns, and (14)
applies with its actual rank. The products can involve every output
coordinate; there is no small coordinate-support assumption.

Higher tensor-train bond dimension introduces sums over paths. Those
additive outputs are not Laurent monomials in the scalar atoms, so this
theorem does not price arbitrary higher-rank tensor networks. Nor can a
field-valued product be counted as one scalar atom without checking the
ordinary scalar coefficient formulas: expanding a cyclotomic product
usually introduces additions. The parameter $q$ in (14) is not the
cyclotomic module rank.

## 8. Antecedents and the remaining bound

[MONOMIAL_PARAMETER_SCALE_CUTS](../../MONOMIAL_PARAMETER_SCALE_CUTS.md),
especially “Several free field parameters” and “From high-precision
multiplicative readings to exact controls,” already uses exponent rank,
unimodular monomial changes, large signed binary exponents, and integer
relation lattices. Its height separation forces root-of-unity relations
or returns field-subspace cuts; the resulting lattice dimension can
still be too large for terminal enumeration. Its treatment of exceptional
projective limits also explicitly prices or specifies the relevant
profiles. None of exponent rank, compact powering, or monomial changes is
new here.

[ALGEBRAIC_CHART_SEARCH](../../ALGEBRAIC_CHART_SEARCH.md) already supplies
covering prefix lists and permits additional physically valid outputs.
[MARKED_SPARSE_QUOTIENTS](../dyadic-single-row/MARKED_SPARSE_QUOTIENTS.md)
already treats arbitrary-height rational families through bounded original
readings, with the total factor and parameter costs charged.
[SIGNED_MULTIPLIER_IDEAL_COMPRESSION](SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md)
already charges independent valuation rows and retains compact signed
products, including its separate kernel-unit ambiguity. Its rank is an
ideal-valuation rank, whereas the rank here is the scalar monomial
exponent rank.

The additional composition in this note is the all-prime valuation-face
enumeration, coherent normalization, and saturated residue-torus
parametrization. They give an **actual finite-field tuple list** of cost
$(1+Np)^{O(q)}$ for every prime, and hence exact physical readout for the
whole supplied integral characteristic-zero affine closure. They do not rely on a
root-of-unity height forcing step, a conjectural prime, or unknown
parameter residues being rational over the base field.

The global obligation is still to acquire from every original marked
lattice a minimum-containing bank whose total construction cost and
charged scalar ranks make (14) quasipolynomial, or to prove a different
affordable global selection method. Existing global relevant-closure
coverage and sparse or full-support tensor constructions remain possible
sources, but no such rank or bank-size bound follows from this theorem.

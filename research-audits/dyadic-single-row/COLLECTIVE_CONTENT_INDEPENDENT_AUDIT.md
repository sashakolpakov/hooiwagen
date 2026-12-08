# Collective content: construction, recovery, and the remaining optimization

Alexander Kolpakov

The latest independently checked simplification is in
[the one-dummy-track section below](#one-dummy-track-and-fixed-modulus-15).
It replaces the logarithmic-copy construction by a single instance with
one extra ring coordinate and fixed modulus 15. At rank at least two,
an affine orbit at the original rank also suffices, including for
nonfree modules. The [explicit residue lift](PROJECTIVE_RESIDUE_LIFT.md)
implements the requisite known algebra directly from the marking;
it does not select the winning vector.
The earlier constructions below remain valid but their rank growth and
branch menus are no longer necessary for these formulations.

The reduction in [COLLECTIVE_CONTENT_OF_MINIMA.md](COLLECTIVE_CONTENT_OF_MINIMA.md)
passes independent checks at SHA-256
af233cdda5b3cd64ba605e7249343dd3fd00af8a23513c9cb8ef61e3c9fd8f30.
It constructs a polynomial family from the public marked Gram and retains
every minimum in at least one family member. It does not lower the field
degree: it increases the ring rank by \(O(\log n)\) and asks for a
minimum-energy row primitive in an ambient projective module, subject to
explicit residue constraints. That optimization is not supplied by the
construction or by the existing routines checked below.

## Arithmetic and finite work

For a nonzero shortest word \(w\), use its intrinsic content
\[
 B=\{a\in K:aw\in L\}^{-1}.
\]
This definition works in every ring rank and without a free basis.
The lattice of multipliers \(B^{-1}\), in the metric
\(q_w(a)=q(aw)/q(w)\), has minimum one. Its standard power-basis vectors
all have energy one, so Hadamard and Hermite give
\(NB\le\gamma_n^{n/2}\le n^{n/2}\).
Each odd prime ideal has norm at least \(2n+1\); consequently fewer
than \(n/2\) distinct odd primes divide \(B\), independently of the
written height.

The source's standard-subfield proof of the half-support bound checks.
All primes above an odd \(p\) extend individually from a standard
degree \(m\le p+1\). If \(g_p\) is their number, the norm of the
contracted \(p\)-part is
\(p^{(m/g_p)\sum_{\mathfrak P\mid p}v_{\mathfrak P}(B)}\).
Hadamard on that field's power basis and Minkowski's ball bound give
\[
 p^{(2/g_p)\sum v_{\mathfrak P}(B)}
 \le\gamma_m\le 2m/\pi_{\rm circ}<p.
\]
The last inequality follows from \(m\le p+1\) and \(p\ge3\).
Thus even the sum of the multiplicities is less than \(g_p/2\).
No restriction on the original metric's shape or the module's rank
enters this scalar-line argument.

Conjugation cannot remove dyadic content. If its valuation is \(j\),
minimality gives \(j<n/2\), since division by \(1+i\) would otherwise
halve the energy. The correct public branch keeps the module \(L\) and
changes its metric to
\[
 G_j=((1-J)^j)^{\mathsf T}G(1-J)^j.
\]
On the true branch \(w/\pi^j\) still has minimum energy \(\mu\) and has
odd content. Every word on every branch decodes by multiplication by
\(\pi^j\) to an original word. Scaling both the module and metric
isomorphically would leave the content unchanged.

For a fixed such minimum, append random conjugations to the identity.
Each of its fewer than \(n/2\) odd divisors survives another uniform
conjugation with probability below one half. This charges the union
bound without any dependence on input height. The deterministic
replacement uses an ordinary expander whose vertices are balanced
labels for automorphisms. The stated Margulis–Gabber–Galil eigenvalue,
lazification, and compression bound give the polynomial family of
length-\(O(\log n)\) walks. This is not an assertion that the growing
abelian Galois group has a bounded-generator Cayley expander.
[Primary expander bound, Theorem 8.2](https://www.ias.edu/sites/default/files/math/csdm/05-06/shoory_expander_graphs_and_their_applications.pdf#page=69)

The quantifiers are \(\forall w\) shortest, \(\exists\) a successful
member of the family. One tuple is not claimed to work for all
shortest words simultaneously. Enumerating every walk charges failed
choices as well; constructing a successful member does not require
knowing \(w\), its content, or its factorization.

## Ambient primitivity is essential

The twisted copies can retain their common integer basis and metric,
with markings \(J^{a_i^{-1}}\). Their dyadic sublattices are literally
the same, because \((1-\zeta^{a_i^{-1}})/(1-\zeta)\) is a unit.
Consequently the repeated integer word satisfies the equal-residue
constraints.

Let \(P\) denote the unglued direct sum and \(M\subset P\) the
equal-residue submodule. The required condition is
\[
                    P\cap KY=RY.
\]
It is exactly unit scalar content in \(P\). Saturation of the \(n\)
integer orbit columns tests it by polynomial-time integer linear
algebra. A zero component would make the common residue zero, placing
the whole row in \(\pi P\), so every admissible row has all components
nonzero. Its energy is at least \(t\mu\). On the correct branch and
walk the repeated stripped minimum attains equality, and every
component decodes to an original minimum.

This is stronger than ordinary integer primitivity and different from
primitivity relative to \(M\). For coefficient \(L=R\) with identical
markings, the vectors
\[
 (1,\ldots,1),\quad \pi e_2,\ldots,\pi e_t
\]
are an \(R\)-basis of \(M\). The vector \(\pi e_1\) has coordinates
\((\pi,-1,\ldots,-1)\), so is primitive in \(M\), while its ambient
content is \(\pi R\). Its energy is two, below the desired \(t\) when
\(t\ge3\). Ordinary primitive-vector SVP in the glue solves the wrong
problem.

## A full profile can already be decoded

There is a useful polynomial-time recovery operation once the
**full** rank-one Hermitian outer product is supplied. Choose a
computable \(K\)-coordinate chart on \(P\otimes K\). Suppose the
proposed matrix is \(D=vv^*\), in these coordinates. A nonzero column
determines the line \(Kv\). Normalize its spanning vector \(e\) to
have coordinate \(a\) equal to one, and compute
\[
 J_0=\{c\in K:ce\in P\}.
\]
If \(v\) has unit ambient content then \(J_0=v_aR\). Its prescribed
generator has absolute square \(D_{aa}\). Check
\(J_0\overline{J_0}=D_{aa}R\), then apply the
Lenstra–Silverberg prescribed-generator algorithm to the normalized
rank-one lattice. Verify the resulting \(ce\), its full matrix,
residue constraints, ambient saturation, and energy.
The possible generators differ only by the \(2n\) scalar roots.
The complementary projective module need not be free; no orthogonal
decomposition was assumed.

This is the same recovery principle used for generating-tuple Gram
labels in [the Witt–Picard class-state construction](../../DYADIC_WITTPIC_CLASS_STATES.md).
That construction prepares a broad Gaussian distribution; it does not
give a lower bound on the probability of a minimum-energy profile.
The matrix here contains relative-phase and line information that a
single scalar norm or energy does not provide.

The checked [joint-row certificate search](JOINT_ROW_CERTIFICATE.md)
prices specified functionals. The
[two-generator unit search](TWO_UNIT_ARM_SEARCH.md) prices specified
unit-coset candidates. Neither computes the least-energy admissible
profile of this correlated direct sum. The published determinant-radius
and approximate-vector routines also have no such guarantee.
[Published algorithm boundary](../../PUBLISHED_BOUNDARY.md)

## Lower control and scope

The source's random small-denominator masks give actual shortest words
whose contents need \(\Omega(\log n/\log\log n)\) conjugations, even
when the conjugations are selected adaptively. The disjoint-translate
count, union bound over shift sets, and denominator guard check.
These are known-minimum examples, not a lower bound for the joint
optimizer or for arbitrary preprocessing.

No numerical replay was duplicated. The new construction is genuinely
input-generated and its finite family is priced. It remains a reduction
to a constrained optimization problem, rather than a solution of that
problem. Published manuscripts are unchanged.

## Bézout and the explicit orbit extension

The added sections of the primary note pass at SHA-256
675495a611e9bad48499cf80504acb48260eec3fac038f928626c1a59de22ab3.
Every shortest content avoids all primes over every rational
\(p\equiv3\bmod8\). Choose distinct such \(p_i\) and
\(a_i=\prod_{k\ne i}p_k\).
For projective \(M_i\), the evaluation image of
\(\operatorname{Hom}_R(M_i,R)\) at \(y_i\) is precisely its content
\(B_i\), by local freeness. Hence
\[
             \sum_i a_i f_i(y_i)=1
       \quad\Longleftrightarrow\quad \sum_i a_iB_i=R.
\]
Reduction at a place over \(p_i\) forces component \(i\) to be nonzero.
The repeated true minimum satisfies the equation, because its contents
avoid all label primes and their sum is the unit ideal elsewhere.
The exact \(t\mu\) argument therefore survives without parity constraints.

The first \(t\) label primes and their products have polynomial written
size; the fixed progression permits polynomial-time sieving.
Integral matrix intertwiners compute the functional lattices, and
fixing the \(y_i\) makes the displayed equation an integer linear
system. This prices verification and the construction of functionals
after a row is supplied.

In a supplied free basis put \(z_i=a_i u_i\), with block size \(r_0\),
total rank \(D=tr_0\ge2\), and \(N=\prod_i p_i\). The energy is
**\(q_i(z_i/a_i)\)**, not the unscaled block energy. The admissible
rows are unimodular and supported in block \(i\) modulo \(p_iR\).
The stated base \(z_0=(a_i e_1)_i\) is unimodular. These rows form
exactly one orbit \(z_0\Gamma\), where \(\Gamma\subseteq{\rm SL}_D(R)\)
preserves each prescribed row subspace modulo its label prime.

The transitivity proof does not require a principal ideal domain.
A unimodular row splits off \(R\); its kernel has trivial determinant
and is free by Steinitz classification. Rescaling a kernel basis
vector makes the completion determinant one. At each finite residue
field, the designated block is proper since \(t\ge2\), so a
complementary coordinate corrects the determinant of a block map.
CRT supplies the desired residue matrix.

With right row actions, the correcting residue
\(\bar V=\bar U_{\rm desired}(U\bmod N)^{-1}\) stabilizes \(z_0\).
After integral conjugation to the first coordinate, its stabilizer
has shape
\[
                  \begin{pmatrix}1&0\\ v&B\end{pmatrix},
                   \qquad B\in{\rm SL}_{D-1}(R).
\]
Its reduction is surjective: lift the column freely and lift
elementary factorizations of the lower block over the finite product
of fields. In dimension \(D=2\) that block is simply one.
Multiplication on the **left**, \(VU\), retains the row image and
gives the desired residues. No assertion that every element of
\({\rm SL}_D(R)\) is elementary is used.

Thus the orbit and membership rule are known independently of the
metric. This is an actual removal of the unknown-coset condition in
the formulation. It does not bound the cost of minimizing over
distinct row images. A proposed optimizer must support
\(D=O(r_0\log n)\), not merely fixed \(D\).
Optional preliminary graph reduction preserves decoded minimum
vectors; its new numerical minimum need not equal the original
one, and it may separate original ties.

## Why exact optimization of each elementary direction is too strong

The final example in the source also checks. In
\[
 q(x,y,z)=2c^2\{q_0(Tx-gy)+q_0(x)\}+q_0(z),
\]
the Gram is integral and positive definite after \(c\) clears the
target denominator. Every nonzero first-two-track pair costs at
least two, while the third-track roots have energy one. The global
minimum and entire first shell are displayed.

On the true joint branch, a within-block elementary matrix
\(1+sE_{12}\) belongs to \(\Gamma\) for every \(s\in R\).
Starting from \(z_0\), that block becomes \((1,s,0)\) after dividing
by its label. Its best energy, plus all fixed contributions, is
an explicitly known constant plus
\(2c^2\operatorname{dist}(T,gR)^2\).
The supplied-generator dyadic principal-ideal CVP theorem uses
exactly this coefficient Euclidean distance. Its hard instances
already have integral target, so \(c=1\) suffices.
[Liu, Feng and Pan, Definition 2.5 and Theorems 3.5–3.6](https://arxiv.org/html/2608.23828v2#S3.SS2)

This is hardness of optimizing over all \(s\) in the specified
direction, not hardness of the global orbit minimum: on this
example the latter is \(t\) and a winning row is explicit.
It leaves bounded menus, approximate moves, and different joint
operations available. The unchecked step is still a uniformly
priced global optimizer, now on a known orbit rather than an
unknown principal subideal or unit coset.

## One dummy track and fixed modulus 15

The following simplification, communicated after the preceding frozen
version, has been checked independently. It does not require the
expander family, conjugate copies, or dyadic branches.

Every shortest word has intrinsic content coprime to \(3R\).
For \(n\ge4\), put \(\gamma=1+\sqrt{-2}\in R\).
There are exactly two primes above three, since
\(\operatorname{ord}_{2n}(3)=n/2\). The ideals \((\gamma)\) and
\((\bar\gamma)\) are distinct, have norm \(3^{n/2}\), and are
precisely those primes. Since \(\gamma\bar\gamma=3\), a word in
either prime times \(L\) could be divided by its generator, reducing
energy by three. This contradicts minimality for every invariant
metric, including coupled metrics. At \(n=2\), three is inert and
division by three gives the same contradiction.

In the known projective module \(P=L\oplus R\), require that
\[
                  Z=(5u,3b)
\]
have unit ambient content, and assign energy \(q(u)+q_0(b)\).
Writing \(B_u\) for the intrinsic content in \(L\), the requirement is
\[
                        5B_u+3bR=R.                            \tag{3}
\]
If either component vanishes, the left side is contained in the
proper ideal \(3R\) or \(5R\). Hence every admissible pair costs at
least \(\mu+1\). For every original minimum \(w\), its content is
coprime to \(3R\), so \((w,\varepsilon)\) satisfies (3) for each
scalar root \(\varepsilon\). Away from three, \(3\varepsilon\) is a
unit locally; above three, \(5B_w\) is a unit ideal locally.
Therefore
\[
 \min_{\,(3)}[q(u)+q_0(b)]=\mu+1,\qquad
 \operatorname{argmin}_{(3)}
     =\operatorname{Min}(L)\times\boldsymbol\mu(K).
\]
This preserves the entire first shell before any optional graph
compilation. It is valid on nonfree \(L\), and ambient saturation
still provides the polynomial-time membership test.

For supplied free coordinates of rank \(r\), the weighted row lies
in \(R^{r+1}\). Modulo three it is supported in the first \(r\)
coordinates; modulo five it is supported in the final coordinate.
The earlier transitivity proof, now with two blocks, identifies
the feasible set with the single orbit of \((5e_1,3)\) under the
corresponding subgroup of \({\rm SL}_{r+1}(R)\).
Both blocks are proper even at \(r=1\). The modulus is the fixed
integer 15, and the group and base row are independent of the
metric.

In weighted coordinates \((v,c)=(5u,3b)\), the metric is
\(q(v)/25+q_0(c)/9\). Multiplication by 225 gives the integral
metric \(9q(v)+25q_0(c)\), with optimum \(225(\mu+1)\).
This scaling is explicit and does not affect decoding.
Using the existing free-graph compiler first turns an arbitrary
projective rank-\(r\) input into this target at rank \(r+2\).
That route preserves search decoding but inherits the compiler's
possible separation of source ties and change of numerical minimum.

## A same-rank affine orbit when a free basis is supplied

For \(r\ge2\), define
\[
 \mathcal U_3=\{u\in R^r:(u_1,\ldots,u_r)+3R=R\}.
\]
Then
\[
                   \mathcal U_3=e_1{\rm SL}_r(R)+3R^r.           \tag{4}
\]
The forward containment follows from unimodularity. Conversely,
a primitive row over the finite product of fields \(R/3R\)
can be completed to determinant one. Elementary generation in
each field factor lifts this matrix to \({\rm SL}_r(R)\).
Subtracting its first row from \(u\) gives the required vector
in \(3R^r\).

No shortest vector is excluded from \(\mathcal U_3\), by the
three-avoidance argument, and zero is excluded. Thus minimizing
the unchanged source metric over (4) preserves the value and
entire first shell. This is an orbit of an affine group, or a
union of residue classes. It is neither the linear orbit of
globally unimodular rows nor one affine coset of \(3R^r\).
At \(r=1\), the displayed right side is only \(1+3R\), so the
rank restriction is essential.

For \(n\ge4\) the number of allowed residue classes is exactly
\((3^{nr/2}-1)^2\); at \(n=2\) it is \(9^r-1\).
Fixed modulus makes membership easy, not explicit enumeration.
A residue containing a shortest word has a unique closest lift:
two distinct words in that residue, both of length at most
\(\lambda_1(L)\), would have a nonzero difference in \(3L\)
of length at most \(2\lambda_1(L)<\lambda_1(3L)\).
This uniqueness still does not identify the winning residue
or give a uniform algorithm for its lift.

## Projective affine transport without a free chart

The affine identity extends to projective \(L\) of rank \(r\ge2\):
\[
 \{v\in L:v\notin\mathfrak P L\text{ for all }\mathfrak P\mid3\}
       =\operatorname{Aut}_R^1(L)\,a+3L ,
\]
where \(a\) is any public lift nonzero in each residue-field component.
The determinant-one finite groups act transitively on these vectors.
Surjectivity from integral projective automorphisms is established
algebra, and polynomial-time lifts have direct prior art.

The separate [construction and attribution](PROJECTIVE_RESIDUE_LIFT.md)
give a deterministic implementation from \(J\). A residue functional
lifts by the constant-coefficient identity
\[
 f_\ell(x)=\sum_{j=0}^{n-1}\ell(J^{-j}x)X^j.
\]
For a residue elementary factor, lift its vector and two functionals
with \(\bar f(\bar v)=0\), \(\bar g(\bar v)=1\).
The established correction \(h=g(v)f-f(v)g\) satisfies \(h(v)=0\).
Thus \(I+vh\) has integral inverse \(I-vh\), determinant one,
and the prescribed reduction. Independently lifting \(O(r^2)\)
finite elementary factors gives polynomial written height.
No Steinitz decomposition, PIP, or integer-kernel solve is needed.

For a supplied \(b\) in the displayed set, compute a residue map
from \(a\) to \(b\), lift it to \(U\), then set
\(\ell=(b-Ua)/3\). This is an exact affine transporter to \(b\).
The statement concerns every projective input and uses the original
metric unchanged, but its output depends on the supplied target.
The unknown minimum can remain entirely in \(\ell\).
No energy-decreasing guarantee follows from polynomial bit length.

## Audit of the fixed-orbit move controls

The final [primary note](FIXED_BEZOUT_ORBIT.md) was inspected at
SHA-256
19fabb98f1d143d908dba0f7bb1fa6d7e0ac9ff3e9807d38a4fc7e607a4dca1c.
Its coordinated move and both stated elementary-move failures check.
The existing GP replay was read, not rerun.

For every supplied \(v\) prime to three, take
\[
 l=(v-1)(5v)^{-1}\pmod{3R},\quad
 k=(v-1-5vl)/3,\quad
 U(v)=\begin{pmatrix}v-3k&3l\\5k&1-5l\end{pmatrix}.
\]
The equation \(3k+5vl=v-1\) gives determinant one and
\((5,3)U(v)=(5v,3)\). Its off-diagonal entries give membership
in the specified congruence subgroup. Centered residue lifting
and ring multiplication have polynomial bit cost in the written
\(v\). This prices a proposed multiplier, not its discovery.

The failure statement has a precise generator restriction.
The allowed moves are individual standard off-diagonal elementary
matrices which themselves belong to the subgroup, together with
determinant-one diagonal global-unit matrices. They send the payload
multiplier to \(u+3sb\), leave it fixed, or multiply it by a unit.
Since every global unit has absolute norm one in a CM field,
\[
                         N(u)=1\pmod3
\]
throughout every such path starting at \((5,3)\), regardless of
length or uphill steps. In the primary's \(\pi^{-1}R\) example,
every winning multiplier is \(\pi\) times a root and has norm two.
The obstruction therefore checks; the coordinated \(U(\pi)\)
escapes it immediately.

This is not a statement about all elements of the congruence
subgroup, or about products of elementary matrices whose intermediate
factors leave that subgroup. It also does not cover arbitrary
conjugated or projective unipotent moves. In particular it is a
restricted-generator reachability failure, not an SVP lower bound.

### The odd-content example also fails with uphill moves

The Lehmer example uses labels \(43,5\), not \(3,5\).
Its physical lattice is \(f^{-1}R_n\), \(n\ge64\), in the
metric \(127^2q_0\), with the specified degree-64 \(f\).
The primary's norm, denominator guard and extension formulas
give only physical roots as minima, with squared length \(127^2\).
The written minimizing multiplier is \(f\) times a root.
The initial total energy is \(C=1523529+1\).

An allowed elementary move changing the payload has physical
displacement in \(43L\setminus\{0\}\), hence length at least
\(43\cdot127\). Since \((43\cdot127)^2>4C\), it cannot connect
two payloads within the initial budget. Tag moves leave the
payload unchanged and diagonal units keep its multiplier a unit.
The claimed nonincreasing-path failure therefore follows.

There is a stronger limitation of this particular control:
the same norm invariant now reads \(N(u)=1\pmod{43}\), even
with uphill moves. For a winner,
\[
 N(u)=(127^2)^{n/64}=4^{n/64}\pmod{43}.
\]
The element four has order seven modulo 43. Since \(n/64\)
is a power of two, the displayed value is never one. Thus
the specified generators cannot reach any winner at all.
The example does not isolate a difficulty caused by monotonicity.
Its displacement proof is correct but proves a weaker fact than
its arithmetic invariant.

Both controls have explicit solutions by other operations.
The degree-64 Lehmer source also has the earlier interpolation
recovery in [the cofactor phase note](../../ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md);
its higher-degree extensions retain that ancestry.
The new residue-lifting construction supplies more general
coordinated operations, with the same unresolved requirement
of selecting a minimum-bearing target from the original metric.

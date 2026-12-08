# Tensoring certificates without expanding their monomials

The user's correction is valid: failure of low-degree SOS does not rule out
tensoring certificates into a useful, compact higher-degree proof. The
[degree bounds](ALL_LEVEL_GRID_SOS_BOUNDARY.md) concern degree, and the
[older tensor construction](../../TENSOR_CERTIFICATE_ROUTE.md) prices an
explicit symmetric-power matrix. Neither proves a lower bound for the size
of an arithmetic circuit representing a certificate. Counterexamples to
tensoring the input lattice also do not settle this different construction.
This note records a constructive route and its actual remaining obligation.

## A representation with efficient verification

Suppose the proposed real encoding is
\[
g_i(x)\geq0,\qquad h_j(x)=0.
\]
Use division-free rational arithmetic circuits, sharing repeated subexpressions.
A *nonnegative* circuit is built from nonnegative rational constants, squares
of arbitrary polynomial circuits, and the supplied generators \(g_i\), using
addition and multiplication. An *ideal* circuit is built from the \(h_j\)
using addition and multiplication by arbitrary polynomial circuits. These
types are syntactically checkable. At every feasible point their values are,
respectively, nonnegative and zero. Thus
\[
                    N(x)+Z(x)\equiv-1                         \tag{1}
\]
is a sound refutation when \(N\) and \(Z\) have those types. One need not
expand the product of sums of squares or enumerate the subsets of constraints
in the corresponding preordering. This is a circuit representation of a
finite algebraic proof, not an assertion that every positive polynomial has
a short such representation.

The remaining identity in (1) has an unconditional randomized verification
algorithm polynomial in the **written circuit bit size** and confidence
parameter. This holds over the rationals even when formal degree is
exponential in circuit size: modular evaluation avoids constructing enormous
integer values. See [Kabanets–Impagliazzo, Lemma 2.20](https://www2.cs.sfu.ca/~kabanets/papers/poly_derand.pdf)
for integer circuits, and [Mittmann, Theorem 2.5.7 and Algorithm 2.5.8](https://www.cse.iitk.ac.in/users/nitin/theses/mittmann-2013.pdf)
for rational circuits. True identities always pass; a false identity passes
with probability at most the chosen error bound. An adaptive algorithm must
allocate fresh verification randomness and a total error budget. This is not
a deterministic proof of each accepted identity.

Alternatively, a supplied sequence of local polynomial-identity derivations
can be checked deterministically. Such a sequence must itself have bounded
written size; semantic equality of two general circuits is not assumed to
have a deterministic polynomial-time test. For the construction below, local
identities give that deterministic option.

## What tensor composition does

If \(A=\sum_i a_i^2\) and \(B=\sum_j b_j^2\), then
\[
AB=\sum_{i,j}(a_i b_j)^2.
\]
The product gate stores this certificate using the two original circuits and
one extra gate. The expanded list of squares is unnecessary. An identity on
independent variables remains an identity after the diagonal substitution
\((x,y)=(x,x)\); this substitution also preserves nonnegativity. Consistency
must be imposed on the same variables when arithmetic relations are used.

Repeated squaring can therefore make degree exponential with a linear number
of additional gates. For example, a certificate \(q-a\geq0\), with \(q\)
SOS and \(a\geq0\), yields
\[
q^{2k}-a^{2k}=(q^k-a^k)(q^k+a^k).
\]
Both factors on the right have nonnegative-circuit certificates by induction.
This gives a compact high-degree proof, but its root bound is still \(q\geq a\).
Improvement needs interaction between different constraints or additional
same-variable identities. Cheap storage alone is not amplification of the
minimum bound.

## Constructive Boolean composition at growing degree

There is a particularly explicit family where the arithmetic consistency can
be composed without listing assignments. Let
\[
e_i=y_i^2-y_i,\qquad S_j=\sum_{i=1}^j y_i,\qquad
P_j(T)=\prod_{a=0}^{j}(T-a).
\]
For \(j\geq1\), the following polynomial identity holds for a computable
polynomial \(R_j\):
\[
P_j(s+y)=\bigl[s-j+(j+1)y\bigr]P_{j-1}(s)
                         +(y^2-y)R_j(s,y).                    \tag{2}
\]
Indeed the difference vanishes at both \(y=0\) and \(y=1\). More usefully,
the quotient has a small constructive circuit. Start \(A=1,B=R=0\).
For \(a=0,\ldots,j\), simultaneously replace
\[
\begin{aligned}
A'&=(s-a)A,\\
B'&=A+(s-a+1)B,\\
R'&=(s+y-a)R+B.
\end{aligned}                                                   \tag{3}
\]
The invariant is
\(\prod_{a\text{ already used}}(s+y-a)=A+yB+(y^2-y)R\).
Its update is a constant-size distributive identity. At the end,
\(A=P_j(s)\) and
\(B=P_j(s+1)-P_j(s)=(j+1)P_{j-1}(s)\), which proves (2).
There are \(O(j)\) shared gates, with small integer constants.

Set \(Z_0=0=P_0(S_0)\) and recursively form
\[
Z_j=\bigl[S_{j-1}-j+(j+1)y_j\bigr]Z_{j-1}
                          +e_jR_j(S_{j-1},y_j).                \tag{4}
\]
This is an ideal circuit, and (2) proves
\(Z_j=P_j(S_j)\). Its shared size is \(O(m^2)\) through stage \(m\),
although expansion in all Boolean variables would be much larger.

For odd \(m\), set \(c=m/2\) and add the equation \(S_m=c\).
The rational constant \(b=P_m(c)\) is nonzero, with \(O(m\log m)\) bits.
The polynomial
\[
Q(T)=\frac{P_m(T)-b}{T-c}
\]
has an \(O(m)\)-gate construction as well. Start \(Q=0,b=1\); on the factor
\(T-a\), update \(Q'=(T-a)Q+b\), \(b'=(c-a)b\). The invariant is
\(P_{\rm partial}(T)-b=(T-c)Q(T)\). The final identity
\[
-1=\frac{(S_m-c)Q(S_m)-Z_m}{b}                               \tag{5}
\]
is an explicit compact equality-ideal refutation. Its degree is \(m+1\),
its circuit size is \(O(m^2)\), and all explicitly stored constants have
polynomial bit length. It composes the Boolean factors through their common
cardinality. No enumeration of \(2^m\) assignments, numerical SDP or implicit
PSD oracle is used. This is an illustrative exact arithmetic family; no claim
that arbitrary weighted lattice constraints admit the same compression follows.

## What this changes in the lattice audit

The all-level scalar-grid degree bounds remain valid. They do not exclude
compact circuits at larger degree, products of low-degree proofs, or a
structured proof using exact Boolean equations. A bound on the dimension of
the full invariant moment space likewise does not price a specified circuit.

The constructive next questions are now distinct:

1. Can the marked lattice input produce a sufficiently short circuit
   refutation for every empty threshold, including nonfree modules and
   arbitrary invariant metrics?
2. Can it **find** that circuit in the required total time? A short supplied
   proof and an efficient verifier do not supply a search algorithm.
3. Can the circuit's exact arithmetic retain global norm, class and congruence
   compatibility under composition, while allowing minimum recovery?

The [explicit diagonal examples](TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE.md)
show strict improvement over specified lower-degree or fixed-Gram cones.
The [cardinality implementation](compact-tensor-circuits/README.md) passed its
single frozen panel with an independent local-derivation checker: through
degree 128, the full panel took 0.380 seconds including process startup. The
[factored tensor portfolio](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md) supplies
a complementary deterministic verifier using a small dual Gram matrix.
The [global norm kernel](GLOBAL_NORM_TENSOR_KERNEL.md) constructs and contracts
an input-derived arithmetic family in polynomial bit time at rank one, even
for nonprincipal inputs. Neither
construction establishes the requested global quasipolynomial optimizer.
They keep the user's tensoring route active with concrete representations,
rather than inferring its failure from low-degree obstructions.

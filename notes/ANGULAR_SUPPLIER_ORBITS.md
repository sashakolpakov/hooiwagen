# Counting the target classes before searching a native angular panel

At a fixed odd-cycle valuation, the angular test admits two exact searches. One enumerates classes of supplier readings and decodes a word from each. The other enumerates distinct affine congruences on the original word and searches their intersections with the native lattice. The finite group and lattice indices in both costs are computable from the input. This gives a way to use some panels of large additive rank at low cost.

We use the native coefficient metric and the translation and notation of [the angular construction](NATIVE_ANGULAR_FILTERS.md). In particular a physical word is an integer vector $f$ satisfying the supplied split-prime check, and its squared length is at most the input cap $B$. Its tag is $x(f)=G+D y(f)$, where $y$ is integer-linear, $G$ is a unit, $D=2^s$ and $k=2s+1$. The phase $x/x^*$ modulo $D^2$ uniquely decodes every such bounded word. The native supplier group has stabilized, so a late depth suffices whenever any depth hits. The same finite searches apply to a written affine supplier at a late depth. An application with different early suppliers must account for those separately.

Fix $0\leq u<d$, put $W=1-Z$, $N=dk-u$, and work in the finite ring $A=\mathbb Z[Z]/(Z^d+1,W^N)$. Write $a^*$ for the involution $Z\mapsto Z^{-1}$. Its residue field has two elements, $(2)=(W^d)$, and its ideals form the chain $(W^j)$. Multiplication by $W^u$ identifies the additive group of $A$ with the ideal $(W^u)/(W^{dk})$. Pull the compensated supplier back under this map and impose $z=1\bmod W$. The resulting unit slice $J$ is empty or is an additive affine set $z_0+M\subset A^\times$. Compute it by integer normal forms. All subgroup sizes here count distinct elements in the displayed finite quotient.

## Enumerating readings

Set $b=2ds$, $g=ds$, so $W^bA=D^2A$ and $W^gA=DA$. A genuine angular multiplier has quotient by its adjoint equal to a signed root of unity. For each of the at most $2d$ signed roots take the associated value $t$ of the coarse phase of $z$, namely that root times $G/G^*$. Refine the supplier by the full affine test

$$
                       z-tz^*\in W^g A.
$$

Write the nonempty result as $J_t=z_t+M_t$. All its elements are units. Define the additive subgroup

$$
 I_t=\{a\in WA: a-a^*\in W^b A,\quad a z_t\in M_t,\quad aM_t\subseteq M_t\}.
$$

These are linear conditions in $a$, including the tests on an additive basis of $M_t$. The group $E_t=1+I_t$ is exactly the unit multipliers preserving $J_t$ and having trivial phase through $W^b$. Indeed $(1+a)J_t\subseteq J_t$ is equivalent to the two conditions involving $M_t$. A unit acts injectively on a finite set, so inclusion here gives equality. The condition on $a-a^*$ gives the phase condition since $1+a^*$ is a unit. Conversely every unit is congruent to one modulo $W$. The action on $J_t$ is free by cancellation. In particular

$$
                 C_t=|M_t|/|I_t|
$$

is the exact number of orbits, computed by two additive lattice indices before listing any word.

To list one representative per orbit, maintain the occupied prefixes modulo $W^j$, starting with the unique unit residue. A candidate prefix is feasible by one affine intersection with $J_t$; its witness extends it all the way to precision $N$. When $I_t$ has an element of valuation exactly $j$, multiplication by one plus this element interchanges both lifts of every unit prefix at level $j$. Keep just one. Otherwise try both lifts and retain the feasible ones. Distinct parent orbits stay distinct under extension, and the computed stabilizer of a prefix interchanges the two children exactly in the first case. Induction gives the asserted representatives in $O(N(1+C_t))$ linear systems. A witness $a_j\in I_t$ for each occupied valuation also gives generators $1+a_j$ of $E_t$, by successively clearing the leading nonzero digit.

For each representative $z$, decode the adjusted value of $z/z^*\bmod D^2$ and verify the candidate $f$ in the original lattice and metric. For exact angular acceptance in the entire orbit, solve the exponent system of the angular construction with right side $(z/x(f))e$, allowing one free integer exponent for each generator of $E_t$ in $e$. This checks the full modulus $W^N$, including the digits beyond $D^2$. Every member of the orbit has the same adjusted phase through $D^2$. Total bit cost is polynomial in degree and written size times $1+\sum_{u,t} C_t$, with empty calls counted in the polynomial. For example an entire unit multiple of the fixed subring can contribute only one unit orbit at $u=0$, even when the supplier has exponentially many distinct units.

For SVP one can also enumerate just the distinct final phases in a coarse guard, with polynomial delay. A prefix $v\bmod W^j$ of the phase occurs precisely when the affine system $z\in J_t,\ z-vz^*\in W^jA$ is feasible. Every successful prefix has a genuine terminal extension from that very witness. Each final phase decodes at most one affordable word for its root adjustment. Direct original-lattice verification suffices for a search promised to include a global minimum. Exact membership in an angular program can require several multiplier orbits with that same phase.

## Enumerating congruences on the original word

Let $v_a,T_a,V$ be the valuation, unit correction, and carry unit for each allowed angle as in the angular construction. Compute the unit coset

$$
 \mathcal T_u=\left\{V^c\prod_a T_a^{j_a}:\ \sum_a v_a j_a-dc=u,\quad c,j_a\in\mathbb Z\right\}\subseteq A^\times .
$$

An empty coset contributes nothing. Otherwise write it as $g_u K$, using a particular solution and generators of the homogeneous integer kernel. The finite abelian presentation obtained by expansion in powers of $W$ prices its image and subgroup intersections by Smith form. Each solution admits nonnegative angular exponents and sufficiently large $c$ by adding the periods in the angular proof. This assumes the angle menu is nonempty.

Compute $E=\{e\in A^\times:eJ=J\}$ by the same linear construction as above, using the unguarded $J$ and dropping the condition on the adjoint. The exact number of distinct supplier sets $g^{-1}J$ for $g\in\mathcal T_u$ is

$$
                             [K:K\cap E].
$$

Choose representatives by Smith form. For each $g$ the entire test is the affine linear condition $g(G+D y(f))\in J$. This keeps the supplied prime check on $f$. Thus one congruence can price many phases and many group elements simultaneously.

There is a further exact reduction when the tag is fixed to low precision. Put $U_0=K\cap(1+W^{N-ds}A)$. For $e\in U_0$, $(e-1)D=0$ and $(e-1)(e'-1)=0$ for any other $e'\in U_0$. Consequently $U_0-1$ is an additive subgroup, generated additively by the differences of its computed multiplicative generators from one. For one representative $g$,

$$
  (\exists e\in U_0)\quad g e x(f)\in J
        \quad\Longleftrightarrow\quad g x(f)\in J+gG(U_0-1).
$$

One may now use just $[K:U_0(K\cap E)]$ representatives. Commutativity and $eJ=J$ justify the simultaneous quotient by $K\cap E$. The enlarged right sides can coincide further. Using $N-ds$ retains the additional angular precision when $u<d$.

For either variant intersect the resulting affine congruence with the original integer lattice by normal forms. On a nonempty coset compute an LLL basis of its difference lattice with Gram–Schmidt vectors $b_i^*$ in the original metric. Exact sphere enumeration through $B$ costs at most a polynomial factor times

$$
                     \prod_i\left(1+\left\lfloor 2\sqrt B/\|b_i^*\|\right\rfloor\right).
$$

At each fixed suffix the next real interval has the displayed length; its integral points obey that bound for every center. Summing over levels adds only a dimension factor. Integer comparisons suffice for square roots. Keep the least nonzero verified word seen. The total cost sums these prices over the actual enumerated congruences, including empty intersections. The index alone bounds only the number of congruences.

These procedures give input-checkable costs for a specified panel. The full odd supplier admits every native word at sufficiently late depth. In that example the congruence search can reduce to the original lattice search, and the hypotheses give no quasipolynomial bound on its physical enumeration. A uniform proof still needs to select a panel that both covers a minimum and has an affordable total price.

## Independent finite checks

The replay computes the affine prefix and stabilizer conditions by Hermite normal form and compares every orbit with a separate enumeration of the finite ring. In one divided supplier there are eight eligible units, a stabilizer of order four and two orbits. With a different valuation, eight angular actions yield four distinct inverse windows whose union contains 24 units. Counting the four windows separately would count 32. A further check retains the extra residual digit and compares the high-digit reduction on all 128 tags in one affine slice. Sixteen angular actions reduce to eight linear windows, and the same four tags pass. These tests check finite identities on explicitly supplied panels. The degree-16 and degree-32 physical-word tests are reported with the angular construction. [Orbit replay](../code/experiments/angular_supplier_orbits.py) · [Physical-word replay](../code/experiments/native_angular_filters.py)

The parallel repository discussion contributed the fixed-unit stabilizer as a way to search in the inverse direction and the elimination of units acting additively on a translated tag. The finite angular subgroup in the inverse search keeps the exponents tied to the original tower operations.

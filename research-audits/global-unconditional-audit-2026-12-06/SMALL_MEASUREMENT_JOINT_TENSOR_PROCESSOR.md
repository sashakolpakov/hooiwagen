# Complete tensor corrections on a small measurement space

Sparse factor products are only one polynomial family. On a supplied
small set of Gaussian linear measurements, the complete joint value
module and the exact sharp gate for any supplied polynomial are both
affordable. This composition retains corrections obtained by tensoring
and then acquiring the actual value module. For short integral measurements,
the subsequent [exact-image construction](EXACT_PROJECTED_IMAGE_CERTIFICATES.md)
now acquires a complete real integrality certificate with a fixed strict
margin. It does not supply the minimum energy of an original integer fiber
or guarantee a useful equation in a restricted holomorphic bank.

## The actual image, before any polynomial operation

Let L be the original integer lattice with positive rational Gram G
and an acquired Q(i)-action. Supply p Q(i)-linear covectors, independent
over Q(i), and their exact values on the original basis. Their combined
map is T:L -> Q(i)^p. Write P for its 2p-by-N real rational matrix.
If the supplied list is dependent, remove exact linear dependencies
and retain their expressions before using the following construction.

Acquire the ordinary image lattice Lambda=P Z^N by integer HNF after
clearing a common denominator. Keep transformations lifting an acquired
basis back to original integer words. Do not replace this image by its
saturation or by Z[i]^p. It has ordinary rank 2p, is stable under i,
and its basis and lifts have polynomial written height. No principal
ideal assumption or free chart of the original source is required.

Let v_1,...,v_(2p) be this basis, interpreted as vectors in Q(i)^p,
and let b_1,...,b_(2p) be original integer-word lifts. Thus every image
is sum_j z_j v_j with z_j in Z, and every such image is attained.
The b_j need not form a saturated sublattice of the original source;
only their exact image-generation property is used.

## A complete joint value module, including mixed corrections

Supply a finite bank Phi=(Phi_1,...,Phi_M) of Gaussian-rational
polynomials in the p complex output coordinates, with numerical total
degree at most D. Coefficients, or the charged expanded coefficient
array of a supplied circuit, are part of the input. Form

    V=span_(Z[i]) { Phi(Tx) : x in L } subset Q(i)^M.

It suffices to evaluate Phi at exactly the lower integer simplex

    y_alpha=sum_j alpha_j v_j,
    alpha in Z_(>=0)^(2p), |alpha|<=D.                (1)

There are A=binomial(2p+D,2p) such points. All have explicit original
word lifts sum_j alpha_j b_j. This count depends on the measurement
rank, not on the original lattice dimension N.

For completeness, substitute y=sum z_j v_j in each column. The result
has total degree at most D in 2p integer variables. The polynomials

    product_j binomial(z_j,alpha_j), |alpha|<=D,

form a rational basis of that degree space and take integer values
on ALL integer inputs, including negative integers. Their evaluation
matrix on (1), ordered by total degree, is integral unitriangular.
Consequently every finite-difference coefficient row is an integer
combination of the displayed evaluation rows, and every other value
is an integer combination of those coefficient rows. The integer
value spans agree, hence their Z[i]-spans agree as well. Fractional
polynomial coefficients do not affect this argument.

Take the ordinary HNF of the evaluation rows and their i-multiples,
retaining all denominators. First quotient formal polynomial
dependencies, if any, by exact coefficient linear algebra. On the
independent quotient the result is the COMPLETE V, not the span of
separately normalized monomial rays. Its bilinear dual

    V^#={c : c.v in Z[i] for every v in V}

is the full coefficient module of Gaussian-integer-valued combinations.
For any subsequently written c, the exact value ideal is J_c=c.V.
If J_c=0, the combination is a formal identity; otherwise acquire its
Gaussian ideal norm by the same image arithmetic.

This is an elementary integer-Newton specialization of the already
proved [joint value-module construction](Q_ORDERING_JOINT_E_VALUE_MODULES.md),
with the actual low-dimensional measurement image as its domain.
It permits products of different directions, sums, and divisibility
corrections that do not follow from the individual factor ideals.
Tensor degree D and all expanded output sizes remain charged.

## Exact sharp validation of any supplied combination

As in the [small-edge gate](EXACT_SMALL_ORBIT_EDGE_GATE.md), put

    K=P G^-1 P^T.

This is positive definite, and minimum original energy at real output
y is y^T K^-1 y. For f=c.Phi with nonzero ideal J_c, its strict
whole-ball zero certificate at cap B is exactly the emptiness of

    y^T K^-1 y <= B,
    |f(y_0+i y_1,...,y_(2p-2)+i y_(2p-1))|^2
                                      >= Norm(J_c).       (2)

There are 2p real variables and two rational weak inequalities of
degree at most max(2,2D). Equality is refusal. When the set is empty,
every actual through-cap word has f=0 because a nonzero element of
the Gaussian ideal J_c has squared magnitude at least Norm(J_c).
When the set is nonempty, only this particular ambient-ball gate fails.

The same existential real-algebra bound cited and checked in the
small-edge note gives (D+1)^O(p) times a fixed polynomial in written
coefficient bits. Expanding f in these 2p variables has at most
binomial(2p+D,2p) monomials and fits that structural bound. Nonhomogeneous
polynomials and conjugated output coordinates can also be handled by
the real polynomial argument, provided their actual total degree and
coefficient arrays are explicitly charged.

## What the composition provides

All image acquisition, joint value acquisition, bilinear duals and
supplied-polynomial sharp decisions cost polynomial work in N, M, D,
A and written bits, together with (D+1)^O(p) for (2). For
p=polylog(n), D and M at most quasipolynomial in n, the total is
quasipolynomial in n times a FIXED polynomial in original input bits,
assuming the supplied coefficients have that height bound. No
coefficient-box exponent depends on original input height.

A supplied finite measurement dictionary can be searched over its
small subsets with its entire combinatorial count charged. For integral
measurements of real dimension d and normalized width W, the
[exact-image construction](EXACT_PROJECTED_IMAGE_CERTIFICATES.md) uses HNF
and nearest-plane completion to acquire an SOS of degree
O(sqrt(d)*max(1,W)), with supremum below 1/64. Its real zeros inside the
projected ellipsoid are exactly the actual image lattice there. Thus
general real-polynomial certificate acquisition for this interface needs
neither shortest-polynomial search nor an unknown margin. Its complete
finite table costs (1+W)^O(d) times fixed-polynomial written-bit work.

Shortest-polynomial selection in V^# for a prescribed norm or restricted
bank, a proper field-rank cut, and minimum-energy original-fiber readout
remain separate operations. Exact scalar gates and module saturation
alone do not supply a uniform SVP algorithm.

The separate [degree preflight](SMALL_MEASUREMENT_DEGREE_PREFLIGHT.md)
quantifies a necessary scale: if mu_star is the squared original dual
minimum, a nonidentity strict whole-ball equation requires
D>sqrt(B*mu_star)/(2p). On the large-minimum unitary family this is
of order n/p. The construction above still accommodates that degree
when p is polylogarithmic; necessity is not a success guarantee.

Derived by the root. The peer completed independent full-text review:
the actual image and lifts, integer-Newton lower simplex, dependent-bank
quotient, full bilinear dual, real covariance projection, exact equality
handling and fixed-polynomial original-height dependence all check.
The search/readout exclusions remain essential. No candidate arithmetic,
experiment source import, seal or run accompanies this note.

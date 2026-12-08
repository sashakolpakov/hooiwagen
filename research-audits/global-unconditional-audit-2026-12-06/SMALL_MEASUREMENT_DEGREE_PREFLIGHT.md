# Low-degree preflight for a small measurement image

The complete [small-measurement processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md)
remains affordable at high numerical tensor degree. This note identifies
a precise LOW-degree obstruction to its strict ambient-ball gate.
It does not obstruct all degrees, supply a shortest-polynomial selector,
or prove a complexity lower bound for SVP.

## A projected dual lattice and a short interpolation simplex

Let the original lattice have positive real Gram G, and let
mu_star=lambda_1(L^*)^2 be its squared dual minimum in that metric.
Take p independent Gaussian-linear measurements with full real output
matrix P of size d-by-N, where d=2p. On the actual image

    Lambda=P Z^N,
    K=P G^(-1)P^T,
    Q=K^(-1),

use the quotient energy q_out(y)=y^T Q y.

The metric dual Lambda^* embeds ISOMETRICALLY into L^*. Indeed, for
z in Lambda^* put u=G^(-1)P^T Q z. Then for every original integer x,

    u^T G x=z^T Q P x in Z,
    u^T G u=z^T Q z.

The map is injective, since P has full row rank. Consequently

    lambda_1(Lambda^*)>=sqrt(mu_star).            (1)

Banaszczyk's Euclidean successive-minima transference theorem gives

    lambda_d(Lambda)*lambda_1(Lambda^*)<=d.

It is Theorem 2.1, printed page 631, of
[New bounds in some transference theorems in the geometry of numbers](https://doi.org/10.1007/BF01445125).
The publisher provides metadata but not an open PDF. The theorem
statement and original-paper context were read in this
[full-text mirror](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of).
Only the displayed transference inequality is used here.

Choose d real-linearly independent vectors v_1,...,v_d in Lambda with
quotient lengths at most d/sqrt(mu_star). They need NOT generate the
whole image lattice. For numerical degree D>=1 the integer simplex

    y_alpha=sum_j alpha_j v_j,
    alpha_j>=0, |alpha|<=D

lies in Lambda and has quotient norm at most d*D/sqrt(mu_star).
It is unisolvent for real polynomials of total degree at most D:
substitute the invertible linear coordinate map with columns v_j,
then use the lower-set integer-Newton unitriangular evaluation matrix.
This applies separately to real and imaginary parts of a complex
polynomial, including nonhomogeneous and nonholomorphic polynomials.

## The exact degree cutoff

Let f be a polynomial in the measurement coordinates of actual real
degree at most D, with nonzero Gaussian value ideal
J=<f(Lambda)>_(Z[i]). A strict ambient-ball certificate asserts

    max_(q_out(y)<=B) |f(y)|^2 < Norm(J).          (2)

Every lattice image in that ellipsoid must then be a zero of f:
any nonzero element of J has squared magnitude at least Norm(J).
If

    B*mu_star >= d^2*D^2 = 4*p^2*D^2,            (3)

the complete unisolvent simplex is inside the ellipsoid. Thus (2)
forces f to be the formal zero polynomial. In particular a nonzero
strict-gate certificate necessarily has

    D > sqrt(B*mu_star)/(2p).                    (4)

No assumption that the short projected simplex has short INTEGER
preimages is made. Those preimages may be expensive. The implication
uses the strong whole-ball gate, which bounds f on every real quotient
point, combined with integrality on the actual image. This distinction
is why fiber constraints or conditioning can lie outside the argument.

The short v_j are existential ingredients in a uniform refusal proof,
not an unpriced supplier for the algorithm. A certified lower bound on
mu_star can be substituted in (3) to obtain an explicit sufficient
preflight. For constant nonzero f, the strict gate already fails at
the origin; degree zero needs no transference argument.

## High degree remains a viable sparse-variable route

On the existing canonical unitary family with primal and dual squared
minima proportional to n, a near-minimum cap gives B*mu_star of order
n^2. Equation (4) then requires degree of order n/p. This is a lower
bound on the necessary degree, not a statement that that degree succeeds.

For p polylogarithmic and D polynomial, the complete image-value grid
has binomial(2p+D,2p) quasipolynomial size, and exact sharp validation
costs (D+1)^O(p) times a fixed polynomial in original bit height.
Thus high tensor degree in few measurements remains within the stated
arithmetic and norm-decision budget. Nothing in (3) rules it out.
Uniform measurement/polynomial selection and affordable readout of
the resulting zero set are still separate obligations.

The peer and parent independently derived the isometric dual embedding
and Newton-simplex argument. The parent completed full saved-text
review and independently opened the cited original-paper mirror,
checking Theorem 2.1 and its Euclidean normalization. The experiment
auditor has not yet reviewed this note. No candidate arithmetic or
historical experiment was executed.

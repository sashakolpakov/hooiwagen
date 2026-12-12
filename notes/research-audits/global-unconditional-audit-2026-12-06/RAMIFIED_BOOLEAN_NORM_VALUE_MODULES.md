# Ramified norm values from Boolean words of small support

At the dyadic prime, bounded output precision gives a different compact
representation from the unramified Frobenius construction. A unit norm
has a Boolean expansion whose support degree is bounded by output
precision, independently of ramification degree. This acquires complete
joint value modules of integral raw norm banks at precision T. For
individually primitive-normalized products, the support bound is also
independent of factor multiplicities.

The algorithms below do not require a favorable sample or a supplied
relation. Their exponential parameter includes numerical T. They do not
yet prove that the precision needed for arbitrary divided mixtures is
polylogarithmic, and do not prove universal SVP certificate capture.

## Local conventions and an elementary trace bound

Let A=Z_2[i], rho=1-i, e a power of two, and

    B=Z_2[zeta_(4e)], pi=1-zeta_(4e).

Then B/A is totally ramified of degree e, its residue field is F_2,
N_(B/A)(pi)=rho, and v_rho(2)=2. We use valuations normalized by
v_pi(pi)=v_rho(rho)=1. In particular pi^e B=rho B and v_pi(2)=2e.
Every local module considered below is expressed in an acquired B-basis;
a nonfree global module becomes free at this prime.

The Gaussian basis 1,zeta,...,zeta^(e-1), with zeta^e=i, gives

    Tr_(B/A)(B)=e A.

For j>=0, pi^j B is contained in rho^floor(j/e) B. Consequently

    v_rho Tr_(B/A)(pi^j b)
        >= 2 log_2(e)+floor(j/e),       b in B.       (1)

Only this elementary inclusion is used below. It also follows from the
standard trace-ideal formula with different exponent 2e log_2(e).
An explicit primary statement of that formula is de Smit--Florence--Thomas,
[The valuation criterion for normal basis generators, Section 2,
equation (2.1)](https://arxiv.org/html/1004.2480v1#S2).

## Boolean support of a unit norm

Let z(b) be a polynomial with coefficients in B of degree at most k>=1
in any number of Boolean variables b_1,...,b_N. Work modulo b_j^2-b_j
and write the unique multilinear representative

    N_(B/A)(1+pi z(b)) = sum_S c_S product_(j in S) b_j.

For every nonempty S,

    v_rho(c_S) >= max(1, 2 ceil(|S|/k)-2).          (2)

In particular, modulo rho^T, T>=1, the Boolean degree is at most

    h = k ceil(T/2).                               (3)

The number of variables N does not occur in the bound.

### Proof with formal trace powers

Introduce a formal variable U. The identity

    N(1+U pi z)
      = exp(sum_(j>=1) (-1)^(j+1) Tr(pi^j z^j) U^j/j)   (4)

is an identity of formal characteristic-zero power series. The left side
has U-degree at most e. Compute its coefficients through degree e and
then set U=1. This is not an assertion that an analytic p-adic logarithm
retains the torsion part of a unit.

A term on the right is indexed by nonnegative multiplicities m_j with
sum_j j m_j<=e. Put w=sum_j m_j>=1. Expand z in multilinear monomials.
If a term in z^j uses ell distinct such monomials, its multinomial
coefficient has 2-adic valuation

    sum_a s_2(nu_a)-s_2(j) >= ell-s_2(j),

where s_2 is binary digit sum. This follows directly from
v_2(r!)=r-s_2(r). Across all w trace factors, a term with union support S
uses at least ceil(|S|/k) distinct monomials, counted separately within
each factor. Multiplying (1), the multinomial contributions, and the
denominators in (4) gives a lower bound

    2 ceil(|S|/k)
      + 2w log_2(e)
      - 2 sum_j m_j (s_2(j)+v_2(j))
      - 2 sum_j v_2(m_j!).                         (5)

The omitted sum_j m_j floor(j/e) is nonnegative. Use

    s_2(j)+v_2(j) <= log_2(j)+1,
    sum_j m_j log_2(e/j) >= w log_2(w),
    sum_j v_2(m_j!) <= w-1.

The middle inequality is weighted AM--GM and sum j m_j<=e. Thus the
part of (5) after 2 ceil(|S|/k) is at least

    2[w log_2(w)-2w+1] >= -2                      (6)

for every positive integer w. Sums cannot decrease the resulting
valuation bound. Finally the norm takes value 1 modulo rho at every
Boolean point, so Boolean finite differences show that every nonconstant
coefficient is divisible by rho. This proves (2) and (3).

## Complete integral raw-bank acquisition at fixed precision

Suppose F_1,...,F_P are integral polynomials on B^R of degree at most k.
The requested module is

    M_T = span_(A/rho^T) {
        (N(F_1(x)),...,N(F_P(x))) : x in B^R }.

The following deterministic procedure acquires M_T exactly.

1. Partition x into its 2^(RT) residue classes modulo pi^T, writing
   x=x_0+pi^T y on each cell.
2. If v_pi(F_i(x_0))>=T, column i vanishes modulo rho^T throughout this
   cell. Otherwise its valuation v_i<T is constant on the cell, and

       F_i(x_0+pi^T y)/pi^v_i = 1+pi G_i(y)

   with G_i integral of degree at most k. Its norm is rho^v_i times
   the unit norm in (2).
3. Put D=e k and u=ceil(log_2(D+1)). Use all pi-adic representatives of
   y modulo 2^u, that is, 2e u Boolean digits per coordinate. The
   logarithmic representative-grid theorem in
   [TEICHMULLER_DIGIT_VALUE_MODULES](TEICHMULLER_DIGIT_VALUE_MODULES.md)
   proves that these values generate the FULL cell value module, at
   arbitrary output precision. It applies to any representative set,
   not just a particular physical integer basis.
4. There are N=2e u R Boolean input bits. By (3), every cell output
   polynomial has Boolean degree at most h=k ceil(T/2). Evaluate only
   Boolean words of Hamming support at most h.
5. Compress their value rows over A/rho^T by exact finite-ring module
   normal form, and sum the cell modules.

For Step 4, the Boolean coefficient of a set S is the alternating sum
of values on subsets of S. Conversely every Boolean value is a sum of
coefficient rows. If all coefficients with |S|>h vanish, evaluations at
supports of size at most h generate exactly the same module as all
2^N evaluations. This is module equality over a finite ring, not just a
rank statement over F_2.

The number of evaluations is at most

    2^(RT) sum_(j=0)^min(h,N) binom(N,j),

and a convenient bound on total bit cost is

    2^(RT) (2+eR log(ek+1))^O(kT)
       poly(P,e,T,original written bits).          (7)

Exact norm evaluation uses multiplication matrices or the dyadic tower;
only polynomial cost per sampled word is required. The argument removes
an exponential dependence on e from fixed-precision acquisition. It is
quasipolynomial in the conductor when k,R,T are polylogarithmic. It does
not turn numerical precision T into log T.

## Weighted primitive products: near-minimum depth

For one column, let f_1,...,f_t be integral affine forms on B^R with
primitive LINEAR coefficient rows, and let s_l be positive integer
weights. Individually normalize original forms by their acquired image
ideals first. Forms which are units everywhere can be retained as unit
factors and omitted from the active valuation recursion. Put

    V(x)=sum_l s_l v_pi(f_l(x)),    delta=min_x V(x).

The weighted recursion of
[WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
gives delta, a minimizing residue, and primitive ray normalization. Its
strict local inequality is delta_current<W_current, where W_current
is the sum of weights of active forms. It is valid for affine forms
because a primitive derivative makes their value Haar-surjective.

Here is the strengthened fact needed at positive output precision:

    V(x)-delta <= T-1  implies
    v_pi(f_l(x)) < t+T for every active factor l.   (8)

Indeed, at a residue node let delta_parent be the minimum of the
remaining cost. A child has immediate charge C and remaining minimum
delta_child. Its Bellman regret C+delta_child-delta_parent is a
nonnegative integer. Regrets along a path telescope to V(x)-delta.
An all-active-zero child has C=W_current>delta_parent, so its regret
is at least one. There are therefore at most T-1 such steps on a
near-minimizer. Every other nonterminal step drops at least one active
form. At most t-1 drops can occur while a fixed final factor remains
active. This proves the safe strict bound in (8).

Thus residues modulo pi^(t+T) suffice to decide whether a column is
zero modulo rho^T after primitive normalization. A residue at which
some active factor is still zero at that precision has no near-minimum
continuation. Otherwise all valuations are fixed; retain it only if
their weighted excess over delta is below T. The number of cells is
2^(R(t+T)), independently of weights and original coefficient height.

Different columns may have different factors and weights. Take t to
bound the number of distinct active factors in EACH column; the same
physical residue partition works for the whole bank. No enumeration of
the union of their factor choices is required.

## Weighted unit products: degree independent of multiplicity

On a retained cell, a primitive-normalized column has the form

    gamma rho^r product_l U_l(y)^s_l,   0<=r<T,
    U_l(y)=N(1+pi G_l(y)),                         (9)

where gamma is an acquired unit and G_l is affine linear. Put
c_l=U_l(0), and write U_l/c_l=1+V_l. Each V_l has zero Boolean constant
and its coefficient on a nonempty support S has valuation at least

    max(1,2|S|-2).                                (10)

Expand product_l (1+V_l)^s_l by the integral binomial theorem. A term
surviving modulo rho^T has at most w<=T-1 nonconstant factors. If its
union support is S, (10) gives valuation at least 2|S|-2w. Hence

    |S| <= floor(3(T-1)/2).                       (11)

This bound is independent of both multiplicities and the number of
unit factors. For T=1 it correctly gives a constant function. There is
no expansion into s_l copies in the algorithm; modular binary powering
evaluates (9).

Let K=max_i sum_l s_(i,l) be the largest weighted local degree. Choose
u=ceil(log_2(eK+1)), and N=2e u R Boolean digits, as in the raw theorem.
The full representative-grid theorem remains valid after division by
the known primitive ray divisor: its proof allows fractional
coefficient rows. Evaluate only support size at most the bound (11)
on each of the 2^(R(t+T)) cells, and compress the rows. This acquires the
COMPLETE joint value module of these normalized columns modulo rho^T.
Its structural cost is

    2^(R(t+T)) (2+eR log(eK+1))^O(T)
      poly(P,e,T,log K,normalization/input/output bits). (12)

In particular, (12) has a (log K)^O(T) factor; it is not a
fixed-exponent polynomial in unrestricted binary log K. The stated
QP(n)*poly(original coefficient height) regime takes K<=QP(n) and
t,R,T polylogarithmic in n.

The unit gamma in (9) includes individual image-ideal scalars and the
unit of the Gaussian primitive value divisor. It can be computed by
the already acquired normalization, or calibrated at a local minimizing
word: evaluate the normalized column there, divide out the displayed
unit norm factors, and retain the resulting unit to precision T. No
unpriced local principalization or leading-unit oracle is assumed.
The nonfree global case uses an acquired local basis and the same
image-ideal normalization. All such coordinate and ideal arithmetic is
polynomial in written bits.

Explicitly printing large powered divisors or exact norm values can
take bits proportional to numerical K and to input heights. Those
output costs remain charged. Modular evaluation with factored powers
avoids printing them when only rho^T residues are requested. In
particular, binary weights do not license writing their expanded
normalization in polynomial log K time.

## What is proved, and the remaining precision issue

Both algorithms acquire full local value MODULES, including correlations
between columns, rather than separate value ideals or a guessed rank.
Primitive normalization is essential in (12): it removes arbitrarily
large common valuations from the partition depth before low-support
sampling. This gives a new ramified operation for sparse high-degree
banks, complementing the complete unramified operation.

For an arbitrary divided mixture of these columns, a denominator rho^b
can require raw output precision T+b. Applying (7) or (12) then has an
exponential dependence on b. Divided mixtures need not remain products,
and individual primitive normalization does not bound their joint
Smith exponents. No height-independent polylogarithmic bound on this
residual precision, or complete ramified saturation theorem for all
such mixtures, is asserted here. The global determinant/coefficient
bounds in [GLOBAL_ODD_NORM_VALUE_SATURATION](GLOBAL_ODD_NORM_VALUE_SATURATION.md)
remain distinct from the numerical T cost in (7) and (12).

The core Boolean lemma, raw acquisition, near-minimum depth and weighted
extension were independently checked by the root agent and the proof
auditor; see [RAMIFIED_BOOLEAN_NORM_INDEPENDENT_AUDIT](RAMIFIED_BOOLEAN_NORM_INDEPENDENT_AUDIT.md).
The [two-coordinate successor](DYADIC_TWO_NORM_COORDINATE_MODULES.md)
handles arbitrary precision through an exact image description, and
also records why a universal polylogarithmic residual-depth assumption
would be false. This is a mathematical acquisition theorem; no numerical
experiment or frozen artifact was changed.

The proof auditor's separate [independent review](RAMIFIED_BOOLEAN_NORM_INDEPENDENT_AUDIT.md)
checks the four proof stages and their cost boundaries. In particular the
factor (log K)^O(T) is retained: unrestricted binary multiplicities do not
give a fixed-exponent polynomial dependence on log K. Numerical K bounded
quasipolynomially in the conductor and polylogarithmic t,R,T give the stated
quasipolynomial regime, with polynomial dependence on original coefficient
height and explicitly charged normalization/output bits.

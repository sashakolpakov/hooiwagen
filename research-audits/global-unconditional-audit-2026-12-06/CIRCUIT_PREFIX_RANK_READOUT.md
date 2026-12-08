# Circuit prefix-rank readout without monomial expansion

**Status.** Analytic continuation, 2026-12-07. The mathematical construction
received independent pre-write reviews from the proof auditor and the results
auditor. Full saved-text reviews by the root, proof auditor and Socratic peer
passed. No mathematical executable, experiment, verifier,
import, or frozen replay was run for this note. The later finite-field
implementation also passed the proof auditor's saved-section review.

The prefix-product argument in
[ALGEBRAIC_CHART_SEARCH](../../ALGEBRAIC_CHART_SEARCH.md) already retains every
finite-alphabet word represented by a supplied rational chart. Its generic
price uses expanded monomial coefficients. Here the same argument is
implemented with actual product circuits and randomized polynomial identity
testing (PIT). The price is polynomial in the written circuit size, alphabet
sizes, and a cap on the **formal polynomial prefix rank**, with a fixed
polynomial exponent. Formal degree can be exponential in circuit size.

Every returned physical word and every reported rank overflow is sound.
Coverage of the returned list has a stated Monte Carlo error bound; this is
not a zero-error exact-SVP algorithm. No global bound on the required rank,
or acquisition of a minimum-containing chart, is proved here.

The separate [physical-variable compiler](PHYSICAL_VARIABLE_ACCEPTANCE_COMPILER.md)
explicitly constructs a Boolean-grid normal form by conditioning shared
variables, with all DAG-context costs charged. Its multilinear output
permits exact half-point counts. This is an additional construction,
not a free quotient-identity consequence of the formal PIT used here.

## 1. Input and formal rank

Let $\theta=(\theta_1,\ldots,\theta_k)$ be common scalar parameters over
$\mathbb Q$. For $a=1,\ldots,N$, supply polynomials $P_a,Q_a\in
\mathbb Q[\theta]$ by division-free arithmetic circuits, sharing subexpressions
across all outputs. The allowed gates are addition, subtraction, and
multiplication, with explicitly written rational constants. Assume
$Q_a\not\equiv0$.

Supply a nonempty alphabet $A_a\subset\mathbb Q$ of $L_a$ distinct labels.
Write $M=\sum_a L_a$ and $L=\max_a L_a$. All labels and circuit constants
are charged by their written bit lengths. A label tuple
$b=(b_1,\ldots,b_N)\in\prod_a A_a$ is *represented* if some
$\theta^*\in\overline{\mathbb Q}^{k}$ satisfies

$$
 Q_a(\theta^*)\ne0,\qquad
 P_a(\theta^*)=b_aQ_a(\theta^*)\quad(1\le a\le N).       \tag{1}
$$

For $b\in A_a$, define

$$
 H_{a,b}=\prod_{c\in A_a\setminus\{b\}}(P_a-cQ_a),
 \qquad
 F_{j,b_1\cdots b_j}=\prod_{a=1}^j H_{a,b_a}.           \tag{2}
$$

Empty products are one. Let

$$
 V_j=\operatorname{span}_{\mathbb Q}
 \{F_{j,b_1\cdots b_j}:b_a\in A_a\},\qquad
 \rho_j=\dim_{\mathbb Q}V_j,
 \quad V_0=\mathbb Q\cdot1.                            \tag{3}
$$

These are subspaces of the **ordinary polynomial ring**
$\mathbb Q[\theta]$. They are not spaces modulo Boolean equations, a cap
ideal, an image ideal, or the finite original lattice locus. The algorithm
does not receive those quotient operations for free.

## 2. Final rank bounds every prefix rank

For each $b\in A_a$, put
$c_{a,b}=\prod_{c\in A_a\setminus\{b\}}(b-c)\ne0$.
Lagrange interpolation of the constant polynomial one gives the homogeneous
identity

$$
 \sum_{b\in A_a}\frac{H_{a,b}}{c_{a,b}}
       =Q_a^{L_a-1}.                                    \tag{4}
$$

For a singleton alphabet this reads $1=1$. Multiplying (4) by any element
of $V_{a-1}$ shows that

$$
 Q_a^{L_a-1}V_{a-1}\subseteq V_a.
$$

Since $Q_a$ is nonzero and the polynomial ring is an integral domain, this
multiplication is injective. Therefore

$$
              1=\rho_0\le\rho_1\le\cdots\le\rho_N.     \tag{5}
$$

In particular, a cap on the final rank suffices for every stage. A certified
independent set of $R+1$ prefix products at any stage certifies
$\rho_N>R$. This conclusion uses the nonzero-denominator assumption.
An identically zero $Q_a$ represents no tuples under (1); if denominator
validity is not promised, one may first seek nonzero PIT witnesses for every
$Q_a$ and return `UNKNOWN` when such a witness is not obtained. This adds
$N$ tests and an allocated error budget, and does not mislabel a failed
nonzero search as a deterministic identity certificate.

## 3. Independence from a determinant circuit

For polynomials $f_1,\ldots,f_m\in\mathbb Q[\theta]$, introduce $m$
independent copies $\theta^{(1)},\ldots,\theta^{(m)}$ of the parameter
block and form

$$
 D_f=\det\bigl(f_j(\theta^{(i)})\bigr)_{1\le i,j\le m}. \tag{6}
$$

Then

$$
 D_f\not\equiv0
 \quad\Longleftrightarrow\quad
 f_1,\ldots,f_m\text{ are linearly independent over }\mathbb Q. \tag{7}
$$

A dependence makes every such determinant zero. Conversely, if the
evaluation vectors $(f_1(u),\ldots,f_m(u))$, $u\in\mathbb Q^k$, did not
span $\mathbb Q^m$, a nonzero rational linear combination of the $f_j$
would vanish at every rational point. A polynomial over the infinite field
$\mathbb Q$ with that property is zero. Thus independent polynomials admit
$m$ rational evaluation vectors of full rank, proving (7). The use of
independent parameter blocks in (6) is essential.

Copy the shared circuit into these $m$ blocks and compute the determinant
with a division-free polynomial-size determinant circuit, for example the
standard Berkowitz construction. Thus (6) has size polynomial in $m$ and
the shared input circuit size. No coefficients of a linear dependence,
expanded monomial table, or exact huge integer evaluation are needed.

### Rational PIT at exponential formal degree

The required bit-model PIT is the same operation already used in
[COMPACT_TENSOR_PROOF_CIRCUITS](COMPACT_TENSOR_PROOF_CIRCUITS.md).
The standard integer-circuit result is stated as
[Kabanets--Impagliazzo, Lemma 2.20, attributed there to Ibarra--Moran](https://www2.cs.sfu.ca/~kabanets/papers/poly_derand.pdf).
For clarity, the following elementary reduction also handles the rational
constants and the written-size issue directly.

For every gate, store integer numerator and constant-denominator circuits.
At an addition use
$(N_1D_2+N_2D_1,D_1D_2)$, and at a multiplication use
$(N_1N_2,D_1D_2)$. Sharing is retained, so this conversion has only constant
factor circuit growth. Every denominator is a nonzero integer. The original
polynomial is zero exactly when the integer numerator polynomial is zero.
There is no need to write the numerical values of those denominators.

If $s$ is the written bit size of the resulting circuit, its degree and the
logarithm of the coefficient $\ell_1$ norm are at most $2^{O(s)}$. Indeed,
degrees add under multiplication, and
$\log_2\max(2,\|F\|_1)$ is at most the sum of its two predecessor bounds
plus a constant under either addition or multiplication. Starting from the
written integer constants gives the stated exponential bound.

If the numerator polynomial is nonzero, fix one nonzero integer coefficient.
The number of primes dividing it is at most its logarithmic absolute value,
hence at most $2^{O(s)}$. A uniformly sampled prime in a sufficiently large
dyadic interval, whose endpoint has $O(s+\log(1/\eta))$ bits, is bad for
this coefficient with probability at most $\eta/4$. The interval can also
be chosen so that degree divided by the prime is at most $\eta/4$.
Conditional on a good prime, independent uniform parameter values in the
prime field give a zero evaluation of a nonzero polynomial with probability
at most that ratio, by Schwartz--Zippel.

Prime selection uses uniform integer samples in the interval and exact
polynomial-time primality testing. Prime density gives a polynomial number
of trials in the endpoint bit length and $\log(1/\eta)$; cap those trials
and return `UNKNOWN` on exhaustion, with probability at most $\eta/4$.
Uniform parameter sampling modulo the prime can likewise use capped binary
rejection sampling, allocating total failure probability at most $\eta/4$
over all parameter coordinates and returning `UNKNOWN` on exhaustion.
All circuit arithmetic is then performed modulo the selected prime. Thus
time and randomness are polynomial in $s+\log(1/\eta)$, even if the formal
degree or expanded coefficient height is exponential in $s$.

A nonzero modular evaluation is an exact witness that the rational
polynomial is nonzero. An identically zero polynomial never produces such
a witness. A nonzero polynomial can be mistaken for zero with probability
at most the assigned error, and the explicit sampling failures are charged
in the same budget. Evaluating the cleared integer numerator also
avoids any implicit division by a vanished denominator modulo the prime.

### The same operation over a supplied prime field

There is also a finite-field implementation, needed for
[modular power readout](ORIGINAL_FRAME_MODULAR_POWER_READOUT.md).
Supply the chart circuits and distinct alphabets over a specified prime
field $\mathbb F_p$. Define every $V_j$ as an $\mathbb F_p$-linear span
inside $\mathbb F_p[\theta]$, with represented parameter points allowed in its
algebraic closure. Equations (4)--(7) remain valid. For (7), extend scalars
to the infinite algebraic closure; linear independence of the coefficient
columns is unchanged by that extension.

For a determinant circuit of written size $s$, its formal degree is at
most $2^s$. Choose an extension degree
$\nu=O(s+\log(1/\eta))$ with $p^\nu>4\cdot2^s/\eta$.
A uniformly sampled monic polynomial of degree $\nu$ over $\mathbb F_p$
is irreducible with probability at least $1/(2\nu)$. The usual exact
irreducibility test checks $X^{p^\nu}=X$ modulo the polynomial and the
required gcd tests for prime divisors of $\nu$; factoring the numerical
$\nu$ by trial division is polynomial in the charged parameter $\nu$.
Thus capped sampling constructs $\mathbb F_{p^\nu}$ with polynomial
bit work in $\nu,\log p,\log(1/\eta)$ and explicit failure probability
at most $\eta/4$. Uniform coefficient and parameter sampling use capped
binary rejection as above.

Evaluate the determinant circuit on independent uniform parameter points
in this extension. Schwartz--Zippel bounds a false zero by $\eta/4$;
allocate the remaining allowance to the sampling steps. A nonzero
evaluation is an exact independence witness over the original $\mathbb F_p$.
No prime scan or reduction of rational coefficients occurs in this version,
and the extension field is never enumerated. All subsequent prefix,
overflow, coverage, and fixed-exponent bit-cost arguments apply with these
finite-field ranks. The cost also charges $\log p$ and the written labels.

This is a formal-polynomial rank test in the supplied characteristic.
It does not reduce modulo $\theta_i^p-\theta_i$, a native-image ideal,
or an energy condition. It also does not show that a characteristic-zero
chart or its parameter witness reduces to the supplied finite-field chart.

## 4. The capped algorithm and its error semantics

Fix $R\ge1$ and $0<\delta<1$. Start with the actual empty-prefix product
$1$ and its label. At stage $a$:

1. Extend every retained actual prefix by every $b\in A_a$, multiplying its
   polynomial circuit by $H_{a,b}$ and appending the label $b$.
2. Greedily retain an independent subset. For a candidate $f$, test the
   determinant (6) for the current retained polynomials together with $f$.
   Add $f$ only after a nonzero modular witness. Retain its **actual product
   circuit and prefix**, not a symbolic linear combination.
3. If $R+1$ polynomials have been retained, stop with `OVERFLOW` and their
   independence witness. If a capped sampling step fails, stop with `UNKNOWN`.

There are at most

$$
       T=(R+1)\sum_aL_a\le NL(R+1)                    \tag{8}
$$

independence tests before termination. Use fresh randomness for each test
and error allowance, for example, $\delta/(2\max(1,T))$, including the
sampling-failure allowance. Optional denominator tests receive the
remaining budget. Conditional on every previous random choice, the next
test circuit has the same uniform written-size bound, so the ordinary
conditional union bound applies to these adaptive tests.

On every run the retained polynomials are independent: a zero determinant
can never be reported nonzero. Consequently `OVERFLOW` always certifies
$\rho_N>R$ by (5). On the event that all tests are correct and all capped
sampling steps succeed, the retained polynomials span $V_a$ at each stage.
This follows because a basis for $V_{a-1}$, multiplied by all $H_{a,b}$,
spans $V_a$, and correct greedy independence retains a basis of those
products. Therefore, with probability at least $1-\delta$:

- if $\rho_N\le R$, the algorithm finishes with a basis of $V_N$ and at
  most $R$ associated label tuples;
- if $\rho_N>R$, it reports `OVERFLOW`.

For a represented tuple with parameter witness $\theta^*$, its product in
(2) is nonzero at $\theta^*$, whereas every different same-length prefix
product is zero there. Its prefix therefore cannot be spanned by the other
prefixes. Induction shows that every represented tuple occurs in the final
list on the good event. This is precisely the coverage argument from
ALGEBRAIC_CHART_SEARCH; only the implementation of independence changed.

Decode the final tuples and perform the original integrality, membership,
nonzero, and energy checks. This may retain words without a parameter
preimage, as in the earlier algorithm; valid extra words are allowed.
Every physically checked output is sound on **every** run. If the supplied
chart contains a global minimum, the least passing original energy is the
global minimum with probability at least $1-\delta$ when $\rho_N\le R$.
An empty passing list is only a bounded-error exclusion of the represented
family. Neither original verification of the outputs nor a nonzero
independence witness certifies that every discarded candidate was dependent.
Thus coverage, exclusion, and optimality are Monte Carlo claims, not
Las Vegas or deterministic claims.

## 5. Circuit growth and total price

Let $S$ denote the written chart circuit size, including parameter names and
rational constants. For one coordinate, first form $P_a-cQ_a$ for every
label $c$. Shared prefix and suffix products construct every omitted-factor
product $H_{a,b}$ with $O(L_a)$ additional gates. Thus all the indicators
cost $O(M)$ gates beyond the chart. The simpler separate-product construction
costs $O(\sum_aL_a^2)$ and would also suffice.

At most $O((R+1)M)$ candidate-prefix multiplication gates are ever needed.
Their inputs point to shared existing DAG nodes. Storing labels takes
$O(N(R+1)M)$ label positions even if every temporary prefix is kept.
For a determinant test with $m\le R+1$, replicate the shared DAG in $m$
independent variable blocks and append the polynomial-size determinant
circuit. No expansion of a previously retained product occurs. Fresh
determinant circuits may be discarded after their modular witnesses are
recorded. Keeping all of them would still cost a polynomial in the same
parameters.

Consequently the bit cost, apart from the supplied decoder and original
physical checks, is

$$
 \operatorname{poly}\bigl(S,M,R,N,
     \text{written alphabet bits},\log(1/\delta)\bigr),           \tag{9}
$$

with an absolute fixed polynomial exponent. The number of parameters is
charged in $S$ and in the copied input blocks; it is not an exponent in
(9). The numerical alphabet sizes and the numerical rank cap are charged.
If chart and alphabet construction have quasipolynomial dimension cost
times a fixed polynomial in the original input bits, and $R$ is
quasipolynomial in dimension, (9) preserves that form of bit complexity.
It does not turn a large rank supplied in binary into a cheap cap.

## 6. A high-degree example and the rank limitation

Let all $N$ alphabets be $\{0,1\}$ and use the common chart

$$
 P_a(t)=Z=t^{2^s},\qquad Q_a(t)=1\quad(1\le a\le N).
$$

Repeated squaring and shared outputs have circuit size $O(s+N)$.
At stage $j$ the distinct prefix polynomials are

$$
                   Z^h(Z-1)^{j-h},\qquad 0\le h\le j.
$$

They are linearly independent: their least nonzero powers at $Z=0$ are
distinct. Substitution $Z=t^{2^s}$ preserves independence. Hence
$\rho_j=j+1$, and the circuit algorithm with $R=N+1$ has polynomial cost
in $s+N$ and the confidence parameter. The generic dense monomial bound
from the earlier chart algorithm is $N2^s+1$ in this example. This is a
strict extension of that generic price, not a lower bound on a special
method that recognizes the substitution or uses sparse coefficients.
The represented full tuples here are just the all-zero and all-one tuples;
additional retained tuples need not be represented.

Conversely, take $P_a=\theta_a$, $Q_a=1$, and binary alphabets. The
$2^N$ products $\prod_a\theta_a^{b_a}(\theta_a-1)^{1-b_a}$ form a basis
of the multilinear polynomial space, so $\rho_N=2^N$, despite linear
input circuit size. All binary tuples are represented in this example.
More generally, distinct represented tuples give independent full products
by their separating evaluations. Small arithmetic circuits, small tensor
bond dimension for a different representation, and compact residual
equations therefore do not themselves bound this formal rank.

Multiplication of every prefix product by the same nonzero acceptance
polynomial also leaves its formal span dimension unchanged, by injectivity
in the polynomial ring. Reducing modulo an acceptance ideal could behave
differently, but ordinary circuit PIT does not perform that reduction or
price its computation.

## 7. Application and prior boundary

The [original-frame power adapter](ORIGINAL_FRAME_POWER_READOUT.md) converts
supplied common-pivot power charts into integer coordinate labels with
alphabet bound $U_e=n^{e-1}U^e$. If its transformed numerators and
denominators have small written division-free circuits, the present
algorithm removes mandatory monomial expansion and the resulting generic
degree-dimension bound from the prefix search, provided the formal final
prefix rank is at most the chosen $R$. Chart transformation, shared or
separate denominator construction, numerical alphabet size, pivot choices,
field-root recovery, the numerical power $e$ wherever used by those
operations, and original-coordinate checks retain their stated costs.
There is no quantum call at the lifted rank and no optimization in a powered
lattice. Physical correctness and the original source-frame acquisition
remain exactly as in the adapter.

This note combines the old actual-prefix coverage proof with standard
determinant PIT and the already recorded written-circuit bit model. The
[norm-jet audit](GLOBAL_LOW_INDEX_NORM_JET_SATURATION_AUDIT.md) also uses
fresh adaptive random evaluations to acquire a nonsingular evaluation
matrix, but explicitly charges its physical numerical degree and exact
integer evaluations. The present operation instead certifies formal
independence of compact prefix circuits by modular evaluation, without
materializing those integer values. It supplies neither a new general PIT
derandomization nor a quotient-ring rank oracle.

For the unconditional global exact-SVP goal, a remaining substantive
obligation is to acquire from the original marked input a minimum-containing
chart or chart family with affordable total circuits, alphabets, and formal
prefix ranks, or to supply a different affordable exact selector. The
global relevant-closure coverage and sparse/full-support tensor alternatives
remain available; this note neither bounds their rank nor rules them out.

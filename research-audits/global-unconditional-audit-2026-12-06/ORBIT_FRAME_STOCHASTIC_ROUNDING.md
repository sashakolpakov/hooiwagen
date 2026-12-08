# Smaller square orbit frames by rounding in orthogonal coordinates

This refines the acquired square frame in
[TIGHT_ORBIT_READINGS.md](../../TIGHT_ORBIT_READINGS.md) on every admissible
marked input. Deterministic nearest-plane rounding improves its dimension
bound. Unbiased nearest-plane rounding, followed by the existing exact
certificate, improves it further using the small character multiplicity.
There is no additional geometric promise. This is a preprocessing result;
the uniform exact-SVP prediction and readout theorem remains open.

The ingredients have direct antecedents. The tight-frame replay already
uses nearest-plane, and the [adaptive interval refinement](ADAPTIVE_INTERVAL_FRAME_DEGREE.md)
uses its squared-error bound. [Midpoint rounding](../../MIDPOINT_ROUNDING_CONCENTRATION.md)
uses unbiased adjacent-integer rounding and directional concentration.
[Gaussian orbit frames](../../GAUSSIAN_ORBIT_FRAME.md) already exploit the
rank-r character blocks and proof-only sphere nets. The contribution here
is their application to rounding a supplied continuous square orbit frame,
with exactly r seeds and exact rational output certification.

## Existing data and the deterministic improvement

Write d=rn, and use the original dual norm. The published independent-vector
preparation supplies an incumbent U and independent integral dual rows
v_1,...,v_d with

    b=max_i ||v_i||,             b sqrt(U)<=d Phi_d^2.

They need not generate the entire dual lattice. The original rational
resolvent construction supplies a square rational orbit matrix V whose
physical singular values lie strictly between 0.97 and 1.09. Its rows are
the n signed rotations of r seeds. All original input heights are charged.

Let v_i^* be the exact rational Gram--Schmidt rows. Orthogonality and
||v_i^*||<=||v_i||<=b imply that nearest-plane rounding of any target t
has error

    e=sum_i epsilon_i v_i^*,    |epsilon_i|<=1/2,
    ||e||^2<=sum_i ||v_i^*||^2/4<=d b^2/4.

Round each seed of sigma V and then rotate it. There are d rows, so the
physical error matrix has Frobenius norm at most d b/2. Choose the least
dyadic power sigma>=4db. Its operator error is at most sigma/8, and

    (9/16) sigma^2 G <= A^T A <= (25/16) sigma^2 G,
    sigma sqrt(U)<8 d^2 Phi_d^2.                         (1)

These are the same exact rational certificates as before. This replaces
the earlier deterministic bound 8 d^(5/2) Phi_d^2; the historical replay
and its measured values are unchanged.

## Unbiased nearest-plane errors

At GS step i, working backwards, let c_i be the current rational
coefficient. Write c_i=floor(c_i)+theta_i. Choose floor(c_i) with probability
1-theta_i and ceil(c_i) with probability theta_i, then subtract that
integer multiple of v_i. Integral coefficients require no random draw.

Conditional on all later steps, epsilon_i=c_i-chosen_integer has mean
zero and lies in an interval of length one. The final residual is still
sum_i epsilon_i v_i^*. The coefficients are not asserted independent.
For any fixed real unit direction z, conditional Hoeffding applied in
the backward order gives

    E exp(t <e,z>)
       <=exp(t^2 sum_i <v_i^*,z>^2/8)
       <=exp(t^2 b^2/8).                                (2)

The last inequality uses the orthogonality of the GS rows, not a bound
on the condition number of their original basis. Consequently a fixed
complex unit linear functional has

    Pr[|<e,u>|>s]<=4 exp(-s^2/b^2),                     (3)

by applying the real tail bound to its real and imaginary parts.
Use independent rounding randomness for distinct orbit seeds.

## Control all character blocks without constructing them

In physical orthonormal coordinates the dual action is an orthogonal
operator with the n distinct odd 2n-th roots as complex eigenvalues,
each with multiplicity r. Fourier transformation of each output orbit
and an orthonormal eigenbasis on the input make the error matrix block
diagonal. Its block at a character lambda is

    sqrt(n) C_lambda,

where C_lambda is the r-by-r matrix of the r seed errors projected onto
that character's r orthonormal directions. Both changes are unitary.
This is a proof identity; no algebraic eigenbasis or Fourier coordinates
are needed by the algorithm.

For fixed complex unit u,v in C^r, v^* C_lambda u is a sum of independent
seed functionals. Its real parts have squared directional norms summing
to at most sum_a |v_a|^2=1. Thus (2)--(3) hold for this bilinear test too.
Take a 1/4-net of each complex unit sphere, each of size at most 9^(2r).
The operator norm is at most twice the largest absolute bilinear test
on these two nets. Put

    L=ceil(log_2(8n))+16r.

Since L>=ln(8n)+4r ln 9, a union bound over all n character blocks and
both nets proves

    Pr[||A-sigma V||_physical <= 2b sqrt(nL)] >= 1/2.     (4)

The nets are used only in the probability proof and are not enumerated.

Choose the least dyadic power sigma>=16b sqrt(nL). On (4), the error is
at most sigma/8, so the same exact tightness certificates pass. Every
accepted output therefore satisfies

    sigma sqrt(U)<32 d sqrt(nL) Phi_d^2,
    (25/16) sigma^2 U < 1600 d^2 n L Phi_d^4.             (5)

For fixed r this is O(d^(3/2) sqrt(log d) Phi_d^2) in normalized scale,
and O(d^3 log d Phi_d^4) for the integer reading-energy counter. The old
general guarantees were O(d^(5/2) Phi_d^2) and O(d^5 Phi_d^4), respectively.
These are representation bounds, not measured speedups.

## Exact arithmetic, failures, and selection of the schedule

The scalar b^2 is rational and computed exactly. Dyadic scale selection
uses sigma^2>=256 n L b^2, so neither a square root nor a logarithm at
irrational precision is required. L is computed by integer bit lengths.
Rational GS, backwards updates, and integer outputs have polynomial bit
height by the usual minor bounds. Unbiased rounding adds only a choice
between two adjacent integers at each update.

A rational Bernoulli draw can use rejection from a binary interval of
length less than twice its denominator. Its expected number of attempts
is below two. Exact coin sampling, every failed frame trial, and the
exact Loewner tests have expected polynomial bit cost after preparation.
The expected number of full frame trials is at most two with ideal exact
coins. Accepted outputs are always correct.

For bounded work, cap each of the at most rd coin draws at
ceil(log_2(8rd)) rejection attempts and return FAIL if any cap is hit.
Coupling with exact draws bounds coin failure by 1/8; no conditional
unbiasedness after nonabort is assumed. Each complete frame trial then
succeeds with probability at least 3/8. After k fresh trials the failure
probability is at most (5/8)^k. No exhausted trial is reported as a
certified frame, and source-preparation failures keep their separate budget.

The deterministic schedule (1) remains available. Compare its scale
threshold with the stochastic one using squared rational quantities
and use the smaller schedule, with its corresponding failure convention.
This gives the smaller of the two stated scale bounds. The first-frame
inverse, full-dual completion, index and code-alphabet constructions keep
their original proofs, with the improved numerical bound substituted.
New physical donor tables must be acquired on any changed actual rows.

## Deterministic postprocessing by a pessimistic estimator

The preceding random rounding can also be derandomized at a
dimension-dependent overhead. This is deterministic POSTPROCESSING of the
already acquired short dual rows and rational matrix V. It does not
derandomize the probabilistic source quantum preprocessing or change its
guarantees. The derivation was independently reviewed before this section
was written. Root and the Socratic peer subsequently completed full
saved-text reviews of this addition and passed it.

There is no need to acquire a new orthonormal eigenbasis of an
ill-conditioned input matrix. Fourier-transform the n rows in each lane
of the existing V. At character lambda, these give r vectors W_lambda
spanning the corresponding complex eigenspace. Their singular values lie
in (0.97,1.09), because the full Fourier transform is unitary and V has
the stated physical singular-value bounds. Put

    Z_lambda=(5/6) W_lambda.

This frame has operator norm less than 0.91 and inverse norm less than
5/4. Its coefficients use only rational pairings from V and roots of
unity, together with the normalization 1/sqrt(n). No Fourier coordinates
of an unknown shortest word enter the construction.

An explicit net is obtained by taking all nonzero complex vectors whose
real and imaginary coordinates are j/(8r), with -8r<=j<=8r, and
normalizing each to length one. Retain repetitions if they occur. Its
size is

    K=(16r+1)^(2r)-1.

Rounding a unit vector to this grid changes it in Euclidean norm by at most
sqrt(2r)/(16r); subsequent normalization at most doubles that error.
Thus this is a 1/4-net. For every character and every pair u,v of net
vectors, test the real and imaginary parts of v^* B_lambda u, where
B_lambda is the matrix of the normalized seed errors e_a/b paired with
the vectors of Z_lambda. Put

    M=2nK^2,   q=ceil(log_2(4M)),   m=rd.

There are M real tests and m GS choices. These are explicit integer
quantities. The true orthonormal error block has norm at most
(5/4)b sqrt(n) ||B_lambda||. The factor sqrt(n) is the same orbit
Fourier normalization as above.

Order the m choices by seed, working backwards in GS order within each
seed. A real test is sum_j gamma_j epsilon_j. Its coefficients are fixed
before any rounding choice; only the current GS fractions depend on
earlier choices. Orthogonality and the norm bound for Z_lambda give

    sum_j gamma_j^2 < 0.91^2.

Compute rational dyadic approximations c_j with
|c_j-gamma_j|<=1/(64m). Then sum_j c_j^2<1, and on EVERY rounding path

    |sum_j (c_j-gamma_j) epsilon_j|<=1/64,                (6)

since |epsilon_j|<=1. This is an all-path approximation bound, not a
claim of independent GS errors. The squared-coefficient bound can also
be checked exactly on the written dyadic coefficients.

Set tau=ceil(sqrt(8q)), using an integer squared comparison. For each
partial choice sequence, let S_l be the accumulated approximate value
of real test l and let R_l be the sum of its remaining c_j^2. Use the
pessimistic estimator

    Phi=sum_(l=1)^M sum_(sign=+1,-1)
          exp(sign*tau*S_l + tau^2*R_l/8).                (7)

At the next GS step the two rounding errors are theta and theta-1,
with rational probabilities 1-theta and theta. Conditional Hoeffding
shows that the weighted average of the two next values of Phi is at
most the current value. This holds despite the dependence of all later
GS fractions on the selected branch. In particular one branch never
increases the exact estimator.

Exact comparison of exponentials is unnecessary. Compute certified
intervals of width at most 1/m for the two candidate values of Phi and
choose the smaller upper endpoint. The chosen true value is at most the
smaller true candidate plus 1/m. After all m choices the total additive
increase is at most one. Integral GS coefficients have only one actual
choice and may simply be processed without rounding randomness.

Initially, using sum c_j^2<1,

    Phi_initial <= 2M exp(tau^2/8) < exp(3q)/2.

Here 2M<=2^(q-1) and tau^2/8<2q for q>=1. Therefore
Phi_final<exp(3q). If any final approximate real test had absolute value
at least tau/2, one term of (7) would be at least
exp(tau^2/2)>=exp(4q), a contradiction. Since tau/2<2sqrt(q), (6) gives

    |true real test| < 2sqrt(q)+1/64.

Combining its real and imaginary parts gives an absolute complex test
less than 3sqrt(q). The two-net comparison bounds
||B_lambda||<6sqrt(q), and the frame inverse bound consequently gives

    ||A-sigma V||_physical < (15/2)b sqrt(nq).             (8)

Choose the least dyadic power sigma>=64b sqrt(nq), again by a squared
rational comparison. Then (8) is strictly below sigma/8. The same exact
rational tightness certificates pass, with

    sigma sqrt(U)<128d sqrt(nq) Phi_d^2,
    (25/16)sigma^2 U<25600d^2 n q Phi_d^4.                (9)

The integer reading-energy counter obeys the same latter bound. The
deterministic Babai schedule remains available when its computed dyadic
scale is smaller. Neither this comparison nor (9) changes historical
rows, donor tables, or measured timings.

The net overhead is exp(O(r log(r+1))) times polynomial work in d and
the original written bit length, with a FIXED polynomial exponent in
that bit length. To see the precision claim directly, compute the
rational pairings <v_i^*,V_(a,k)> and normalize them by
b=sqrt(max_i ||v_i||^2). These normalized quantities have absolute value at most
1.09. Certified approximations to roots of unity and positive square
roots then give the required coefficients. Nonzero grid vectors have
norm at least 1/(8r).
Consequently the required additional functional precision is
dimension-dependent; it introduces no input-height-dependent net.
Exact rational GS and its backwards coefficient updates retain their
polynomial bit bounds.

For (7), every exponent has absolute value at most
tau sqrt(m)+tau^2/8, because sum c_j^2<1 and |epsilon_j|<=1. Evaluating
each of the 2M exponential terms to interval width at most 1/(2mM)
therefore supplies the required interval for Phi. Range reduction and
the exponential Taylor series give certified rational intervals in
polynomial time in the argument bit length, this dimension-dependent
magnitude bound, and log(2mM). No exponentially fine precision in the
numerical input height or exact transcendental comparison is assumed.

For polylogarithmic ring rank r this overhead is quasipolynomial in
dimension, with fixed polynomial dependence on original bits. The
result is a deterministic square-frame construction after the stated
probabilistic source preparation. It supplies neither a uniform
coded-agreement margin nor a complete minimum-selection or exact-SVP
algorithm.

## Review and scope

No mathematical executable, replay or frozen artifact was run or changed.
The root derived the stochastic construction. The proof auditor and
Socratic peer independently checked the martingale estimate, Fourier
normalization, two-net bound, and capped-coin accounting. The proof auditor
then completed a full saved-text review of the stochastic portion,
including its constants and failure conventions, and passed it. The
deterministic addition also passed the separate saved-text reviews stated above.
This does not establish a uniform
coded-agreement margin or an exact minimum selector.

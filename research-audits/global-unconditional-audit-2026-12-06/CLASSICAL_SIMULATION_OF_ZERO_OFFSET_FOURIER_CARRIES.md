# Classical simulation of zero-offset Fourier carries at a separated dual scale

Alexander Kolpakov — Advent 2026

Analytical research note, 11 December 2026. This concerns the actual fixed-zero-offset Fourier law, not a law obtained by randomizing physical offsets. No mathematical programs, numerical experiments, tests or builds are used.

## 1. The input and output contract

Use the cyclic input and phase conventions of [Chapter 36](../../manuscript/advent-2026-working/FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md). Thus q is odd, u is an integral vector of ordinary dimension N with gcd(q,u_1,...,u_N)=1, and

    V = Z^N + Z u/q,
    V* = {z in Z^N : z dot u = 0 mod q}.

The geometric taps supply the integer S=||u||^2/q. For b mod q let alpha=b S 2^(-1) mod q, and write

    f_b(k)=e_q(alpha k) exp(-2 pi i b u dot [ku]_q / q^2),
    psi_b(a)=q^(-1) sum_(k mod q) f_b(k)e_q(ak),
    p_b(a)=|psi_b(a)|^2.

All modular halves are in Z/q; the other fractions in the exponential are ordinary rational numbers. Fix 0<epsilon<=1/4 and an integer

    L >= 48 N^2 / epsilon^2.

Suppose a written certificate proves

    lambda_1(V*) > 2 L sqrt(N).                         (1)

There is a classical randomized algorithm whose output distribution has total variation distance at most epsilon from p_b, uniformly for every b. Its bit cost is polynomial in N, L, log q and log(1/epsilon). It uses no enumeration of q labels, no factorization and no list of lattice words. Several conditionally independent samples at the same b are simulated with their joint error charged by the sum of the individual errors.

The sampler is a statement about measured distributions. It does not assert that classical random bits reproduce a pure quantum state or coherent auxiliary registers.

## 2. The actual coordinate grids

Set q_i=q/gcd(q,u_i). The vector q_i e_i lies in V*, so (1) implies q_i>2L for every i. In particular no coordinate is zero modulo q. As k runs uniformly modulo q, [k u_i]_q/q runs uniformly over the centered grid of denominator q_i.

Write the rational number b u_i/q=h_i+delta_i, where h_i is a nearest integer and |delta_i|<=1/2. Since q_i is odd, there is no half-integer ambiguity. The i-th factor in the phase is

    e_q(-h_i u_i k) g_i(k),
    g_i(k)=exp(-2 pi i delta_i [k u_i]_q/q).

For odd Q define the real Dirichlet quotient

    D_Q(x)=Q^(-1) sum_(z=-(Q-1)/2)^((Q-1)/2) exp(-2 pi i x z/Q)
          =sin(pi x)/(Q sin(pi x/Q)),

with its continuous value at removable singularities. On the coordinate grid the exact discrete Fourier coefficients of g_i are D_(q_i)(e+delta_i), with e represented in [-(q_i-1)/2,(q_i-1)/2].

## 3. A bounded trigonometric approximation

Take the discrete Fejer mean of order L on this coordinate grid:

    P_i(k)=sum_(|e|<=L) a_i(e)e_q(e u_i k),
    a_i(e)=(1-|e|/(L+1)) D_(q_i)(e+delta_i).

The discrete Fejer kernel is nonnegative and has mean one because q_i>2L. Thus |P_i(k)|<=1 at every grid point. Parseval gives the exact error expression

    E_k |g_i(k)-P_i(k)|^2
      = sum_e |1-w_L(e)|^2 |D_(q_i)(e+delta_i)|^2,

where w_L(e)=1-|e|/(L+1) inside the window and zero outside.

For 1<=|e|<q_i/2, |e+delta_i|>=|e|-1/2 and is at most q_i/2. The elementary sine bound therefore gives

    |D_(q_i)(e+delta_i)|^2 <= 1/[4(|e|-1/2)^2].

The weighted contribution from 1<=|e|<=L is at most 2L/(L+1)^2<=2/L. The remaining two tails have total at most 1/L. The e=0 contribution vanishes. Consequently

    E_k |g_i(k)-P_i(k)|^2 <= 3/L.                       (2)

These are exact finite-grid estimates, including when a coordinate has proper additive order q_i<q. No independence of the coordinate grids is used.

## 4. Restriction to the cyclic source and absence of aliases

Let |f> be the normalized phase state q^(-1/2) sum_k f_b(k)|k>. Replace the product of the g_i by the product of the P_i, keeping the exact character alpha-sum_i h_i u_i. Call the resulting, possibly unnormalized, vector |P>.

Telescoping the product, using |g_i|=1 and |P_i|<=1, and then Cauchy--Schwarz and (2), gives

    || |f>-|P> ||^2 <= N sum_i E_k |g_i-P_i|^2
                      <= 3N^2/L.                       (3)

The frequency map

    e in [-L,L]^N -> sum_i e_i u_i mod q

is injective. Otherwise the difference of two such e's would be a nonzero vector of V* of length at most 2L sqrt(N), contradicting (1). Therefore the plus-sign q-Fourier transform of |P> has one distinct output label for each tuple e, with amplitude product_i a_i(e), at

    a = -alpha + sum_i h_i u_i - sum_i e_i u_i mod q.    (4)

In particular its squared norm is exactly product_i Z_i, where

    Z_i=sum_(|e|<=L)|a_i(e)|^2.

The central coefficient gives Z_i>=4/pi^2: for |delta|<=1/2, D_Q(delta)>=2/pi, with value one at delta=0. Thus all scalar normalizations are uniformly bounded away from zero.

If d=|| |f>-|P> ||, then || |f>-|P>/||P|| ||<=2d by the triangle and reverse-triangle inequalities. Fourier transformation preserves this bound, and measurement has total variation distance at most the pure-state vector distance. With the stated L, 2d<=epsilon/2.

## 5. The classical sampler and its finite precision

For each i, compute the 2L+1 weights |a_i(e)|^2 and independently sample e_i with probability |a_i(e_i)|^2/Z_i. Return (4). Exact weights would give precisely the measured distribution of the normalized Fourier transform of |P>. There is no product-size list: only N separate one-dimensional arrays are stored and sampled.

The rational arguments of all trigonometric functions have polynomial bit length. The sine quotient, or a stable sinc evaluation at its removable singularity, is computed with certified absolute error. A nonzero e+delta_i is separated from zero by at least 1/q_i; the denominator argument (e+delta_i)/q_i can be as small as 1/q_i^2. Allowing O(log q) extra accuracy bits still controls direct division. Since Z_i>=4/pi^2 and there are only N(2L+1) weights, polynomially many accuracy bits suffice to make the joint numerical sampling error at most epsilon/2. Standard finite dyadic sampling of the resulting rational probabilities uses polynomial bit cost. Truncating its clocks with a declared additional error, absorbed in this allowance, gives bounded running time.

Combining this numerical error with (3) proves the contract in Section 1. The dependence on epsilon is polynomial in its reciprocal through L, not merely polynomial in log(1/epsilon). Constant accuracy is enough for the constant-success forward construction; independent repetition amplifies the probability that a candidate bank contains a captured first-tag section. That useful hit remains unrecognized.

## 6. Consequence for the forward construction

The deterministic cyclic compiler has a direct dual certificate: if its near-scalar matrix is F=s I+W and the original coordinate lattice has index d_L in the cube, then

    lambda_1(V*) >= (s-||W||)/d_L.

Its factor-free progression accepts an arbitrary written polynomial-bit lower bound on s. Thus it can impose (1) for any fixed error allowance, together with the stronger determinant gate for the classical LLL section reader, without changing the native rank or the polynomial exponent in the original input height.

Choose each simulated conditional sample accurately enough that the joint sample law differs by at most 1/100 from the ideal law used in Chapter 36. Apply the exact same classical LLL, field-closure, saturation and paired-ideal procedures to their outputs. Data processing cannot increase total variation. The original constant nonzero-tag capture bound therefore survives with its declared sampling allowance.

Consequently the stronger-scale all-input forward tag-section construction admits a fully classical bounded polynomial-time implementation at fixed native rank. This is an additional implementation theorem for that forward operation, not a shortest-vector algorithm. It supplies neither a lower bound for useful proper original capture nor a classical simulation of an arbitrary coherent continuation of the Fourier circuit.

The original quantum construction remains valid at its stated scales. This result requires the separately checked dual-separation gate (1); it does not silently replace the fixed-zero-offset law by an independently dephased law. At smaller separation the frequency map can have collisions, and the coherent aliases must be retained.

## 7. Unary sampling is already classical at the paired scale

For unary V, write Q=q^(1/n). Its Euclidean dual is the fractional ideal bar(V)^(-1), of ideal norm q, since the normalized trace pairing makes R selfdual. Every nonzero z in V* has |Norm(z)|>=q. AM--GM on the conjugate squares gives

    q0(z)>=q^(2/n), hence lambda_1(V*)>=Q.              (5)

This lower bound uses no shortest-vector algorithm. It applies to the actual ideal in the coefficient metric.

The paired gate in Chapter 36 uses eta>=Q^(-1), tau=192 n^2 eta and

    E=n eta^2+8n tau^2=(n+294912 n^5)eta^2 < Q^(-1).

It therefore implies Q>294912 n^5. For every dyadic n>=4, take epsilon=1/300 and L=48 n^2 300^2=4320000 n^2. Then

    2L sqrt(n)=8640000 n^(5/2) < 294912 n^5 < Q.

The first strict inequality already holds at n=4 and strengthens thereafter. Thus the paired gate itself, with no new height condition, allows classical sampling within total variation 1/300 per sample, uniformly in the common b. All three conditional samples used by the unary forward proof have joint error at most 1/100. To include bounded-clock uniform preparation of b in this same allowance, take numerical error at most epsilon/4 in each conditional sampler, instead of epsilon/2, and allow total variation at most 1/400 for the b register. The three conditional errors then total at most 3/400, leaving exactly that budget for b. Degree two is an ordinary fixed-dimensional terminal and needs no asymptotic claim from this estimate.

Consequently, in the unary paired construction at its original stated scale, the Fourier samples can be classical. The certified canonical-prefix computation is still quantum in that version. At the stronger LLL scale the entire one-step operation is classical. Both statements concern acquisition of a candidate, not guaranteed progress toward a shortest word.

## 8. A quantified limit on useful actual-pair capture at large unary scale

There is a consequence for the exact zero-offset law, independent of any complete-basis linearization test. Assume Q>=16n and, only for this analysis, choose

    L=floor(Q/(8n)).

Then L>=Q/(16n), and (5) gives the strict frequency-injectivity bound (1). The proof of Sections 3--4 applies at this finite L without proposing to enumerate its potentially enormous window. Ignore numerical errors and compare the exact Fourier law with the exact factorized Fejer model. Their single-sample total variation distance is at most 2 sqrt(3) n/sqrt(L); the joint distance for two independent samples at the same b is at most

    4 sqrt(3) n/sqrt(L) <= 16 sqrt(3) n^(3/2)/sqrt(Q). (6)

In that factorized model the difference A=a_1-a_0 satisfies

    A=sum_j d_j u_j mod q,    d_j=e_(0,j)-e_(1,j),
    |d_j|<=2L.

Write the unary amplitude as a_* to distinguish it from sample labels: u_j=a_* t^j mod q. The integral multiplier

    T_d=sum_j d_j zeta^(-j) in R

has T_d(t^(-1))=A/a_* mod q. It therefore maps all V to V and satisfies (T_d-A/a_*)V subset R, even when a shortest word's label is not a unit.

Minkowski gives ||x||<=sqrt(n)/Q for every first x. Every coefficient of T_d x, in either signed power-basis convention, has absolute value at most

    ||d||_2 ||x||_2 <= 2nL/Q <= 1/4.                  (7)

The centered difference tag is congruent to T_d x modulo R. By (7) it equals T_d x exactly, simultaneously for every first x. Hence if any rank-one paired section captures the actual tag pair of a first, its multiplier is T_d. Its exact original projection C is V, because both required inclusions hold on all V. This is a deterministic statement for every output of the comparison model.

Total variation now bounds the probability, under the ideal original zero-offset law, that there exists an original first whose actual tag pair is captured by a proper paired candidate C:

    Pr[some first's actual pair is captured and C != V]
       <= min(1,16 sqrt(3) n^(3/2) q^(-1/(2n))).         (8)

No union bound over the number of firsts is used: (7) holds on their entire ball in the comparison model. Any implementation's declared total-variation and readout-failure allowances are added separately. The estimate concerns actual-pair capture. It does not bound accidental retention of a first with a different second coordinate whose graph norm is outside the protected paired cap.

In particular the sufficient LLL scale Q>=2^(2n+1) times the stated polynomial factor makes (8) exponentially small in n for the ideal law. Increasing compiler height therefore cannot by itself supply a quasipolynomial lower bound for this particular useful-capture event. This does not rule out a different observable, an intermediate-scale operation with the canonical reader, a different original-word readout, or coherent processing beyond the measured sample law.

The reviewed source draft has SHA256 ee8a2ea58f08efd047f6d8a11f12e4c5880b091419a45edc1bab652844bac3f6; this publication copy adds the repository link and this source-version statement.

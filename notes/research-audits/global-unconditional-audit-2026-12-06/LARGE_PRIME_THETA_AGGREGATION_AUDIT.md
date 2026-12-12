# Large-prime theta aggregation: what is actually priced

The integer-energy gate and its exact dynamic program are correct. They do not
yet yield a quasipolynomial algorithm with polynomial dependence on `log p`.
This follow-up implements one genuinely `p`-independent aggregate, the first two
moments of the centered baseline, and identifies the operation still missing
after trying modular traces and a direct quantum projection. The moment
calculation is a specialization of existing moment machinery, not a solution of
the original SVP goal.

## Rechecked identities and existing routes

For a supplied split prime `p`, root `r` of order `2n`, and
`U=P/bar(P)`, the [exact gate audit](EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md)
establishes

\[
 p\|tv/p+w\|^2\equiv(2t/n)(tc+w(r))\pmod p.
\]

For nonzero `t`, integral energy is exactly membership in `U`. The zero fiber
still requires the ideal-`P` syndrome. Centering gives nonnegative increments
`p u²+2a_j u`; truncation and predecessor reconstruction are therefore valid.
Signed rotation gives exactly `(p-1)/(2n)` nonzero residue orbits. The
[implemented transfer](unitary-neighbor-dp/README.md) prices all work, including
rejected transitions, in polynomial numerical `p` cost.

[NATIVE_MODULAR_ORBIT](../../NATIVE_MODULAR_ORBIT.md) gives the same gate as

\[
 [\text{integral energy}]\Theta_{P^\#}
    =\Theta_R+\Theta_U-\Theta_P.
\]

Its `p+1` independent modular branches and the large truncated-channel rank are
valid limitations on representations retaining those branches. They do not
exclude computing the invariant scalar sum or its first useful coefficient by
a different arithmetic circuit. The invariant sum
`F_infinity+sum_a F_a=p(Theta_R+Theta_U)` is an identity; it does not price its
evaluation from one written ideal.

The closest previously priced operations are
[Euclidean carry covariances and fixed-degree interval moments](../../RELATIVE_CARRY_COLLISIONS.md),
[geometric Fourier contraction](../../GEOMETRIC_FOURIER_CONTRACTION.md),
[rational carry projection](../../RATIONAL_CARRY_PROJECTION.md), and
[native scalar returns and learned orbit relations](../../NATIVE_TENSOR_CONTRACTION.md).
They supply exact algorithms when their required short progression, rational
function, homogeneous transfer, or relation description has been acquired.
None supplies a uniform description for the present joint integer-energy
section. In particular, fast numerical evaluation of a small spatial
resolvent does not extract its enormous prescribed time coefficient.

## A baseline aggregate that really removes the prime loop

Put `h=(p-1)/2` and let `c_p` be the centered residue in `[-h,h]`. For uniform
nonzero `t`, rescaling `t` removes the factor `n^(-1)` in `v`, so define

\[
 E_0(t)=p^{-2}\sum_{j=0}^{n-1}c_p(tr^j)^2,
 \qquad C(k,p)=\sum_{u=-h}^{h}u^2c_p(ku)^2.
\]

Squared residues have period `n` under multiplication by `r`. Consequently

\[
 \mathbb E E_0=\frac{n(p+1)}{12p},\qquad
 \mathbb E E_0^2=\frac{n}{p^4(p-1)}\sum_{j=0}^{n-1}C(r^j,p).
\]

Every `C(k,p)` is computable with `O(log p)` fixed-degree weighted-floor-sum
states and polynomial bit arithmetic. Indeed write `u=t-h` and

\[
 z=\left\lfloor\frac{kt+h(1-k)}p\right\rfloor,
 \qquad u^2c_p(ku)^2=k^2u^4-2kpu^3z+p^2u^2z^2.
\]

It suffices to compute

\[
 F_{a,b}(N,A,B,M)=\sum_{t=0}^{N-1}t^a
             \left\lfloor\frac{At+B}{M}\right\rfloor^b,
             \qquad a+b\le4.
\]

Reduce `A,B` modulo `M` and expand their quotient contributions binomially.
For `0<A<M`, `0<=B<M`, let `Y=floor((A(N-1)+B)/M)` and let `S_a(N)` be the
power-sum polynomial for `sum_{t<N} t^a`. Swapping the two summations gives

\[
 F_{a,b}=S_a(N)Y^b-
 \sum_{y=1}^{Y}\bigl(y^b-(y-1)^b\bigr)
 S_a\!\left(1+\left\lfloor\frac{My-B-1}{A}\right\rfloor\right).
\]

After substituting `y=t+1`, the right side uses moments of total degree at
most `a+b`, with the smaller modulus `A`. The Euclidean chain is shared by a
constant number of degree-at-most-four moments. Thus the two baseline moments
cost `poly(n,log p)` bit operations; no interval of length `p` is scanned.
This is the fourth-degree squared-residue specialization of the repo's
existing fixed-degree moment approach.

The [standard-library implementation](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-moments/check.py)
checks 33,600 weighted floor sums by direct summation, all 212 nonzero
correlations at primes 5, 17, and 193, and the degree-32 moments against the
three independently computed baselines `431/193,627/193,494/193`.
[Exact output](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-moments/results.json) for the existing large
native input is:

\[
\begin{split}
 n&=128,\quad p=4294968833,\quad r=3579871529,\\
 \mathbb E E_0&=45813000896/4294968833,\\
 \operatorname{Var}(E_0)
 &=110039228578867725348317352/
   154742671003486216969266179.
\end{split}
\]

The large computation used 65,436 memoized floor-sum states and about 1.42
seconds locally, with zero iterations over the prime field. Cantelli's
inequality at cap 16 certifies that at least **16,368,022** of the 16,777,222
nonzero signed-root orbits have baseline at most 16. This is useful input
information computed without that many visits. It neither determines the
integer-energy coefficients nor identifies a minimum-bearing orbit. Low-degree
moments and integer-energy sections are different outputs; no recovery theorem
between them is asserted.

## Direct warm Gaussian projection still pays for the large quotient

Write `Theta_L(s)=sum_x exp(-pi ||x||²/s²)`. Suppose, even for free, that a
coherent discrete Gaussian on `P#` at width `s` has been prepared. Projecting
onto integral energy has acceptance probability

\[
 a(s)=\frac{\Theta_R(s)+\Theta_U(s)-\Theta_P(s)}{\Theta_{P^\#}(s)}.
\]

For `s²>=2n`, this is `Theta(1/p)` with absolute constants. To verify this
without a mixing assumption, every integral lattice of minimum at least one
has at most `(1+2 sqrt(k))^n` points at energy `k`, by disjoint radius-one-half
balls. Hence for `L=R,U` and
`epsilon=1/(exp((2 pi-2)n)-1)<1/4`,

\[
 1\le\Theta_L(1/s)\le1+\epsilon.
\]

Use `1+2 sqrt(k)<=exp(2k)` for integer `k>=1`. Also `P` is a sublattice of
`R`. Unimodularity and Poisson summation give

\[
 \Theta_R(s),\Theta_U(s)\in[s^n,(1+\epsilon)s^n],\qquad
 \Theta_{P^\#}(s)=p s^n\Theta_P(1/s)
       \in[p s^n,p(1+\epsilon)s^n].
\]

Since `P` is contained in both `R,U`,

\[
 \frac1{p(1+\epsilon)}\le a(s)\le\frac{2(1+\epsilon)}p.
\]

Adding the zero-fiber syndrome to project exactly onto `U` instead changes
the upper constant to `1+epsilon`; it still has probability `Theta(1/p)`.
Ordinary amplitude amplification for this preparation-and-projection routine
therefore makes `Theta(sqrt(p))` calls. This statement does not rule out a
different quantum operation, another width, or a direct preparation on `U`.
At cold widths the origin can dominate, so acceptance probability alone would
not price useful nonzero output.

There is a parallel caution for straightforward uniform modular-trace
sampling. Let `M_b(s)` be the nonnegative Gaussian mass with
`p||x||²=b mod p`, so `F_a=sum_b e_p(ab) M_b`. Parseval gives

\[
 \mathbb E_a|F_a|^2=\sum_b M_b^2
       \ge\Theta_{P^\#}(s)^2/p\ge p s^{2n}.
\]

Its mean `M_0` is at most `2(1+epsilon)s^n`. Thus the relative variance of
this sample mean is `Omega(p)` at these widths. Taking a few uniform modular
branches and averaging is not a priced constant-relative-RMS-error trace
algorithm. This is a statement about that estimator, not every trace method.

## The precise joint operation still missing

For the supplied chart and `B<=n`, define `a_j(t)=c_p(t v_j)`,
`s_0(t)=sum_j a_j(t)^2/p`, and the finite nonnegative-cost product

\[
 G_t(Z)=Z^{s_0(t)}
    \prod_{j=0}^{n-1}\left(\sum_{u:\;p u^2+2a_j(t)u\le pB}
                          Z^{p u^2+2a_j(t)u}\right).
\]

Terms above `pB` may be discarded. A sufficient, falsifiable acquisition
statement for this supplied-neighbor value problem is:

> Compute `sum_{t=1}^{p-1} [Z^{pk}] G_t(Z)` for `0<=k<=B`, together with
> the zero-fiber ideal-`P` coefficients, in
> `exp(polylog n) poly(log p)` bit time, charging construction and every
> failed branch. The arithmetic may stay implicit in `p`; it need not retain
> all residue, modular, or raw polynomial responses.

The coefficients have polynomial written bit length at `B<=n`. Universal
unimodular modular forms reduce the *output* to `O(n)` coordinates but do not
currently acquire the displayed joint section. The known Fourier formula,
scalar trace formula, norm gate, and baseline moments do not evaluate it in
the stated time.

For a shortest **vector**, one additionally needs a priced conditional
version: allow an interval of labels `t` and fixed physical coordinate
prefixes, and return whether the requested energy occurs. Bisection names `t`
with `O(log p)` queries; at that label each coordinate has only
`O(sqrt(n))` possibilities through energy `n`. These restricted series need
not be unimodular modular forms. Acquiring the unrestricted theta coordinates
alone therefore does not supply this extraction step.

Finally, the new
[deterministic half-field factors](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)
do acquire global class coordinates and scalar transports for every marked
input in polynomial time. Their remaining optimization is a **joint**
two-by-two matrix problem over the common real subfield. The new
[half-class coupling family](../dyadic-single-row/HALF_CLASS_THETA_COUPLING.md)
has a quantum quasipolynomial joint solver on its promised inputs despite
exponential separate-summary rank. Its small-relative-denominator transport
does not cover arbitrary inputs. Accordingly neither independent-factor
theta summaries nor numerical small-prime charts repair the missing general
joint acquisition. No impossibility result for nonlinear target-only
extraction, and no unrestricted quasipolynomial SVP algorithm, follows here.

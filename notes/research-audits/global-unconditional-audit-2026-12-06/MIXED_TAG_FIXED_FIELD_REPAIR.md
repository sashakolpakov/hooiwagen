# Fixed-field repair of mixed tags and exact original affine recovery

Analytical audit, 8 December 2026. Author, root, Socratic peer and results
auditor completed full saved reviews through (12), Sections 1–7: all PASS.
The mathematical proof is frozen after those reviews. No mathematical
program, experiment, verifier, build, import or replay was used. No
previously frozen mathematical body or publication checkout is changed.

Given a written full mixed-product matrix, one can acquire the entire
locus of original field vectors whose mixed matrix differs from it by
an arbitrary nonzero scalar in E=Q(zeta_8). The locus is a union of at
most four rational subspaces, each of ordinary dimension four. The
subspaces differ by original root-of-unity phases. Exact affine CVP in
one retained subspace therefore gives sound decision/search for a
specified nonzero primitive residue, with polynomial written cost even
when the energy cap B is given in binary.

This enlarges the supplied-tag interface to unknown E-scaled
tags. It does not acquire such a tag with a guaranteed probability.
The final control shows explicitly why a short mixed-ideal point, its
norm compatibility, and coverage of the original cap are different
conditions. The control source itself is easy by existing algorithms.

## 1. Fields, original input and the repair question

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], pi=1-zeta, and
let (L,H) be an integral positive projective R-lattice of ring rank r.
Retain its original ordinary basis, marking, Gram and rational chart
K L=K^r. The form H is linear in its first variable and q(x)=av_K H(x,x).

Let j be complex conjugation and tau(zeta)=zeta^5. Choose

    rho=j^epsilon tau^k,  epsilon in {0,1}, k odd modulo n/2,
    E=Fix(rho^2)=Q(zeta_8),  d=[K:E]=n/4,
    theta=rho|E,  F=E^theta=Fix(rho).                         (1)

The real-generator condition is essential at n=4. Write u=zeta_8.
If rho(zeta)=zeta^a, then a=5 or 3 modulo eight. Accordingly

    theta(u)=u^5, F=Q(i),          or
    theta(u)=u^3, F=Q(sqrt(-2)).

In both cases theta is the nontrivial involution of E/F. At n=4,
E=K and d=1; all statements below still apply.

For a nonzero scalar p in K, the question is to acquire every subspace
obtained from an E-valued correction c in E^*:

    U_(cp)=ker_Q[rho^2-(rho(cp)/(cp))Id].

The supplied matrix will later provide p and an original field direction.
Neither c nor a bound on its energy or membership is supplied.

## 2. The complete correction equation in the fixed field

Set t=N_(K/E)(p), a nonzero element of E. For c in E^*, put
z=theta(c)/c. Since rho commutes with Gal(K/E),

    N_(K/E)(rho(p)/p)=theta(t)/t.

Cyclic Hilbert 90 says that U_(cp) is nonzero precisely when

    z^d=t/theta(t),  z theta(z)=1.                            (2)

Indeed the first condition is the norm-one criterion for the equation
rho^2(v)=[z rho(p)/p]v. The second is exactly the criterion that z be
theta(c)/c for some c in E^*. These are two distinct checks.

Factor X^d-t/theta(t) over E, retain its E-roots satisfying the second
condition, and for each retained z acquire directly

    U_z=ker_Q[rho^2-(z rho(p)/p)Id].                          (3)

The relative norm of its coefficient is one, so U_z is nonzero.
If v_0 is any nonzero solution, quotients of solutions are fixed by
rho^2, giving U_z=v_0 E and dim_Q U_z=4. This direct implementation
does not need to construct c.

For completeness, a correction can also be written explicitly. If
z!=-1, take c_0=1+z^(-1), which satisfies theta(c_0)/c_0=z. For z=-1,
take any nonzero theta-anti-invariant element of E. All solutions are
c_0 F^*. Their F-scaling does not change rho(cp)/(cp), hence gives the
same U_z. Thus (2)--(3) account for EVERY E-valued multiplier, not only
small or integral multipliers.

The raw polynomial has at most gcd(d,8)<=8 roots in E, because ratios of
two roots belong to mu_8 and have d-th power one. The norm-one filter
sharpens the count. Once a retained root exists, all other retained
roots differ by eta with

    eta in mu_8, eta^d=1, eta theta(eta)=1.

There are exactly gcd(d,2) such ratios if theta(u)=u^5, and gcd(d,4)
if theta(u)=u^3. Thus at most two or four subspaces survive respectively.
No root or no retained root is an exact failure of this correction
class for the supplied p, not a NO statement about the original lattice.

## 3. Exact projective product locus and phase equivalence

The repaired subspaces have the exact geometric meaning

    union_z (U_z minus {0})
      ={v in K^*: v rho(v)/p belongs to E^*}.                (4)

For the forward direction, set c=v rho(v)/p. Equation (3) gives
rho(c)/c=z. Hence rho^2(c)/c=z theta(z)=1, so c belongs to E.
Conversely a representation v rho(v)=cp with c in E^* gives (2)--(3).
Thus (4) is not merely a necessary semilinear condition. A particular
chosen representative c_0 need not make every v reproduce c_0p; the
allowed F-scaling accounts exactly for this freedom.

All retained subspaces are root-phase translates of one of them. For
distinct retained roots z and z eta, the above ratio eta belongs to
mu_d. The map

    mu_(2n) -> mu_(2n),  xi -> rho^2(xi)/xi

has image mu_d: for the odd exponent a in (1), v_2(a^2-1)=3, so its
image has order 2n/gcd(2n,a^2-1)=n/4=d. This also gives the trivial
image when n=4. Enumerating at most 2n root phases acquires xi with
rho^2(xi)/xi=eta. Then

    U_(z eta)=xi U_z.                                        (5)

Multiplication by xi preserves original L and q, and acts trivially on
L/pi L since every root phase is one modulo pi. Consequently every
retained branch has the same original minimum in each specified
primitive residue. One retained branch suffices for decision/search;
the whole exact locus may still be recorded with at most four branches.

## 4. Full matrices and arbitrary-binary-cap original readout

Supply a nonzero written matrix Z in Mat_r(K). A desired witness is

    Z=s x rho(x)^T,  x in original L minus {0}, s in E^*.      (6)

The unknown scale s need not be integral, short, or separately written.
Choose a nonzero diagonal pivot p=Z_bb; if no such pivot exists, reject
the matrix. Set w_i=Z_ib/p, so w_b=1. Check exactly that

    Z_ij=p w_i rho(w_j)  for every i,j.                       (7)

Every matrix (6) passes, with w=x/x_b. A matrix failing (7) cannot be
an E-scaled genuine mixed tag and is rejected in polynomial time.
One nonzero diagonal pivot is sufficient; trying at most r pivots is
also a bounded implementation. The scalar repair above supplies the
exact locus

    {x in K^r minus {0}: x rho(x)^T in E^* Z}
          =union_z (w U_z minus {0}).                        (8)

For example, membership of v in U_z gives v rho(v)/p in E^* by (4),
and multiplying (7) verifies the forward inclusion. The converse
follows by the pivot ratios. The map v->wv is injective, so every
space in (8) has rational dimension four.

Fix a specified NONZERO class a in L/pi L and a binary integer B>=1.
On one retained branch U=wU_z, rational kernels and integer normal
forms decide and acquire

    U intersection (a+pi L)=v_a+Lambda,
    Lambda=U intersection pi L.

If the affine intersection exists, Lambda has rank four. Exact CVP
with target -v_a, in its restricted ORIGINAL rational metric, finds
the least-energy point of this intersection. Verify original membership,
the class and q<=B. Its nonzero class excludes zero. A failed cap check
is exact for this branch, and by (5) for every retained branch.

If a witness x as in (6) has this class and q(x)<=B, multiplying it by
the appropriate inverse root phase places a word of the SAME class and
energy in the chosen branch. The algorithm therefore succeeds. Every
returned word passes the original checks. In fact (7)--(8) also ensure
that its mixed product is E-proportional to Z, though exact reproduction
of the supplied Z is not needed for original decision/search.

Without a specified residue, exact SVP in U intersection L finds its
nonzero minimum; phase equivalence again covers every branch. This is
an optimizer over the acquired locus, not an optimizer over L unless
that locus is known to contain an original minimizer. Listing the full
ball is a separate output-sized operation: no polynomial-in-log(B)
bound on printing all through-B words is asserted.

All failures are bounded. Norm t is acquired by exact field arithmetic,
with polynomial written height. The polynomial in (2) has degree d<=n
over the fixed degree-four field E; factorization and its at most eight
E-roots have polynomial bit cost. Root filtering, the rational kernels,
the at most 2n phase trials, (7), all original intersections and their
Gram matrices have polynomial written cost. Exact CVP/SVP has ordinary
dimension four and the existing rational-Gram interface. The bit
exponent is absolute, also on malformed matrices, empty branches and
arbitrary binary B. No correction-energy bound, unit search or
class-group computation occurs in this algorithm.

This extends the supplied full-tag decoder and its small-field geometry
in [MIXED_GALOIS_FULL_TAG_READOUT](MIXED_GALOIS_FULL_TAG_READOUT.md).
Related prior semilinear component readout is in
[ORBIT_FREQUENCY_LINE_READOUT](../../ORBIT_FREQUENCY_LINE_READOUT.md)
and [SLOPE_IDEAL_DESCENT](../../SLOPE_IDEAL_DESCENT.md).
The field-root operation is the established
[number-field factorization algorithm of Landau](https://doi.org/10.1137/0214015);
an independently verified primary statement with explicit polynomial
arithmetic and bit bounds is
[A. K. Lenstra, Section 4, Theorem (4.5), pp. 253–254](https://ir.cwi.nl/pub/2541/2541D.pdf#page=9).
The exact rational-Gram interface is in
[SUBFIELD_HEIGHT_CYCLE_CVP](../../SUBFIELD_HEIGHT_CYCLE_CVP.md) and
[Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf).

## 5. A genuine promised input with short incompatible points

The following independently reviewed control concerns the stronger
positive primitive promise, not merely an arbitrary fractional example.
Let n>=8, pi=1-zeta, and q_0(x)=av_K(x bar(x)), the squared coefficient
norm on R. For any integer c>=n, of arbitrary binary size, put

    alpha=1+c pi bar(pi),  L=(R,q_alpha),
    q_alpha(x)=q_0(x)+c q_0(pi x),  B=2c+1.                  (9)

The module pi R is the even coefficient-sum lattice, so every nonzero
element of it has coefficient energy at least two. Every nonzero x in
R has q_0(x)>=1, whence q_alpha(x)>=1+2c. Equality is attained exactly
by signed monomials. For x in pi R, both terms have coefficient energy
at least two; x=1+zeta attains both, since pi x=1-zeta^2. Therefore

    mu(L)=B,  mu(pi L)=B+1,  mu(L)>2B/3.

The entire nonzero original cap-B ball consists of the signed monomials.
The unique nonzero primitive class is positive. This is a free input,
already handled by the old square route, not a hard-family claim.

For EVERY real-generator channel rho(zeta)=zeta^a as in (1), define

    p_rho=(1+zeta)/(1-zeta^a),  beta_rho=alpha rho(alpha).

Both numerator and denominator generate the unique norm-two prime,
so p_rho is an R-unit in the acquired mixed ideal I rho(I)=R. The
identity (1-zeta^a)^(-1)=(sum_(j<n) zeta^(aj))/2 has one coefficient
+1/2 or -1/2 at each power-basis position. Multiplication by 1+zeta
or 1-zeta^2 therefore leaves coefficients only 0,+1,-1. Hence

    q_0(p_rho)<=n, q_0(pi p_rho)<=n,
    rho(pi)p_rho=1+zeta, pi rho(pi)p_rho=1-zeta^2,
    q_(beta_rho)(p_rho)<=n+c(n+2)+2c^2
                      <=3c^2+3c < B^2.                    (10)

Thus every channel supplies an explicit short mixed-ideal unit. The
relative norm is nevertheless incompatible with an uncorrected tag.
Write u=zeta_8, epsilon=1+sqrt(2), and d=n/4, which is even here.
The polynomial X^d-u gives

    t=N_(K/E)(p_rho)=(1-u)/(1-u^a), theta(t)=t^(-1),
    t=-i epsilon^(-1)      when a=5 modulo eight,
    t=u^(-1)epsilon^(-1)  when a=3 modulo eight.             (11)

Its identity absolute value is sqrt(2)-1. Thus
N_(K/E)(rho(p_rho)/p_rho)=t^(-2) is not one, and the uncorrected
semilinear kernel is zero in every channel. Root phases only multiply
this norm by a root of unity and cannot remove its magnitude defect.

## 6. What the exact repair does and does not fix on this input

We use the elementary unit description O_E^*=mu_8 times <epsilon>.
For clarity, if b is a unit, b/bar(b) is an algebraic integer unit of
absolute value one at every embedding, hence is u^j. Every b-bar(b)
is divisible by u-u^(-1), of dyadic valuation two; u^j-1 has valuation
one for odd j. Thus j is even, and multiplying by u^(-j/2) makes b
real. The real units are +/-epsilon^Z. To verify the minimal-unit
step, for 1<v<epsilon and v'=+/-1/v the sqrt(2) coefficient
(v-v')/(2sqrt(2)) lies strictly between zero and one. Scaling a
positive real unit by epsilon therefore reduces it to one. This proves
the stated description without a unit-group oracle.

For (11), equation (2) asks for z^d=t^2, whose epsilon exponent is -2.
Any such z is a unit, because its d-th power is a unit. Its integer
epsilon exponent k would obey dk=-2, impossible when d>=4. Therefore
for n>=16 NO E-valued multiplier gives a nonzero repaired subspace,
even if its size and membership are unrestricted. This proves failure
of this precise correction class on these candidate points, not failure
of every correction or useful-point sampler.

Full-field compatibility alone is easy to repair. For ANY nonzero p,

    q=p rho(p),  ker_Q[rho^2-rho(q)/q]=p E,                  (12)

because rho(q)/q=rho^2(p)/p. On the example, p is a unit, so this
multiplier rho(p) preserves the mixed ideal R and the new line contains
the original integral point p. Yet pE contains no NONZERO original cap-B word.
A signed monomial in pE would give p=+/-zeta^j v with v in E^*.
Taking norms gives t=xi v^d for a root of unity xi. Then v is a unit
and its epsilon exponent k would satisfy dk=-1, impossible for d>=2.

Thus the exactly acquired compatible line has an original integral
point but fails the cap, and its actual affine CVP correctly rejects.
Other full-field repairs remain possible: on this easy example p^(-1)
repairs p to 1 and recovers the original minimum. No general energy or
complexity lower bound for scalar corrections is asserted.

## 7. The strengthened positive-only supplier interface

The readout accepts any matrix (6), not only an exact mixed tag. No
separate bound on s, s^(-1), or a correcting multiplier is needed beyond
the written matrix length. On a positive primitive query, a proposal
rule with inverse-quasipolynomial mass on ONE such matrix for an
original through-B word in the requested class would suffice, provided
its per-call cost and output length are quasipolynomial on ALL inputs.
Amplification followed by the exact decoder gives the required valid
word. No correct emptiness certificate from the proposal rule is needed.

Neither the exact repair nor distribution-free mixed-product averaging
proves that success mass. The latter guarantees that one genuine
real-generator tag has tensor energy at most B^2, as proved in the
[full-tag note](MIXED_GALOIS_FULL_TAG_READOUT.md). Equations (9)--(12)
show why an arbitrary short point from that mixed ideal cannot simply
replace a useful tag, even across all channels. The existing
[Fourier-square supplier](../../FOURIER_SQUARE_RECOVERY.md) handles the
control family; no strict separation from the entire prior portfolio
is claimed.

The operation proved here is constructive fixed-field repair, exact
projective-locus decomposition and original affine readout, with all
failures and binary-cap costs priced. Uniform acquisition of a useful
matrix and the unrestricted minimum algorithm remain unproved.

Review record: author, root, Socratic peer and results auditor completed
full saved reviews through (12), Sections 1–7: all PASS. Only the verified
primary citation, explicit nonzero wording and factual metadata changed
after those reviews. The decoy/control was supplied by the results auditor.

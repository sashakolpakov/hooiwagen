# Arbitrary-grade affine harmonic caps and low-degree value lattices

Constructive note, 10 December 2026. The shifted quadratic kernel extends the earlier grade-two slice calculation to every integer grade and removes the square-normal requirement. The optional degree formulation gives a separate quantified cap width. These are extensions past perpendicular squared radius one, not a guarantee of a passing minimum-bearing section on arbitrary input.

## 1. The measured slice and the positive interval

Let L be an ordinary positive integral unimodular lattice of rank N>=5. Give any primitive u in L, put A=q(u), and give an integer grade c>=2 and a nonzero integer reading k. Put

    d=N-1, a=k^2/A, delta=c-a.

The main quadratic theorem uses h=2 and epsilon_*=1/d. An optional degree h>=2, chosen independently of c, uses

    H=sum_(j=1)^(h-1) 1/j,
    epsilon_*=min(1/(4H), H/(2d)).                         (1)

The passing interval is

    c-1-epsilon_* <= a < c.                              (2)

All parameters are computed from the input slice. If a>c there is no grade-c word in the slice; if a=c its only possible grade-c word is (k/A)u, checked directly for membership. The theorem below handles(2). The main quadratic case has O(N^2) features and numerical congruence modulus 2dA, independently of c. Unimodularity ensures that primitive u has primitive integral reading and supplies the later short-normal portfolio; no square-normal construction is needed.

Acquire v in L with b(u,v)=1, B=L intersect u^perp, and z=v-u/A. Then every source word with reading k has the unique form

    x=kv+B n=(k/A)u+y, y=kz+B n, n in Z^d.

Write q(y)=Q, q(y')=Q', t=b(y,y'). Thus b(x,x')=a+t and q(x)=a+Q. Our interpolation polynomial is the integer-valued polynomial

    P_(c,h)(T)=prod_(j=1)^h(T-c+j)/h!
              =binom(T-c+h,h).                          (3)

It is one at T=c and zero at c-h,...,c-1. If two distinct grade-c words have this reading, their inner product is at most c-1 and at least 2a-c>=c-2-2epsilon_*>c-3. Integrality therefore leaves only c-2 and c-1. Both are roots of(3) for every h>=2. This cap restriction is why the degree need not grow with c; it is not a full-sphere positivity assertion.

## 2. The quadratic metric and its polynomial modulus

Write epsilon=c-1-a, so delta=1+epsilon. The degree-two kernel is

    Khat=[Z2+(1-2epsilon)t+delta^2/d-epsilon(1-epsilon)]/2,
    Z2=t^2-QQ'/d.

It is positive definite on constant, linear and trace-free quadratic features whenever -1<epsilon<=1/d. For epsilon<0 all displayed weights are positive. For 0<=epsilon<=1/d and d>=3, the linear weight is positive; the constant is positive because delta^2/d>=1/d>=epsilon and the omitted positive terms make the endpoint strict. The ordinary dimension is P=d(d+3)/2.

On the grade-c affine sphere this kernel equals P_(c,2)(a+t), and off that sphere its difference is exactly (delta^2-QQ')/(2d). Choose D=2dA and restrict the actual source to q(x)=c mod D. Writing q(x)=c+Dm and q(x')=c+Dm' gives QQ'-delta^2=Ddelta(m+m')+D^2mm'. Both Ddelta/(2d)=Ac-k^2 and D^2/(2d) are integers. Thus the positive metric is integral on the ACTUAL congruence value lattice without rescaling. Sections 4--5 below supply its acquisition and complete original-word reader. This case alone works at every grade c with polynomial A,c costs and explicit residual delta<=1+1/d.

## 3. Optional degree-controlled positive harmonic coefficients

For ell>=0 let Z_ell(t,w), w=QQ', be the monic harmonic projection kernel in d dimensions:

    Z_ell(t,w)=sum_(j=0)^floor(ell/2)
      (-1)^j ell! w^j t^(ell-2j)
      /[4^j j! (ell-2j)! (d/2+ell-j-1)_j].               (4)

Here (b)_j is the rising product and the j=0 term is t^ell. This kernel is the inner product of the trace-free projections of y^tensor ell and y'^tensor ell. Indeed the Laplacian recurrence is

    coefficient_j/coefficient_(j-1)
      =-(ell-2j+2)(ell-2j+1)/[2j(d+2ell-2j-2)].

It makes the polynomial harmonic, and its difference from t^ell lies in the trace subspace. Orthogonal projection in the positive tensor metric therefore gives(4) and a positive metric on the full harmonic space. All constructions are rational in a rational coordinate frame; no orthonormal square roots are required.

Write P_(c,h)(a+t)=sum_(j=0)^h p_j t^j. On the sphere Q=Q'=delta, triangular harmonic conversion gives

    t^j=sum_(r=0)^floor(j/2)
      j! delta^(2r) Z_(j-2r)(t,delta^2)
      /[(j-2r)! 4^r r! (d/2+j-2r)_r].

Substitution of(4) verifies this identity by cancellation of the lower powers. Consequently define the exact rational coefficients

    A_ell=sum_(r=0)^floor((h-ell)/2)
      p_(ell+2r) (ell+2r)! delta^(2r)
      /[ell! 4^r r! (d/2+ell)_r].                        (5)

Every A_ell is strictly positive under(2) with the optional bound(1). For a>=c-1 this follows because P_(c,h)(a+t) has nonnegative coefficients, all positive-degree coefficients are positive, and the constant receives a positive degree-two contribution when a=c-1. For the new range put a=c-1-epsilon, 0<=epsilon<=epsilon_*, and write

    P_(c,h)(a+t)=(t-epsilon) g(t),
    g(t)=prod_(j=1)^(h-1)(t+j-epsilon)/h!, g0=g(0)>0.

Let S=sum_j 1/(j-epsilon), and let e_j denote the elementary symmetric functions of these positive reciprocals. Since epsilon<=1/(4H)<=1/4, S<=4H/3 and epsilon S<=1/3. The elementary inequality j e_j<=S e_(j-1) gives

    p_ell=g0(e_(ell-1)-epsilon e_ell)>0  (1<=ell<=h),
    p0=-epsilon g0,
    p2=g0(S-epsilon e2)>=g0 S(1-epsilon S/2)>=5g0 H/6.

All conversion weights in(5) are positive. Thus A_ell>0 for ell>=1, while

    A0>=p0+(delta^2/d)p2
       >=g0[-epsilon+5delta^2 H/(6d)]>=g0 H/(3d)>0.       (6)

We used delta=1+epsilon and epsilon<=H/(2d). The certified additional residual is epsilon_*. When d>=2H^2 it equals H/(2d), of order log(h)/d. The larger of this certificate and the quadratic certificate may be used, with its own metric and degree. Neither statement places the longitudinal energy substantially below c-1.

## 4. The optional-degree numerical congruence modulus

Set Khat(t,Q,Q')=sum_(ell=0)^h A_ell Z_ell(t,QQ'). Its harmonic feature vector Phi(y) contains the constant, all linear coordinates and the trace-free tensors through degree h. The ordinary feature dimension is

    P=sum_(ell=0)^h dim Harm_ell(R^d)
     =binom(d+h,h)-binom(d+h-2,h-2).                      (7)

The metric with weights A_ell is positive definite on this whole feature space. On Q=Q'=delta it equals P_(c,h)(a+t). Since Khat depends on Q,Q' only through w=QQ', exact polynomial division gives

    Khat-P_(c,h)(a+t)=(QQ'-delta^2) R(t,QQ')              (8)

for a rational polynomial R. No numerical moment or unknown shell identity is used.

Here is a deliberately generous explicit denominator. Put

    Qden=prod_(j=0)^(2h)(d+2j), Tden=2^h h! Qden,
    D=h! Tden^2 A^(6h)
     =2^(2h)(h!)^3 A^(6h) Qden^2.                        (9)

Tden clears every coefficient in both(4) and the monomial conversion preceding(5): each rising product becomes a product of distinct factors d+2j after extracting its powers of two, and the remaining factorial denominators divide h!. The shifted coefficients p_j have denominators dividing h!A^h. The delta^(2r) factors add at most A^h; the harmonic projection adds one further Tden. Synthetic division in(8) adds at most A^h. Substituting t=T-a and w=(U-a)(V-a) adds at most A^h, and an additional factor delta adds A. Thus(9) clears both R(T-a,(U-a)(V-a)) and delta times that polynomial. The exponent6h safely dominates these powers. This argument concerns the invariant pairwise kernel; no denominator from an arbitrarily chosen harmonic basis is omitted.

Use the ACTUAL source S_c={x in L:b(u,x)=k, q(x)=c mod D} and its actual value lattice Gamma=span_Z{Phi(x-(k/A)u):x in S_c}. If U=q(x)=c+Dm and V=q(x')=c+Dm', then

    QQ'-delta^2=D delta(m+m')+D^2 mm'.

Equations(8)--(9) show Khat(Phi(y),Phi(y')) is integral, because P_(c,h)(b(x,x')) is integral. Hence the displayed positive metric is integral on Gamma without rescaling. Moreover log D=O(h log(d+h+A)), independently of the original Gram height. For the main quadratic metric use its much smaller D=2dA instead of(9).

## 5. Exact value acquisition and original-word readout

The degree-three acquisition in the published grade-two theorem extends literally to total degree h; the details are included to fix its numerical cost. Write F(n)=q(kv+B n), and use the vector of all monomials in n of total degree at most h, of size P0=binom(d+h,h). Factor the numerical D by trial division, with that numerical cost charged. At each prime power dividing D, exact integral congruence reduction splits the quadratic part into blocks of size at most two. A least-valuation diagonal splits a one-dimensional block; an off-diagonal least valuation gives a unit diagonal after a sum at odd primes, or an invertible two-dimensional block at two. Carry the affine term. CRT idempotents split the local block coordinates, and all cross-block/cross-prime terms vanish modulo D.

Process these blocks by a dynamic program whose state is only F mod D. Each block has at most D^2 digit choices. Translation acts linearly on the monomial vector. At merges SUM the actual integer value modules by HNF, retaining the constant coordinate to detect an empty path set. The terminal state c mod D therefore gives exactly the span of values on representatives of all accepted residue classes. There is no D^d list or capped-shell oracle.

Close this module under period translations D Z^d. If T_v is translation on degree-at-most-h polynomials, then for every integer m, including negative coordinates,

    T_(Dm)=sum_(|alpha|<=h) prod_i binom(m_i,alpha_i)
                     prod_i(T_(D e_i)-I)^(alpha_i).       (10)

The right side has integer coefficients and exactly P0 terms. Conversely each displayed difference is an integer combination of period translations. Applying these differences to the acquired seed module therefore acquires the exact whole-source value module. Its rational linear image under Phi, followed by ordinary HNF, is Gamma itself, not its saturation. A nonempty source contains one complete translate of D B; the harmonic coordinate polynomials are independent, so Gamma has full rank P. Empty source states are rejected exactly.

All source acquisition has polynomial cost in N,h,D,P0,c and the original written bits, with an absolute exponent on original bit height. Representatives, monomial values, translation matrices and HNF bases have polynomial heights in these quantities. In the quadratic case A=poly(N) gives polynomial numerical D and P0 for every c<=N. In the optional case A=poly(N), h=polylog(N) gives quasipolynomial D and P0, independently of c<=N. Explicit features satisfy P=N^O(h) when h<=N; for h=O(log N) this is N^O(log N). No logarithmic-qubit replacement for the ordinary unit-list dimension is claimed.

Every actual grade-c word in the slice has Khat-norm P_(c,h)(c)=1. Distinct such words have mutual inner product c-2 or c-1 by the cap calculation in Section 1; their tags are orthogonal. Run the ordinary integral unit-list algorithm in the explicit dimension P. For each returned signed unit, retain constant coordinate1, recover y from the linear coordinates, put x=(k/A)u+y, and verify original lattice membership, reading, q(x)=c and every Phi coordinate. This rejects all ghost units. Completeness retains every actual grade-c source word, with the unit algorithm's allocated failure probability.

The total cost is polynomial in the acquired numerical source parameters, followed by the ordinary P^O(log P) unit stage with a fixed polynomial exponent in original height. For an input-derived finite bank, primary short-vector acquisition supplies N independent actual vectors of norm at most12N in a unimodular source. Saturating each line gives primitive normals with A<=144N^2. Enumerate grades c=2,...,N and nonzero readings |k|<=floor(sqrt(Ac)), using exact integer comparisons for the endpoints. This has polynomial numerical size; every empty or failed slice is charged. The normals span, so every nonzero first has a nonzero reading somewhere, but that does NOT imply the corresponding a meets(2). The grade1 interface is the existing ordinary unit list. No passing occupied higher-grade branch is presumed.

## 6. What repeated slices can measure

The same kernel works for several fixed integral readings with remaining dimension d>=3. Let their independent dual normals have Gram K, let the reading vector be b, and acquire an actual affine source by integer preimage solving. Its least real squared norm is a=b^t K^-1 b; the perpendicular dimension is d=N-r. Use the denominator m of a instead of A in the preceding invariant calculation. The quadratic modulus is2dm; the safe optional-degree replacement for(9) is h! Tden^2 m^(6h). Exact quadratic-residue acquisition and constant/linear readout are unchanged. For c<=N, a written polynomial-norm short-reading family of r=polylog(N) has quasipolynomial denominators and a quasipolynomial numerical label portfolio; all of that portfolio is paid. At remaining ranks at most two, exact low-rank CVP supplies the minimum in each attained affine fiber directly.

Appending an independent reading has an exact nonnegative longitudinal increment: if w is its dual normal projected perpendicular to the old normal span, and rho is the new reading minus its prediction from the old ones, then a_new=a+rho^2/q(w). Thus the residual grade c-a never increases, and the affine rank drops by one. Once(2) holds, the above algorithm completely reads that grade slice. The stopping condition is therefore acquired, rather than a claim about cap moments or minimum-bearing state mass.

This is not a proved quasipolynomial-depth extraction scheme on every input. The increment may be zero on the unknown minimum, and neither a logarithmic number of readings reaching(2) nor a compact portfolio covering the necessary reading choices is supplied beyond its stated numerical price. The index-free Gaussian theorem can prepare the same attained cold projections with its charged accuracy and residual-width costs, but does not convert this measured rank/energy change into a guaranteed first-word probability. Input-derived sections meeting the stopping condition remain the main extraction task.

The operative predecessor is [AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md](AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md) at publication e21cfe392c443a9fad8c7c4c4a2ca235e1bf5cd9, SHA2568c25487120dbfc9bfefdd09acd6ca7f6720e95dac5c0620e8ae22eb9644021c0. Historical private review provenance: source116, SHA prefix94f9e89c. Ordinary integral unit acquisition uses the published [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), SHA25646fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a. The shifted quadratic metric, arbitrary-grade and nonsquare-normal scope, degree-controlled coefficient interval, denominator and acquisition above are separate from that frozen grade-two note. The [manuscript chapter](../../manuscript/advent-2026-working/AFFINE_HARMONIC_CAPS.md) reproduces the complete quadratic proof and original-word reader.

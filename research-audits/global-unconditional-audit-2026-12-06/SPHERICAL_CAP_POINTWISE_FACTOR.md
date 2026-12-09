# An explicit pointwise factor on a spherical cap

Research audit, 2026-12-09. Root derived the inward-cone argument while the Socratic peer priced a separate cap-moment metric. All four full private and final repository-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Domain and statement

Let n>=4, d=n-1, and let C_alpha be the closed cap of the unit sphere S^d centered at e, with geodesic radius 0<alpha<pi. Put h=1-cos(alpha), and supply a rational 0<h0<=h. Let mu_C be normalized angular area on the cap. For every complex polynomial f of ordinary degree at most T>=1, restricted to the sphere,

    max_C |f|^2 <= A(n,T,h0) E_muC |f|^2,
    A(n,T,h0)=8d (4096 T^2/h0)^d.                         (1)

The coefficient field and sizes are unrestricted. T=0 uses factor1. The full sphere can use its usual dimension factor; zero-area caps and a tangent point require direct handling. Whitening transfers(1) to an ellipsoid sphere and linear-reading cap with Gaussian-induced angular measure, not unqualified Euclidean surface area.

The logarithm of A is O(n(log(T+1)+log(1+1/h0))). For a powered polynomial of degree kT it remains O(n log(kT/h0)); the evaluation factor has no loss exponential in kT. A separate precision bound may be larger without changing(1).

## 2. One-dimensional input

Videnskii's trigonometric Markov inequality, stated in Erdelyi, Theorem2.11 (printed page7), gives

    ||g'||_[-omega,omega] <= 2T^2 cot(omega/2) ||g||_[-omega,omega]
       if 2T>sqrt(3 tan^2(omega/2)+1).                    (2)

The complex version follows by rotating the derivative's phase at the point being bounded and taking the real part. We use only 0<omega<=pi/32 and T>=1, so the condition always holds. Source checked directly: [Erdelyi, Basic Polynomial Inequalities on Intervals and Circular Arcs, Theorem2.11](https://people.tamu.edu/~terdelyi/papers-online/BPICA.pdf#page=7). The cap estimate below is an elementary consequence of this classical inequality, not a new Markov theorem.

## 3. A contained ball at a maximum point

Let M=max_C |f|, attained at x; M=0 is immediate. Set r=min(alpha/4,pi/8). There is a geodesic ball B(z,r) inside C with either z=x or d(x,z)=r. Put delta=d(e,x). If delta<r, take z=x, since delta+r<2r<=alpha. Otherwise move distance r from x toward e along the minimizing geodesic; d(e,z)=delta-r, and the triangle inequality gives B(z,r) subset C.

In the centered case every tangent direction stays in B(z,r) for length r. In the boundary case retain tangent unit directions v within angle pi/3 of the direction from x to z. For y(s)=cos(s)x+sin(s)v and 0<=s<=r/2,

    z dot y(s)>=cos(r)cos(s)+(sin(r)/2)sin(s)>=cos(r).

The last inequality follows from tan(s/2)<=tan(r)/2; s<=r/2 and tan(r/4)<=tan(r)/2 suffice. Thus these whole arcs stay in the cap.

Retained directions have fraction at least4^(-d) of S^(d-1). Indeed their area fraction is the ratio of the integrals of sin^(d-2)(theta) over [0,pi/3] and [0,pi]. The first is at least(pi/12)2^(-(d-2)/2), by restricting to [pi/4,pi/3]; the second is at most pi. For d>=3 the ratio exceeds4^(-d). In the centered case retain any such cone.

## 4. Positive-area neighborhood and integration

On each retained arc, g(s)=f(y(s)) is a complex trigonometric polynomial of degree at most T, bounded by M on [0,r/2]. Translate to [-omega,omega] with omega=r/4<=pi/32. By(2) and cot(r/8)<=8/r, |g'|<=16T^2 M/r. Set rho=r/(64T^2). On [0,rho], |f(y(s))-f(x)|<=M/4, hence |f(y(s))|>=M/2.

This cone has area at least4^(-d) area(S^(d-1)) times integral_0^rho sin^(d-1)(s) ds. Since rho<1 and sin(s)>=s/2, that integral is at least rho^d/(2^(d-1)d). The whole sphere has area at most pi area(S^(d-1)), and the cap has no more area than the sphere. Consequently the cone's relative cap measure is at least rho^d/(2d8^d), and

    M^2 <= 8d (512T^2/r)^d E_muC |f|^2.                 (3)

Finally 1-cos(alpha)<=alpha implies alpha/4>=h/4, while pi/8>=h/8 because h<2<pi. Thus r>=h/8>=h0/8. Substitution proves(1).

## 5. Cost and scope

The rational factor in(1), or an integer rounded upward from it, has polynomial bit length in n, log(T+1) and the written height of h0. Comparison with rational determinant scales is an exact bit operation. No sphere grid, exponential-dimensional cubature, or maximum computation is used. Dimension dependence is explicit.

This lemma supplies an evaluation bound once a legitimate positive cap reference Gram is supplied or acquired. It does not acquire that Gram, integer-valued coefficients, a successful support or a certificate margin. Cap-moment precision, the sphere-identity quotient, original minimum coverage and readable relations remain separate obligations. Geometric cap thickness does not give a strict certificate margin.

Review record: all four full private and final repository-copy reviews through (3), Sections1--5 PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniform capture claim is asserted.

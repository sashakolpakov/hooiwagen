# Proper actual-pair capture from one Gaussian carry seam

Alexander Kolpakov — Advent 2026

Analytical proof, 11 December 2026. This gives a positive-probability proper captured pair under the actual zero-offset law. The source family has an elementary shortest-word description; it is a control for the Fourier mechanism, not an unrestricted shortest-vector theorem.

## 1. A Gaussian coefficient with an explicit lower bound

Let m=2s be an even integer with m>=16, let F=m+i and q=m^2+1, and use the ordinary coefficient pairing on Q(i). The lattice V_0=F^(-1) Z[i] contains Z[i], with quotient of order q. Its centered representatives are

    x(b)=(a(b)+ib)/q,
    -h<=b<=h, h=(q-1)/2,
    a(b)=[-mb]_q,
    z(b)=(a(b)+mb)/q=round(mb/q).

There are no half-integer ties. The selfdual ideal W_0=(bar F/F)Z[i] contains gamma=bar F/F. Its class modulo Z[i] is one of the q possible parameters of the finite-abelian carry law. The physical phase at that parameter is exactly exp(-2 pi i <gamma,x(b)>); a change by V_0^* does not affect it.

Write h_0=1 in Gaussian coordinates. Since

    gamma=1-2/q-(2m/q)i,

the phase after removal of the integer character -h_0 is

    f(b)=exp(4 pi i z(b)/q).

For an integral Gaussian output character d=h_0-e, e=e_0+i e_1, its plus-sign Fourier amplitude is therefore

    psi(d)=q^(-1) sum_{b=-h}^h f(b) exp(-2 pi i k b/q),
    k=e_1-m e_0 (mod q).                              (1)

This is the finite actual amplitude, not a continuous approximation or a dephased law.

At d_0=h_0 the phases have arguments of absolute value at most 2 pi m/q. Thus Re psi(d_0)>=1/2 for m>=16, and

    p(d_0)>=1/4.                                     (2)

Now set e=s(1+i), d_1=h_0-s(1+i), and k=s(1-m). We prove

    |psi(d_1)|>=2m/q^2.                              (3)

Let omega=exp(2 pi i/q), and regard f as a function on the cyclic b interval. The internal changes of z from j-1 to j occur at

    b_j=jm-s       for -s+1<=j<=0,
    b_j=jm-s+1     for 1<=j<=s.

Indeed, these are the smallest integers greater than or equal to (j-1/2)q/m; the correction (j-1/2)/m lies strictly between consecutive integers in the indicated ranges. The internal jump in f is

    (omega^2-1) omega^(2(j-1)).

After multiplying by omega^(-k b_j), each of the two ranges is a geometric sum with ratio

    r=omega^(2-km)=-exp(pi i(5-m)/q).

For m>=16, |1-r|>=1. A finite geometric sum has absolute value at most 2/|1-r|, so the entire internal part of the Fourier sum of the cyclic difference f(b)-f(b-1) has absolute value at most

    4 |omega^2-1|/|1-r| <=16 pi/q.                   (4)

The remaining cyclic jump is at b=-h. Since z(-h)=-s and z(h)=s, its absolute value is

    |omega^(-2s)-omega^(2s)|=2 sin(2 pi m/q)>=8m/q.   (5)

Here 0<2 pi m/q<pi/2, and sin t>=2t/pi on that interval. Subtracting (4) from (5) shows that the absolute value of the complete Fourier sum of cyclic differences is at least 4m/q, because m>=16>4 pi.

Finite summation by parts gives

    (1-omega^(-k)) psi(d_1)
       =q^(-1) sum_b (f(b)-f(b-1)) omega^(-k b).

The factor on the left has absolute value at most two. This proves (3). In particular the probability of the named target output is at least 4m^2/q^4.

Choose the uniform carry parameter, followed by two conditionally independent Fourier samples. The event that the parameter has physical representative gamma, the first output is d_0, and the second is d_1 has probability at least

    q^(-1) (1/4) (4m^2/q^4)=m^2/q^5.                (6)

Their difference Delta=-s(1+i) yields the multiplier c=bar Delta=s(-1+i) modulo F. Since mi=1 modulo F,

    2c=m(i-1)=1+i (mod F).                           (7)

Thus this event produces exactly c=(1+i)/2 in Z[i]/FZ[i]. No coefficient or label of a shortest word entered the Fourier preparation.

## 2. A dyadic source with a nongenerating first

Let b>=8 and n>=b be powers of two. Put K=Q(zeta_(2n)), R=Z[zeta], theta=zeta^(n/b), E=Q(theta), and pi_b=1-theta. Take the original weighted unary source

    I=R,
    alpha=(pi_b bar pi_b)^(-1),
    q_I(x)=q_0(x/pi_b),
    q_0(y)=Tr(y bar y)/n.                            (8)

Its original shortest words are exactly pi_b zeta^j, 0<=j<2n, of squared norm one. To prove this, use the orthogonal decomposition R=sum_{t<n/b} zeta^t O_E. In O_E, pi_b^(-1)O_E/O_E has order two and is represented by (1+theta+...+theta^(b-1))/2. Every vector of its nonzero coset has all b coefficients half-integral and squared coefficient norm at least b/4>1. Therefore the first words of pi_b^(-1)O_E are exactly the coefficient roots. Orthogonal summation gives the assertion in K.

Use the same Gaussian F=m+i. Its ideal A=FR is coprime to bar A: a common prime would divide 2i, while NF is odd. Consequently the actual finite-abelian Fourier operation applies on

    V=F^(-1)R,
    V^*=bar F R,
    W=(bar F/F)R.

The protected preimage of the original first pi_b is x=pi_b/F. It is not a coefficient minimum of V; the original-cap formulation is used throughout.

The coefficient orthogonal decomposition

    R=sum_{j<n/2} zeta^j Z[i]

splits H=V/R and its character group into n/2 Gaussian factors. Choosing the CRT phase with a in Z[i] makes the actual conditional Fourier law exactly the tensor product of the Gaussian laws above. Uniform parameters on distinct factors are independent. Both conditionally sampled output labels also factor in this manner.

Consider the b/2 Gaussian factors at j=l n/b, 0<=l<b/2. Impose event (6) in each of these factors, leaving all other parameters and outputs unrestricted. Independence gives probability at least

    P_active=(m^2/q^5)^(b/2).                        (9)

By (7), the resulting multiplier's E-component is

    c_E=((1+i)/2) sum_{l<b/2} theta^(-l)
        =(-i theta/2) sum_{l<b}theta^l
        =-i theta pi_b^(-1) (mod F O_E).             (10)

Here conjugation reverses the packet indices: the sampled difference is -s(1+i) sum_l theta^l, whereas the multiplier is its conjugate. Thus the actual centered tag of x has E-component exactly -i theta/F. Its other E-packet components remain random. Division by x preserves the direct E-packet decomposition; the E-component of the resulting field ratio T=y/x is exactly -i theta/pi_b, which is not an algebraic integer. Hence T is not in R, independently of all the remaining components.

## 3. The actual paired cap and original properness

Set eta=2/m, U=n eta^2 and use the reviewed weighted cap

    B_v=65536 n^4 eta^2,
    rho=1/(65536 n^3),
    E_cap=2U.

Since alpha |F|^2>=q/4>=m^2/4 at every embedding, every original first divided by F satisfies q_0(x)<=U. The exact auxiliary lattice is

    L_c={(x,y) in V^2 : y-cx in R},
    q_rho(x,y)=q_0(x)+rho q_0(y).

Its squared determinant scale is sqrt(rho)/sqrt(q). Taking an even integer m>=4096 n^3 ensures

    E_cap=8n/m^2 < sqrt(rho)/sqrt(q).                 (11)

Thus the complete canonical prefix through E_cap is proper and has native rank at most one.

Conditional on the active event, every other E-packet still has its original independent Fourier parameters and outputs. Multiplication by x, coefficient centering, and the packet projections preserve these independent blocks. Apply the direct coordinate-tail proof of the weighted quantile to the coordinates outside the active E-packet. The same bound 16n ||x||_1/sqrt(B) applies, with no independence between those coordinates required. Since ||x||_1<=n eta, their tag norm exceeds B_v/2 with probability at most sqrt(2)/16<1/8. The fixed active tag has squared norm 1/q<B_v/2. Therefore, conditional on (9), the full actual tag satisfies q_0(y)<=B_v with probability at least 7/8.

On this event the actual pair lies in the canonical prefix, which is the graph K(1,T). Its exact original projection is

    C={z in V:Tz in V, (T-c)z in R}.

It contains x. It is proper because T is not in End_R(V)=R. Consequently FC is a proper original subideal of R containing pi_b, with its ORIGINAL alpha metric. The proof names pi_b only to verify the event and its probability; the actual sampler and canonical reader use the supplied source, F and sampled characters.

The ideal-law probability of this proper actual-pair capture is at least

    p_*=(7/8)(m^2/q^5)^(b/2).                        (12)

For fixed b and polynomial m this is inverse polynomial in n. For b=O(log n) and polynomial m it is exp(-O(log^2 n)). To retain this event in a bounded implementation, use total-variation and recognized-readout-failure budgets each at most p_*/8, not a fixed .01 error. The required accuracy has O(b log m) bits; quantum preparation and fixed-native-rank canonical amplification have the corresponding charged cost. Each implemented trial then retains probability at least 3p_*/4. Independent repetition O(p_*^(-1) log(1/epsilon)) gives a portfolio containing an actual proper retained candidate with the stated confidence, although the sampler does not recognize which candidate captured an unknown first. All false trials are processed at the same budget.

No claim is made that this input family requires the Fourier construction to solve its shortest-word problem; (8) already exhibits its first shell. Its purpose is to prove that a proper first-retaining pair can have the claimed probability under the actual law, with all word, parameter, state and readout costs paid. General source-dependent proper capture remains open.

Dependencies: [finite-abelian carries](FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md) for the exact law and paired module; [weighted quantiles](WEIGHTED_PAIRED_FOURIER_QUANTILES.md) for the direct difference tail, vector quantile and balanced prefix; the developed [canonical filtration](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and [finite circuits](../../manuscript/advent-2026-working/FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md). All new Gaussian amplitudes and the explicit source family are proved above without mathematical programs, experiments, tests or builds.

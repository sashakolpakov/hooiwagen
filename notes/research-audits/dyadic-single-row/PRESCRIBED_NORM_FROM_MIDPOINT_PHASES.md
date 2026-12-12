# Completing a prescribed Hermitian norm beyond two

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), with \(R=O_K\) and real subfield \(F\). Given any nonzero fractional ideal \(I\) and totally positive \(h\in F\), the task is to list all \(x\in I\) satisfying \(x\bar x=h\). Put \(D=(h)/(I\bar I)\), reject if it is nonintegral, and set \(t=(N_KD)^{1/n}\). For every fixed
\[
               c<2\,3^{4/27}=2.3535022941\ldots ,
\]
there is a bounded-error quantum algorithm listing every solution when \(t\le c\), in \(2^{O_c(\log^2(2n))}\operatorname{poly}(\beta)\) time for input bit length \(\beta\). The bound also applies if the remaining cofactor satisfies the cutoff after absorbing the forced primes below. The input supplies the Hermitian value. [Mixed Frobenius phase list](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) · [Earlier completion below two](../../DYADIC_NORM_COMPLETION.md) · [Earlier transition estimate](../../NORM_COMPLETION_TRANSITION.md)

## One midpoint for every solution

Factor \(D\). A prime fixed by conjugation must have even valuation in \(D\). Reject an odd valuation, and otherwise multiply \(I\) by the product of the fixed primes to their half valuations. Denote the resulting ideal by \(I_1\) and recompute \(D_1=(h)/(I_1\bar I_1)\). Every solution in \(I\) belongs to \(I_1\). The remaining prime pairs \(P_i,\bar P_i\) have common exponent \(e_i>0\) in \(D_1\). Write
\[
   W=\sum_i e_i\log NP_i,\qquad t_1=\exp(2W/n)\le t .
\]
Construct an unrestricted field root \(z\in K\) with \(z\bar z=h\), or certify that there is none. This uses the odd relative class number, reduced ideal powers and a prescribed-generator test. Its output and its intermediate arithmetic have polynomial bit length. [Field realization and bit costs](NAMED_PROFILE_FIELD_REALIZATION.md#field-feasibility-and-construction)

Define a conjugation-invariant integral ideal and a fractional phase center by
\[
      B=\prod_i(P_i\bar P_i)^{\lfloor e_i/2\rfloor},
      \qquad V=I_1 B/(z).
\]
For any solution \(x\), the cofactor \((x)/I_1\) allocates exponents \(a_i,e_i-a_i\) with \(0\le a_i\le e_i\). The element \(u=x/z\) has absolute square one. Write
\[
    H_V(u)=\sum_P |v_P(u)-v_P(V)|\log NP,
      \qquad R_V(u)=\exp(H_V(u)/n).
\]
Outside the named pairs the local differences vanish, including at any denominator prime of \(z\). At each pair, putting \(b_i=\lfloor e_i/2\rfloor\) gives
\[
        |a_i-b_i|+|e_i-a_i-b_i|\le e_i .
\]
The left side is convex on the interval \(0\le a_i\le e_i\) and equals \(e_i\) at both ends. Hence \(H_V(u)\le W\) and \(R_V(u)\le\sqrt{t_1}\). When some \(e_i\) is odd the center \(V\) can have \(V\bar V\ne R\). The phase-list theorem allows every fractional center.

Choose a fixed rational \(T\) with \(\sqrt c<T<\sqrt2\,3^{2/27}\). Run that theorem **once** on \(V,T\), multiply all returned phases by \(z\), and test the original ideal membership and absolute square. This proves completeness, handles an empty answer, and returns all root multiples by retaining or expanding them explicitly. Quantum integer factoring, verified finite-field factoring, and HNF arithmetic construct the midpoint and the rational root with polynomial overhead. The Gaussian case can also use the ordinary Gaussian integer factorization. With the earlier \(T<\sqrt2\) phase algorithm the same midpoint recovers each fixed cutoff \(c<2\). [Earlier arbitrary-center algorithm](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

For fixed chain length \(s\), the same single midpoint works through every fixed cofactor cutoff \(c<2\,3^{(8/27)(1-1/s)}\), since only \(\sqrt c\) is required in the phase call. Allowing the constant \(s\) to depend on the fixed cutoff gives every \(c<2\,3^{8/27}\). [Phase bound for a fixed chain](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md#a-fixed-chain-raises-the-phase-radius)

## At most four root orbits near two

For two solutions \(x,y\) in different root-of-unity orbits the quotient \(x/y\) is a nonroot phase. The norm of its denominator is the product of \((NP_i)^{|a_i(x)-a_i(y)|}\). The dyadic phase gap \(R_R(x/y)>b_0=153/100\) therefore gives a weighted distance greater than \((n/2)\log b_0\). Represent an exponent \(a_i\) by the \(e_i\) indicators \(1_{a_i\ge j}\), each of weight \(\log NP_i\). Among \(s\ge2\) different orbits each indicator separates at most \(\lfloor s^2/4\rfloor\) unordered pairs. Summing their distances gives
\[
       {s\choose2}\log b_0
           < \lfloor s^2/4\rfloor\log t_1 .
\]
In particular \(s\le4\) for \(t_1\le b_0^{5/3}=2.0315104\ldots\), by applying the inequality to any five orbits. For each fixed \(c<b_0^2=2.3409\) it gives a constant bound throughout \(t_1\le c\). This counts actual representations for all prime multiplicities. The midpoint algorithm supplies their acquisition. [Explicit phase separation](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md#an-explicit-separation-constant-above-153) · [Earlier allocation-distance argument for squarefree orientations](../../RANDOM_HALF_RATE_MINIMUM.md#probability-carried-by-one-class)

## Using a rational or occupied point

There is a second bound when a rational field root \(z\) is already known. Write \(A_0=(z)/I_1\), \(M=N\operatorname{den}(A_0)\), and \(E=\bar A_0/A_0\). Adjoin all other conjugate pairs in the support of \(A_0\) to the list with \(e_i=0\). At pair \(i\) let \(b_i=v_{P_i}(A_0)\), so the other exponent is \(e_i-b_i\). For \(0\le a\le e\) and arbitrary integral \(b\),
\[
 |a-b|+|a+b-e|\le e+2\operatorname{dist}(b,[0,e]).
\]
The overshoot on the right is counted once in \(\log M\) with weight \(\log NP_i\). Thus every solution satisfies
\[
          R_R(x/z)\,R_E(x/z)\le t_1 M^{4/n}.
\]
Test the root multiples of \(z\) directly. Every other \(x/z\) has \(R_R(x/z)>b_0\), so one phase-list call on \(E\) suffices whenever \(t_1M^{4/n}/b_0\le T\) for a fixed admissible \(T\). In particular, for a supplied occupied point \(M=1\). Even the original phase list then recovers every other orbit for each fixed \(t_1<b_0\sqrt2=2.1637\ldots\). With the mixed phase list, the unconditional midpoint cutoff above is larger. These tests solve a named norm equation. Locating a value attained by a shortest word remains a separate step.

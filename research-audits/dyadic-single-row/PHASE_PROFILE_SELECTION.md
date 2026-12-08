# Exact optimization on a Hermitian profile with generated phases

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\), \(F=K^+\), and \(R=\mathbb Z[\zeta_{2n}]\). A marked lattice \(L\) supplies its rational Gram matrix and the integral action of \(\zeta_{2n}\). Given a nonzero word \(v\), a totally positive \(k\in F\), and nonzero \(\beta_1,\ldots,\beta_s\in K\), the algorithm returns a word of least energy in
\[
 \{dv\in L:\ d\in F^\times\prod_j\beta_j^{\mathbb Z},
 \quad h_v d\bar d\in\mathbb Q_{>0}k\},
\]
or certifies emptiness. Here \(q(dv)=\operatorname{av}_K(h_v d\bar d)\), where \(\operatorname{av}_K=\operatorname{Tr}_{K/\mathbb Q}/n\). Including \(\zeta_{2n}\) among the generators permits all rotations. Higher marked rank is allowed on the specified line \(Kv\). Compute \(I=\{d:dv\in L\}\) by integer linear algebra on the orbit matrix of \(v\). The pairings of \(v\) with its rotations determine \(h_v\).

Construct a bipartite graph on generators and odd **rational** primes. Join \(j\) to \(p\) if \(\beta_j/\bar\beta_j\) has nonzero valuation at some prime above \(p\). Write \(u\) for the largest number of generators in a component, or zero for the empty list. The cost is \(2^{O((u+1)^3)}\operatorname{poly}(S)\) for total written size \(S\), including expected polynomial-time quantum integer factorization and verified randomized finite-field factorization. Given the local factorizations the algorithm is classical deterministic. The bound permits arbitrarily many separate components, and \(u=O((\log n)^{2/3})\) fits the strict \(2^{O(\log^2 n)}\operatorname{poly}(S)\) budget.

One can replace \(u\) by the largest rational rank of a component's valuation matrix \(V\). After the parity substitution \(a=a_0+Qz\), compute a column-lattice basis \(C\) of \(VQ\) with integer preimages. Optimize in the coordinates \(b\) of \(Va=Va_0+Cb\). The number of integer variables is now \(\operatorname{rank}V\) since \(Q\) has full rank. The bounds on \(Va\) below bound the bit length of \(b\) via a nonsingular minor of \(C\). The stored preimages reconstruct an admissible \(a\), including in rank zero. [Independent proof and parameter audit](PHASE_PROFILE_SELECTION_AUDIT.md)

## Valuation conditions

Put \(W=k/h_v\), \(\delta_j=\beta_j/\bar\beta_j\), \(V_{Pj}=v_P(\delta_j)\), \(c_P=v_P(I)\), and \(H_P=2c_P-v_P(W)\). The prime valuations have value group \(\mathbb Z\). For integer vector \(a\), set \(\Gamma(a)=\prod_j\delta_j^{a_j}\). A candidate has \(d/\bar d=\Gamma(a)\), \(d\bar d=rW\), and energy \(r\operatorname{av}_K(k)\) with \(r\in\mathbb Q_{>0}\). Writing \(z_p=v_p(r)\), membership \(d\in I\) requires \(e_Pz_p\ge H_P-V_Pa\) for every \(P\mid p\). This follows from \(d^2=rW\Gamma(a)\).

A field candidate exists exactly when \(rW/\prod_j(\beta_j\bar\beta_j)^{a_j}\) is a square in \(F\). This element is totally positive. In the real dyadic field every totally positive element with even prime valuations is a square. Indeed, its square-root ideal is principal by the odd class number, and the remaining totally positive unit is a square. [Weber results and source references](PROFILE_RATIO_DENOMINATOR_AUDIT.md)

At odd \(p\) both extensions are unramified. The valuation of \(\beta_j\bar\beta_j\) modulo two equals \(V_{Pj}\) modulo two. Consequently all \(v_P(W)+V_Pa\) for \(P\mid p\) must have the same parity. If they do, the smallest exponent satisfying membership,
\[
                       z_p=\max_{P\mid p}(H_P-V_Pa),
\]
already has that parity. Include all prime ideals above each rational prime in the supports of \(I,W,\beta_j\) or their conjugates. The optimal exponent is zero outside this set and 2.

Let \(\pi,\lambda\) be the dyadic primes of \(K,F\). Since \(V_{\pi j}=0\), the conditions at 2 are
\[
 z_2\ge\lceil H_\pi/n\rceil,\qquad
 (n/2)z_2+v_\lambda(W)-\sum_j a_j v_\pi(\beta_j)=0\pmod2 .
\]
For \(n\ge4\) take the lower endpoint for \(z_2\). In degree two try the lower endpoint and its successor. All links between the odd-prime components are now accounted for by a single parity bit.

## Exact minimization

In each dyadic branch solve the parity equations over \(\mathbb F_2\). An inconsistent branch is empty. Otherwise a binary solution used as an integer exponent vector gives a feasible rational scale \(r_*\) of polynomial bit length by the displayed maxima. This supplies an upper bound even when no cap was specified. For odd \(p\) set \(b_p=\max_{P\mid p}\lceil(H_P+H_{\bar P})/2\rceil\). Antisymmetry gives \(z_p\ge b_p\), also at conjugation-fixed primes. Put \(r_0=2^{z_2}\prod_{p\ {\rm odd}}p^{b_p}\) and \(D=\lceil\log_2(r_*/r_0)\rceil\). Any global improvement has \(0\le z_p-b_p\le D\). Both \(D\) and the numerical valuation bounds are polynomial in \(S\).

In each component try its two possible contributions to the dyadic parity. Its admissible exponent vectors form an empty set or a coset of a full-rank integer lattice, computable by elimination modulo two and an integer basis. Substitute the coset into a mixed integer linear program. Only the component's exponent coordinates are integral variables. Use continuous variables \(0\le t_p\le D\), impose \(b_p+t_p\ge H_P-V_Pa\), and minimize \(\sum_p t_p\log p\). For integral \(a\) the least feasible \(t_p\) are integers. A prime with no incident generator supplies a fixed cost or a parity inconsistency.

For a rational objective use positive approximations to the logs. Throughout the entire box \(\prod p^{t_p}\) at the integer minima is at most \(2^M\), with \(M=D\sum_p\lceil\log_2p\rceil\). Distinct products have logarithms separated by at least \(2^{-M-1}\). Errors below \(2^{-M-4}/(1+D\,\#\{p\})\) in each log preserve the ordering. This precision is polynomial in \(S\). The constraints at \(P,\bar P\) bound \(|V_Pa|\) numerically by a polynomial in \(S\). A polynomial-bit representative \(a\) for each attainable image \(y=Va\) and exponent parity exists by Hermite normal form applied to \(2Vb=y-V\epsilon\), \(a=\epsilon+2b\), \(\epsilon\in\{0,1\}^s\). Determinant bounds uniform in \(y,\epsilon\) therefore permit a common binary box on \(a\). This argument requires no enumeration of the parities.

Fixed-integer-dimension optimization gives the stated cost per component. A two-state dynamic program combines its actual rational costs and stores attaining exponents. The box includes the global optimum and a feasible reference, so excluding local choices beyond the box preserves the result. Select the smallest final \(r\) across dyadic branches. [Lenstra, Section 5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) · [Fixed-parameter mixed integer optimization, Theorem 1](https://link.springer.com/article/10.1007/s10288-026-00628-z)

## Recovering the word

Set \(y_P=V_Pa\) and \(A=\prod_{p\ {\rm odd}}p^{\max(0,\max_{P\mid p}(-y_P))}\). Then \(A\Gamma(a)\) is integral and \(\log A\) is polynomial. Each conjugate of \(\Gamma(a)\) has absolute value one. Inverse Fourier transformation on the primitive \(2n\)-th roots bounds every power-basis coefficient by one. Each \(\delta_j\) and its inverse is integral at 2, so their reduced power-basis denominators are odd. Compute \(\Gamma(a)\) by binary powering modulo \(2^bR\) for \(2^b>2A\), multiply by \(A\), and center coefficientwise. This recovers \(A\Gamma(a)\) exactly. The time depends polynomially on the bit lengths of the exponents.

Factor \(T^2-rW\Gamma(a)\) over \(K\). The square test in \(F\) proves there is a root \(d\). Positivity gives \(d\bar d=rW\) at every embedding and hence \(d/\bar d=\Gamma(a)\). Therefore \(d/\prod_j\beta_j^{a_j}\in F^\times\). Check membership, profile and cost of the returned word \(dv\) in the original coordinates. [A. K. Lenstra, polynomial factorization over algebraic number fields](https://ir.cwi.nl/pub/2541)

## Dependence on the chosen phases

In degree eight the real-square computation found a complete orbit at grade 25 from seed \(3+4i\) and guide 1. The same lattice has squared minimum 1. In the preparation chart the returned words are rotations of \(w=U(3+4i)\) with \(U\) the real unit defining the metric. Since \(3+4i=(2+i)^2\), the unitary multiplier \((2-i)/(2+i)\) takes \(w\) to \(5U\), which is divisible by 5 in the lattice. This puts an actual minimum in the enlarged search. Even with the correct profile already supplied, the choice of phases changes the result. On a general input the proof optimizes the specified set. An unrestricted algorithm still has to select a profile and phases containing a minimum, as well as a suitable line in higher rank. [Real-square calculation and six exact checks](real-square-profile-ray/README.md) · [Earlier unrestricted-phase search on a named ray](GLOBAL_PROFILE_RAY_SEARCH.md)

Three further results isolate different costs. A named profile has a polynomial-time field-realization test after factoring, while its first integral scale can exceed the locally predicted scale by a factor of 31. Balancing the prime factors of an incumbent independently can miss a joint improvement even over the single rational prime 193. Removing the supplied profile altogether gives a bound of \(\lfloor\pi n\rfloor\) exact real-ideal SVP queries for the Gaussian phase sector at the global cutoff; a different reference can be required for that sector to contain a minimum. [Field and lattice realization](NAMED_PROFILE_FIELD_REALIZATION.md) · [Joint prime factors](LOCAL_PHASE_BALANCING.md) · [Gaussian phase count](GAUSSIAN_PHASE_MEDIAN_DESCENT.md) · [Small CM fields and the reference requirement](SMALL_PHASE_FIELD_LIST.md)

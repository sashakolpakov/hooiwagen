# A finite two-reflection proposal from a known lattice point

The actual trial is a unitary walk followed by ordinary measurement and
exact energy verification. It has no inverse postselection or unknown
state source. A fixed distribution of walk lengths provably dominates
the earlier weak-inverse proposal. The missing theorem is a uniform
lower bound on verified energy improvement for the actual chart rules.
These are mathematical arguments, not Lean formalizations.

## 1. Fixed module and finite labels

For power-of-two ring degree \(n\ge2\), after the primitive cutoff, keep
\[
 C=\delta+K_0,\qquad M=K_0+\mathbb Z\delta,
 \qquad \lambda_1(K_0)^2>B,\qquad B\in\mathbb Z_{\ge1}.
\]
The quarter-turn argument gives \(\lambda_1(M)^2>B/2\), on both YES
and NO promised inputs. Every nonzero \(x\in M\) with \(q(x)\le B\)
lies in \(C\). Intermediate anchors can therefore lie in either coset
of \(M/K_0\). We do not identify \(K_0\) with \((1-J)M\).
Degree \(n=1\) is the fixed-dimensional base case at fixed ring rank.

Use an actual integer basis of \(M\), integral positive Gram matrix
\(G\), and \(X=(\mathbb Z/N\mathbb Z)^D\), with \(N\) a power of two.
For centered representatives \(r(z)\), put
\[
 Q(z)=r(z)^TG r(z),\qquad Q(0)=0.
\]
Every measured representative is an actual point of \(M\). An explicit
guard containing all points of energy at most \(E_c\) without wrapping is
\[
 N>2\max_i\sqrt{E_c(G^{-1})_{ii}}.                 \tag{1}
\]
No scalar invariance of high-energy centered representatives is needed.

Let \(F\) be the finite Fourier transform. For a real factor
\(C_G^*C_G=G\), define the partial isometry
\[
 R|z\rangle=|z\rangle\otimes
       \frac{C_G r(z)}{\sqrt{Q(z)}}\quad(z\ne0),
 \qquad R|0\rangle=0.                            \tag{2}
\]
Thus \(R^*R=I-P_0\). Exact rational LDL factorization supplies the
coordinate probabilities and signs, without a rational square root of
\(G\). Controlled rotations use polynomially many precision bits.
Extend this preparation to a unitary \(E_R\) controlled by the physical
label, with a separate validity channel for the zero label.

## 2. Actual bounded chart rules

Evaluate each dual symbol at the frequency \(\xi/N\). Two choices are:

- The two-Babai orbit-MIN \(T_{\min}\) of
  [the oscillator construction](CHARACTER_OSCILLATOR.md).
- The orbit-average of the short dual basis \(\mathcal C\):
  \[
  T_{\rm av}(\xi)=\frac1{2n}\sum_{a<2n}
       \|\xi-\operatorname{Babai}_{J^a\mathcal C}(\xi)\|^2.
  \]

Both obey \(0\le BT\le L\), for an explicit common polynomial bound
\(L\) in \(D\); a tighter certified cap may be used. MIN preserves
convex sublevel geometry. The average has explicit Fourier coefficients.
Their descent estimates must not be interchanged. Choosing uniformly
between the two rules costs a factor two when only one has a hit bound.

Set
\[
 U=BT/L\in[0,1],\qquad
 C_U=R^*\bigl(F^*\operatorname{diag}(U)F\otimes I\bigr)R.
                                                        \tag{3}
\]
Rational nearest-plane arithmetic computes \(U\), with no theta value.
Clip to \([0,1]\) for an off-promise circuit. Then \(0\le C_U\le I\)
and \(C_U|0\rangle=0\).

## 3. Two reflections, with every outcome retained for verification

Let \(\Pi\) be the input subspace with all work ancillas zero. Construct
\(A=\operatorname{Rot}_U(F\otimes I)E_R\), where the flag rotation has
success **probability** \(U\), hence amplitude \(\sqrt U\). Its good
projector \(\Pi_{\rm good}\) checks the flag and the nonzero validity
channel, retaining the entire derivative register. Then
\[
 P=A^*\Pi_{\rm good}A,\qquad
 \Pi P\Pi=C_U\quad\text{on the input space}.             \tag{4}
\]
Both \(P\) and \(\Pi\) are orthogonal projectors. Define
\[
 \mathcal W=(2\Pi-I)(2P-I),\qquad
 \Pi\mathcal W^k\Pi=T_k(2C_U-I).                         \tag{5}
\]
The identity follows on each two-projection plane and includes eigenvalues
zero and one. Both reflections are explicit unitary conjugates of flag
reflections. There is no projection between walk steps.
Different label-controlled unitary completions of the same preparation
give identical physical outcome laws: their ratio fixes \(\Pi\)
pointwise and commutes with every physical-label projector, conjugating
one walk to the other.

For a stored nonzero anchor \(a\), \(E=q(a)>B\), a trial is:

1. Choose a chart rule and a positive integer \(k\) from the law below.
2. Prepare \(|a,0\rangle\), and apply \(\mathcal W^k\).
3. Measure the physical label, ignoring all work ancillas. Compute its
   actual integral representative and energy. Retain only a verified
   nonzero contraction.

Zero and unhelpful points are rejected. Reprepare the known anchor after
each rejection. No successful ancilla flag or energy filter is required.

For the specified controlled-label dilation the one-step law is explicit.
Write \(H_U=\sqrt{U(1-U)}\), with Fourier coefficients normalized by
\(1/|X|\). For \(a\ne0\), \(b\ne a\),
\[
 \Pr[b\mid a,k=1]
       =4\bigl(|\widehat U(b-a)|^2+
                    |\widehat H_U(b-a)|^2\bigr).        \tag{5a}
\]
Indeed the reflected flag components are \(2U-1\) and \(2H_U\).
After the inverse Fourier transform, the controlled inverse derivative
preparation preserves each physical-label norm. The final signal
reflection also preserves it. Thus the gradient inner-product factor
in the compressed block disappears when all outcomes are measured.
This formula includes zero before its rejection; higher walk powers
retain the derivative geometry.

## 4. A fixed length distribution dominates the inverse family

For comparison only, let \(F_Q=\sqrt{B/2}\,Q^{-1/2}\), zero at zero,
and put
\[
 Z_k=\tfrac12F_QT_k(2C_U-I)F_Q,\qquad
 G_t=\tfrac12F_Q(I-tC_U)^{-1}F_Q\quad(0\le t\le1/4).
                                                        \tag{6}
\]
These are contractions on promised inputs. Let \(P_a\) project onto
the desired physical energy contraction, so \(P_a|a\rangle=0\).
Write \(p_Z(k)=\|P_aZ_k|a\rangle\|^2\) and
\(p_{\rm inv}(t)=\|P_aG_t|a\rangle\|^2\).

The raw measured walk is stronger than the compressed comparison block.
Indeed \(F_Q|a\rangle=f_a|a\rangle\), with \(f_a^2=B/(2E)\), and
the physical target projector commutes with \(F_Q\) and \(\Pi\). Hence
\[
 p_Z(k)\le\tfrac14 f_a^2\,
       \|(P_a\otimes I)\mathcal W^k|a,0\rangle\|^2.
                                                        \tag{7}
\]
This uses the orthogonal decomposition into the final signal subspace
and its complement. Discarding those complement outcomes is unnecessary.

Sample
\[
 r_k=\frac4{k(k+1)(k+2)},\qquad k\ge1.
                                                        \tag{8}
\]
It sums to one, has mean two, and has tail
\(\Pr[k>K]=2/[(K+1)(K+2)]\). Keep the original probabilities through
\(K\), aborting larger draws before preparing the quantum registers.
The exact capped raw hit probability satisfies, for every \(t\le1/4\),
\[
 \boxed{p_{\rm raw,K}\ge6p_{\rm inv}(t)-4^{-K}/6.}        \tag{9}
\]

**Proof.** Put \(\sigma=\sqrt{1-t}\) and
\(\rho=(1-\sigma)/(1+\sigma)\). The Chebyshev resolvent expansion gives
\[
 P_aG_t|a\rangle=\sum_{k\ge1}a_kP_aZ_k|a\rangle,
 \qquad a_k=2\rho^k/\sigma\le4^{-k}.
\]
The constant term vanishes. The bound follows from
\(\sigma\ge5/6\), \(\rho\le1/11\). Weighted Cauchy--Schwarz yields
\[
 p_{\rm inv}(t)\le\tfrac13\sum_{k\ge1}4^{-k}p_Z(k).
\]
Now \(r_k\ge2\,4^{-k}\), and \(p_Z(k)\le1/4\). Split at \(K\)
and apply (7). The omitted comparison sum is at most \(4^{-K}/36\),
which proves (9). Its exponential remainder is not the walk-law tail.

The capped expected number of executed steps is
\[
 \sum_{k\le K}kr_k=2-4/(K+2)\le2;                       \tag{10}
\]
the worst case is \(K\). A bounded sampler uses a uniform \(b\)-bit
number and the rational CDF
\(\Pr[k\ge j]=2/[j(j+1)]\), with total-variation error at most
\((K+1)2^{-b}\). Integer comparisons and a square root suffice.

Compile each complete walk step to operator error \(\delta\).
Telescoping unitary errors and (10) change the averaged target probability
by at most \(4\delta\). Therefore the implemented law obeys
\[
 p_{\rm implemented}\ge6p_{\rm inv}(t)-4^{-K}/6
                    -4\delta-(K+1)2^{-b}.              \tag{11}
\]
This concerns the complete walk unitary, not merely an approximate top
block for \(C_U\). No maximum-energy factor occurs. The required gate
precision is logarithmic in the reciprocal desired hit bound.

More generally the pool loses only a polynomial factor against any
bounded degree-\(K\) polynomial filter of \(C_U\). If
\(\|f\|_{[0,1]}\le1\), Chebyshev Parseval gives
\(\sum_{k\ge1}|a_k|^2\le2\). Cauchy--Schwarz with the weights (8) gives
\[
 p_{\rm raw,K}\ge
 \frac{2}{K(K+1)(K+2)}
 \bigl\|P_a\tfrac12F_Qf(C_U)F_Q|a\rangle\bigr\|^2.
                                                        \tag{12}
\]
Thus a useful bounded spectral filter need not itself be synthesized or
selected. A proof of its improvement mass would already imply a bound
for this explicit pool.

## 5. A certified nonfree transition beyond the nearest-plane failure

The existing [nonfree degree-32 example](experiments/profile_cover_counterexample.md)
has primitive minimum \(19\) and kernel minimum at least \(20\).
All 64 recorded deterministic kernel-LLL nearest-plane supports miss that
minimum, with energy at least \(23\).

The [new replay](../code/experiments/profile19_green_coupling.py) uses a stored
energy-23 anchor, the actual module \(M=L\), and a cached exact short
dual basis. It rechecks unimodularity, Gram--Schmidt and LLL conditions;
it does not repeat LLL. Exact zero classification and 512-bit Arb
intervals certify a nonzero coefficient to an energy-19 point for the
actual orbit-average symbol, with cap \(L=24\).

A constructive quadrature bound transfers it to the finite grid
\(\log_2N=13938\), without grid enumeration. In the normalization (6),
the direct block \(\tfrac12F_QC_UF_Q\) hits that point with probability
strictly greater than
\[
 \frac{42192857281}{9216000000000000000000}.
                                                        \tag{13}
\]
At walk length one, \(T_1(2C_U-I)=2C_U-I\), so the compressed
comparison probability is four times this bound; the raw measured walk
is stronger by (7). The length and chart probabilities are separate
explicit factors. The [certificate](../code/experiments/profile19_green_coupling.json)
also bounds finite gate error. This is one proved positive nonfree
transition, not a uniform drift theorem or a practical runtime claim.
The supplied shortest witness is used to verify the transition, not as
an input oracle for the proposed trial.

## 6. The remaining theorem and the total budget

Preprocessing supplies \(a_0\ne0\) with
\(E_0\le256D^6B\). First test all already known module points, including
the input and computed basis vectors. Initialize with the best available
nonzero point and keep only verified improvements. Thus an example whose
known basis already contains an answer is solved before the walk; such
an example cannot test the residual hitting theorem. Points from the
original larger module must pass exact \(M\)-membership before becoming
anchors; a returned primitive answer also passes the original \(C\)-test.
For an integer
\(\kappa\ge2\), take the exact diagonal target
\[
 P_a=1_{\{z\ne0:\ Q(z)\le B\ \text{or}\
 Q(z)-B\le(1-1/\kappa)(q(a)-B)\}}.
\]
The structural obligation is now the explicit finite inequality
\[
 \boxed{\sum_{k=1}^{K}\frac4{k(k+1)(k+2)}
 \|(P_a\otimes I)\mathcal W_U^k|a,0\rangle\|^2
 \ge p_0.}                                           \tag{14}
\]
It must hold uniformly over the adaptive stored anchors on every
promised YES input, for a specified chart-selection or update rule.
Needed bounds are \(\kappa=\operatorname{poly}(D)\),
\(K\le\exp[\operatorname{polylog}S]\), and
\(p_0\ge\exp[-\operatorname{polylog}S]\). One sufficient route is
inverse-quasipolynomial target mass in a Chebyshev degree at most \(K\).
Small degree alone, a nonzero Fourier edge, or bounded inverse condition
number does not supply the quantitative mass.

With these bounds, the
[additive retry proof](TOTAL_COOLING_BOUND.md#6-a-verified-descent-alternative-retries-add-instead-of-multiplying)
gives at most \(\kappa(\operatorname{bitlength}(E_0)+1)\) accepted
stages. Cap trials per stage at a computable upper bound for
\(p_0^{-1}\log(T/\varepsilon)\). All work, including failed trials,
has quasipolynomial worst-case cost. Zero, energy and final original-coset
checks are exact. Numerical errors can consume a fixed fraction of
\(p_0\), using (11). NO and unpromised inputs use the same finite caps.

For the sharper \(n^{O(\log^*n)}\operatorname{poly}(S)\) target, the
actual hit/cost bounds and preprocessing must also attain that scale.
The present preprocessing is only quasipolynomial.

No theorem proving (14) for general invariant metrics is known here.
Fixed ring rank does not automatically bound the dimension of the
Fourier-label Krylov space. The quantum operation, all its outcomes and
the total retry ledger are concrete; the uniform improvement theorem
remains the critical gap.

The arithmetic base case is already nontrivial at ring rank one. Write
\(M=I\) for a fractional ideal of \(K=\mathbb Q(\zeta_{2n})\), with
\[
 q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x),
 \qquad \alpha\in K^+\text{ totally positive},
\]
absorbing the chosen trace normalization into \(\alpha\). Require the
given integral Gram matrix, not a free ideal or a special metric.
Every nonzero \(v\) spans \(Kv=K\); every saturated nonzero
\(R\)-submodule of \(I\) is therefore \(I\). Since the exact canonical
filtration is scalar-stable, its rank-one list is just \(0<I\), and
\(\eta_{\rm det}(I)=\operatorname{nd}(I)\). The determinant cutoff
can retain or discard this entire module but cannot simplify its interior.
Likewise the independent root rotations of \(v\) prove only
\(\operatorname{nd}(I)^2\le q(v)\), not that \(v\) is minimum.
Consequently a slope/rank induction must include a new exact ideal-lattice
argument at this base case. None of the Fourier access or probability
comparison lemmas above supplies it.
The [polarization decoder](POLARIZATION_DECODING.md) now supplies an exact
quasipolynomial procedure at every fixed rank under a computable content-slack
bound. Removing that bound, or proving the walk's alternative hitting
theorem, remains necessary for the full objective.

## Appendix: the inverse comparison has a proved heralding bound

For \(S_t=Q^{1/2}(I-tC_U)Q^{1/2}\),
\[
 G_t=(B/4)S_t^+,\qquad \tfrac34Q\preceq S_t\preceq Q
 \quad\text{off zero}.
\]
The inverse, rather than its square root, is used. Its half-inverse has
the explicit series \(\tfrac12\sum_{j\ge0}t^jC_U^j\), whose
coefficient sum is at most \(2/3\). Thus it also has a constructive
logarithmic-precision block encoding.

For \(u=S_t^+|a\rangle\), inverse monotonicity gives \(\|u\|\ge1/E\).
Moreover \(\tfrac34\langle u,Qu\rangle\le\langle u,a\rangle\le\|u\|\).
Consequently its ideal heralding probability is at least
\(B^2/(16E^2)\), with conditional mean energy at most \(4E/3\).
Neither estimate implies energy decrease. The raw walk comparison (9)
retains every possible descent guarantee for this inverse family while
removing its postselection and parameter search.

# Reading physical partners across many child keys

At a written tower cut let \(P_L,P_R\) be the two input laws on physical records. A compatible donor \(u\) and receiver \(v\) share the key \(a(u)=b(v)\). Let \(\Gamma\) be a law on legal pairs of interest, possibly allocations of many different first-shell words, with
\[
                  P_L\ge\beta_L\Gamma_L,\qquad P_R\ge\beta_R\Gamma_R .
\]
The algorithm uses neither this coupling nor an individual parent. All recombined words are checked on the original prime, physical grade and cut constraints.

## One receiver sample for all future queries

Encode a receiver by \(w(v)\in\mathbb F_2^b\), with a physical decoding and a validity test. Write \(m_d(w)\) for the \(M\) squarefree monomials through degree \(d\), including \(1\). Select a computable vector \(\phi(s)\in\mathbb F_2^a\) of key features including \(1\). Its entries can inspect all bits of the original prime key. They are evaluated on individual sampled records.

From independent receiver examples form the binary span \(T\) of \(Z(v)=\phi(b(v))\otimes m_d(w(v))\). Let \(T_{\rm pop}\) be the corresponding span on the entire receiver support. For either span \(A\) compute by linear algebra
\[
                V_s(A)=\{z\in\mathbb F_2^M:\phi(s)\otimes z\in A\}.
\]
The orthogonal rows of \(A\) give polynomial equations on the unknown receiver bits whose coefficients vary with \(s\). The same stored system serves every donor.

After \(O((aM+\log(1/\delta))/\epsilon)\) receiver examples, \(P_R[Z(v)\notin T]\le\epsilon\) with probability at least \(1-\delta\). While the unrepresented mass exceeds \(\epsilon\), each independent draw increases the rank with probability at least \(\epsilon\). This mass only decreases, and the rank grows at most \(aM\) times. A binomial lower-tail bound gives the assertion.

## A complete Boolean fiber in polynomial time

At an input key \(s\), put \(l=\dim V_s(T)\). If \(l\le 2^{d+1}-2\), list every \(w\) with \(m_d(w)\in V_s(T)\) by a binary prefix tree. At each prefix retain the branch only if some element of \(V_s(T)\) has its coordinates on all monomials of the pinned bits equal to their literal products, including the constant entry \(1\).

Every collection of at most \(2^{d+1}-1\) distinct degree-\(d\) Boolean evaluation vectors is linearly independent over \(\mathbb F_2\). Indeed any nonempty dependence gives a subset summing to zero. For \(d=0\) this subset has even size. For \(d>0\) split it on a varying coordinate \(x_i\). Multiplying each degree-\((d-1)\) monomial in the other bits by \(x_i\), or by \(1+x_i\), shows each nonempty part is itself a dependence at degree \(d-1\) after dropping the split coordinate. Thus both parts have size at least \(2^d\). A singleton cannot be dependent because of the constant monomial.

At any depth the evaluations of all surviving prefixes belong to the projection of \(V_s(T)\) onto the pinned monomials, of dimension at most \(l\). Consequently \(l+1\) prefixes cannot survive. The search tests at most \(O(b(1+l))\) branches, each by linear algebra, and verifies the proposed physical records at the leaves. For a desired threshold \(K\), \(d=\lceil\log_2(K+1)\rceil\) includes \(l\le K\) at cost \(b^{O(1+\log(K+1))}\) monomials. A bound on the actual fiber size alone does not establish this condition on the learned equations.

## Collective success

For a threshold \(L\le 2^{d+1}-2\) let
\[
                 q=\Gamma[\dim V_{a(u)}(T_{\rm pop})\le L].
\]
Use training error \(\epsilon\le\beta_R q/2\). Draw donors and run the decoder when the measured width at their key is at most \(L\). On the high-probability training event, one donor exposes a pair of interest with probability at least \(\beta_L q/2\). Indeed at most \(\epsilon/\beta_R\) of the hidden pairs have a receiver outside \(T\). Since \(T\subseteq T_{\rm pop}\), at least \(q/2\) retain their receiver in a searched fiber. The corresponding donors have total \(P_L\)-mass at least \(\beta_Lq/2\). Check all candidates at the donor and retain the cheapest verified result, or require the specified grade. The conclusion needs no individual parent mass. Lower-grade emptiness is a separate decision.

An observable alternative uses the donor frequency \(\lambda=P_L[\dim V_{a(u)}(T)>L]\), which can be estimated on held-out examples. The hidden mass lost to those systems is at most \(\lambda/\beta_L\). All future receiver work on a donor key consists of specializing the stored equations, decoding the resulting list and verifying it.

The cost is quasipolynomial for polynomial \(a,b\), polylogarithmic \(d\), and inverse-quasipolynomial \(\beta_L,\beta_R,q\), assuming the samplers, features and physical checks have quasipolynomial cost. In particular the premium for an unknown key-dependent inverse is training on ordinary receiver draws. Sampling a second receiver at an already observed key is unnecessary.

**Combining different reports.** Enlarging the proposed key-feature bank cannot enlarge its population fiber, since projecting the enlarged tensor onto the old features recovers the old tensor. Different keys can benefit from different relations. One may also train separate systems for reports \(s_j\) and possibly different physical subsets \(S_j\). At a donor, specialize each system on its supplied report and interpret its polynomial equations in the common unknown receiver bits. Multiply any such equation by every squarefree monomial whose Boolean reduction stays within the written degree budget (using the unreduced total-degree bound suffices). Take the joint linear kernel on the global monomial coordinates and run the same prefix search. All these multiples vanish on a valid common receiver. The training systems need only dominate their respective projections of the same hidden law with weights \(\beta_j\); independently learned omissions cost at most \(\sum_j\epsilon_j/\beta_j\) of its mass. Require correct reports on the qualifying portion of the law and a small dimension of the joint population kernel there. This combines different projections before listing any receiver. In particular the bound charges the local training sizes and the resulting joint width instead of a product of local list lengths.

For a model of the width condition, consider receiver records with header \(z\) one of \(k\) unit vectors. At key \(s\) and header \(e_j\), each data bit is \(h_{ij}(s)\) for some function in the binary span of \(\phi\). The coefficients are unknown and may differ at every position and header. The population identities include \(z_jz_{j'}=0\) for \(j\ne j'\), \(\sum_j z_j=1\), \(w_i=\sum_j h_{ij}(s)z_j\), and \(z_jw_i=h_{ij}(s)z_j\). The identities times all monomials that keep both sides within degree \(d\) are also identities in the feature dictionary. After specializing at any \(s\), these equations express every monomial coordinate linearly in the \(k\) header coordinates. For \(d=1\) only the sum and single-data-bit equations are needed. Hence \(\dim V_s(T_{\rm pop})\le k\). The key may take exponentially many values and change all output digits. This example describes a sufficient structure at a cut and makes no assertion about the number of minima on a particular prime.

## The forward-oracle comparison

In a model with only two injective key-function oracles on uniform addresses of size \(N\), promise that their images are identical or disjoint in an alphabet of size at least \(2N\). In the identical case a matching coupling exists with both domination constants one. A bounded-error algorithm returning any verified pair in that case, with an input-bounded number of queries, decides set equality by checking its answer. The quantum query lower bound is \(\Omega(N^{1/3})\). Independently preparing the forward address-and-key graph states and applying their preparation inverses takes a constant number of these queries per call. Thus the existence of a coupling alone gives no polylogarithmic-time collective inverse in this oracle model. The native problem has explicit arithmetic and conductor structure which can be used to construct features. [Zhandry, *A Note on the Quantum Collision and Set Equality Problems*](https://arxiv.org/abs/1312.1027)

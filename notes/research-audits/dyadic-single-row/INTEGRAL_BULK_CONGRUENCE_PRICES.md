# What a collection of graph congruences can certify at the true minimum

Consider an ordinary Euclidean lattice \(\Gamma\) between \(Q\mathbb Z^D\) and \(\mathbb Z^D\). A completion test can retain any specified subgroup of its congruences, enforce integrality in **every** physical coordinate, and compute the exact minimum under those conditions. On scalar negacyclic graphs of dimension \(D=2n\) with \(Q=2n\), retaining \(o(n)\) bits of congruence information still lets every binary carry class pass. This holds at a constant fraction of the true minimum, even on inputs where every shortest word has nonzero components in both physical tracks and in both tracks after the first fold.

## An upper bound for the exact integral completion price

Write \(\mu(\Gamma)=\lambda_1(\Gamma)^2\), \(\delta=\lambda_1(\Gamma^\#)^2\), and use natural logarithms. For any intermediate lattice \(\Gamma\subseteq K\subseteq\mathbb Z^D\), put \(h=[\mathbb Z^D:K]\). For each integer \(t\ge1\) and each translate \(v+tK\), its exact squared distance from the origin satisfies

\[
 \operatorname{dist}(0,v+tK)^2
 \ \le\ t^2\,\frac{2\log 2}{\pi^2\delta}(D+1)\log\bigl(16h(D+1)\bigr).
 \tag{1}
\]

The right side times four suffices if the retained word must be nonzero. Indeed, if the translate contains zero one can take a shortest nonzero vector and use \(\lambda_1(K)\le2\operatorname{covrad}(K)\). The midpoint of a shortest segment proves this inequality.

To prove (1), \(K^\#\) consists of \(h\) cosets of \(\mathbb Z^D\), its shortest length is at least \(\sqrt\delta\), and \(\delta\le1\). Take \(s^2=2\log(16h(D+1))/(\pi\delta)\). Splitting the Gaussian in half gives

\[
 \sum_{0\ne u\in K^\#} e^{-\pi s^2\|u\|^2}
 \le h e^{-\pi s^2\delta/2}
       \left(\sum_{j\in\mathbb Z} e^{-\pi s^2j^2/2}\right)^D
 <\tfrac18 .
\]

Each shifted cubic Gaussian has mass at most its centered mass, by Poisson summation. For the numerical inequality, \(v_0=e^{-\pi s^2/2}\le1/(16h(D+1))\) and the one-dimensional sum is at most \(1+2v_0/(1-v_0)\). Hence at either width \(s\) or \(\sqrt2s\), Poisson summation bounds the mass of every translate of \(K\) between \(7/8\) and \(9/8\) times the continuous Gaussian mass divided by \(h\). If a translate has minimum radius \(R_0\), its mass at \(s\) is at most \(e^{-\pi R_0^2/(2s^2)}\) times its mass at \(\sqrt2s\). Thus

\[
 R_0^2\le(s^2/\pi)\bigl(D\log2+2\log(9/7)\bigr)
          \le(s^2/\pi)(D+1)\log2 .
\]

Scaling gives (1). This proof also applies to every center when the labels or tested congruences are chosen adaptively.

## Arbitrary rational joint projections and simultaneous unary tags

Fix any rational \(k\)-plane \(W\) in the physical Euclidean space and let \(P_W\) be orthogonal projection. Impose the complete projected congruence of a compatible fine class \(v+t\Gamma\), together with all coordinate congruences \(x=v\bmod t\mathbb Z^D\). Their joint set of **integral** solutions is exactly \(v+tK_W\), where

\[
 K_W=\{z\in\mathbb Z^D:P_Wz\in P_W\Gamma\},\qquad
 [\mathbb Z^D:K_W]=[P_W\mathbb Z^D:P_W\Gamma]\le Q^k .
\]

Both projected groups are lattices of rank \(k\) and the smaller contains \(QP_W\mathbb Z^D\). Several tests may share one integral completion: replace \(K_W\) by the intersection of their preimages. Its actual index \(h\) controls (1). The sum of individual log indices is an upper bound. Any additional compatible unary congruence whose ambient period contains \(t\mathbb Z^D\) already holds in the same translate. This includes full dyadic coefficient tracks and bounded-precision integer-linear readings. A reading with denominator \(b\) and modulus \(a\) is covered by making \(t\) a multiple of \(ab\).

The exact restricted price can be computed classically in \(O(Dh^2)\operatorname{poly}(\text{input bits})\) operations. Use a Smith presentation of \(\mathbb Z^D/K\). When processing coordinate \(i\) of \(x=v+tz\), a transition between two syndromes either is impossible or fixes \(z_i\) modulo the order of \([e_i]\). Integer rounding gives the cheapest \((v_i+tz_i)^2\) in the progression. Keep the zero/nonzero bit if needed, including the cheapest nonzero alternative in a progression whose cheapest entry is zero. Backtracking returns an integral witness. For \(Q\) polynomial in \(n\) and \(k=O(\log n)\) this computes the joint price in quasipolynomial time.

## Two families of marked scalar graphs

Let \(n\) be a sufficiently large power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(\pi=1+X\), and \(G_S(q)=\{(u,v):v=Su\bmod qR\}\) with coefficient norm. Sample \(S\bmod qR\) of exact \(\pi\)-adic valuation one. This event has probability \(1/4\) for a uniform residue at the dyadic moduli below. Statements holding outside \(\exp(-\Omega(n))\) exceptional uniform residues hold with the same type of bound conditional on this event.

Put \(K_0=S/(1-S)\bmod qR\), \(H=1+2K_0\bmod 2qR\), \(Q=2q\), and \(\Gamma=G_H(Q)\). The map \((u,v)\mapsto(u-v,u+v)=(x,y)\) is a bijection onto \(\Gamma\) and doubles squared norms. Coefficient conjugation and the track map \((x,y)\mapsto(-\bar y,\bar x)\) identify \(\Gamma\) isometrically with \(Q\Gamma^\#\). Thus, for \(m_0=\mu(G_S(q))\),

\[
       \mu(\Gamma)=2m_0,\qquad \delta=\frac{\mu(\Gamma)}{Q^2},
       \qquad \mu(\Gamma)\delta=\frac{m_0^2}{q^2}.
\]

Both physical track projections of \(\Gamma\) equal \(R\), since \(H\) is a unit modulo \(Q\). [Exact folding and the scaled dual](HALVING_AND_BINARY_TRELLIS.md)

* At \(q=n/16\), with probability \(1-\exp(-\Omega(n))\) the \(4n\) signed coordinate axes times \(q\) constitute the entire shell of \(G_S(q)\). The folded squared minimum is \(n^2/128\), and \(\delta=1/2\). This uses the uniform rational graph theorem with \(\varepsilon=1/4\). [Uniform graph theorem](../../../manuscripts/dyadic-decoding/uniform-graph.tex)
* At \(q=n\), with the same probability, \(m_0>(3/4)nq/(\pi e)\). The mixed-word bound in the same source applies at this radius. A pure second track has energy at least \(q^2\). A pure first track belongs to \(q\pi^{-1}R\). Its nonintegral coset after division by \(q\) has all coefficients half-integral since \((1+X)^{-1}=(1-X+\cdots-X^{n-1})/2\) and \([\pi^{-1}R:R]=2\). Its squared energy after division is at least \(n/4\). On the other hand Blichfeldt's bound gives \(m_0\le(2/\pi)((n+1)!)^{1/n}q<q^2\). Every shortest word is mixed downstairs. In the folded graph, pure tracks have minimum \(Q^2\), while a word on either line \(x=\pm y\) unfolds to a pure track. Consequently *all* four coordinate and diagonal lines miss the folded minimum. The product \(\mu(\Gamma)\delta\) is at least \(9n^2/(16\pi^2 e^2)\). [Uniform mixed-word and Blichfeldt bounds](../../../manuscripts/dyadic-decoding/uniform-graph.tex)

In either family (1) is \(o(\mu(\Gamma))\), uniformly over all fine labels and all adaptively selected intermediate lattices, if

\[
                  t^2\bigl(\log n+\log h\bigr)=o(n).
\]

For fixed \(t\) this includes every rational \(k=o(n/\log n)\) joint projection with all physical coordinates integral. There are \(2^{n-1}\) feasible binary labels for the actual first carry \(v=(y-x)/2\bmod 2R\): its image is the ideal \((\pi)\) modulo \(2R\). Taking \(t=4\) keeps this label across each entire translate. The classical kissing bound in Euclidean dimension \(2n\) gives fewer than \(2^{0.804n}\) shortest vectors for all sufficiently large \(n\). Almost every carry label therefore loses at the first grade even on the mixed family. For every label there is an integral word of energy \(o(\mu(\Gamma))\) satisfying the retained conditions, with a separate witness allowed for each selected intersection. [Kabatiansky–Levenshtein spherical-code bound](https://www.mathnet.ru/eng/ppi1518)

For the projected-sphere calculation at the true squared grade, on the mixed family the first Fourier frequency for a projected translate of \(2\Gamma\) has Bessel argument at least \(\pi\sqrt{\mu(\Gamma)}\lambda_1(\Gamma^\#)=\pi m_0/q>3n/(4e)\). For \(t\Gamma\) replace this by \(2\pi m_0/(tq)\). Thus any fixed \(t\) gives a uniform positive linear bound. This assertion uses the unknown true grade only in the analysis.

## Summing local physical prices

There is also a bound when a test sums exact projected CVP lower bounds over many ranks rather than enforcing one integral intersection. For every rational \(W\) of dimension \(j\), the covering radius of \(P_W(t\Gamma)\) is at most \(tj/(2\sqrt\delta)\), by transference and \((P_W\Gamma)^\#=\Gamma^\#\cap W\). Any translate has a distribution of points of mean zero and mean squared norm at most the squared covering radius. Indeed take a Delaunay cell containing zero, with center \(c\), circumradius \(r\), and barycentric weights at zero. Averaging \(\|z-c\|^2=r^2\) gives \(\mathbb E\|z\|^2=r^2-\|c\|^2\). [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

Allow weights \(a_i\ge0\) with \(\sum_i a_iP_{W_i}\preceq I\), each \(\dim W_i\le k\). Allow arbitrary affine linear prices whose linear terms cancel globally. Taking separate centered distributions bounds the resulting lower price by \(t^2Dk/(4\delta)\), since \(\sum_i a_i\dim W_i\le D\). Whole physical tracks may also be included. Each has the cubic projection \(t\mathbb Z^n\), with centered coordinate rounding of mean squared norm at most \(nt^2/4\). The trace budget bounds the total by \(t^2D\max\{k/\delta,1\}/4\). When \(t\) is fixed and \(k=o(n)\) this is still \(o(\mu(\Gamma))\) on both families. A global consistency test of higher order or a common completion satisfying additional conditions must be analyzed on its own.

## Finite joint-price check

The standard-library replay fixes \(n=q=8\) and \(S=(3,1,0,2,0,6,2,2)\) in increasing coefficient order. Direct search over all 174,737 first tracks through energy 14 gives 16 signed minima of energy 14 and no smaller nonzero word. The folded grade is 28. Of the 128 possible binary carry labels, precisely the bit masks \(51,102,153,204\) occur there. A separate syndrome dynamic program enforces every physical binary carry bit, whole-word integrality and the first specified rows of \(v-Su=0\bmod8\).

| Retained graph rows | Passing labels through 28 | False labels | Exact folded price range |
|---|---:|---:|---:|
| 1 | 128 | 124 | 2–18 |
| 2 | 128 | 124 | 4–20 |
| 3 | 128 | 124 | 4–22 |
| 4 | 128 | 124 | 4–22 |

This finite computation uses the displayed row order. The asymptotic theorem allows arbitrary rational projections on its specified inputs. Earlier work counted native prime residues passing low-dimensional projection tests. Here the candidates keep every physical coordinate integral, permit intersections of retained graph congruences and use the actual scalar graph minimum. A procedure using the omitted graph equations or a certificate specific to a proposed winner remains outside this bound. [Executable joint-price check](../../../code/research-audits/dyadic-single-row/check_integral_bulk.py) [Earlier projection tests](../../JOINT_PROJECTION_BOUND.md)

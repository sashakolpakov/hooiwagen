# Extracting a homogeneous vector from binary quasi-cyclic completions

Let \(n\) be a power of two and \(C\subseteq(\mathbb F_2^n)^r\) a binary linear code of dimension \(k>0\), invariant under simultaneous cyclic shift in its \(r\) tracks. For a binary vector \(w\), let \([w]\) denote its ordinary integer vector of zeros and ones. Fix any binary offset \(b\). Suppose all \([b+c]\), \(c\in C\), belong to one translate of a lattice \(L\subseteq\mathbb Z^{rn}\). The cyclic shift here acts on binary words, where the sign at the negacyclic seam disappears.

For any positive definite quadratic form \(q\) and real center \(x\), put
\[
               A=\mathbb E_{c\in C}q([b+c]-x),\qquad
               \mu=\min_{0\ne v\in L}q(v).
\]
From a basis of \(C\), \(b\), and a rational Gram for \(q\), one can compute a nonzero \(u\in L\) with
\[
                       q(u)\le 4^{4r-1} A/k .
\]
The bit cost is polynomial in the written inputs even for variable \(r\). If all completions have squared cost at most \(B\), then \(k\le4^{4r-1}B/\mu\). The algorithm does not need the center. There is also a search using only the public physical tracks, the lattice and the Gram, with its cost given below.

## Binary evaluations and integer differences

Each physical coordinate gives a functional \(g_j\in C^\vee\). Let \(\mathcal G\) be the distinct nonzero functionals. They span \(C^\vee\), so \(m=|\mathcal G|\ge k\). The functionals along one track form an orbit under the dual shift \(P\), choosing its direction consistently. A nonzero orbit of period \(d\) has \(d\mid n\). For its first element \(g\), the annihilator of the cyclic module it generates is \((T+1)^s\), since \(T^n-1=(T+1)^n\) in characteristic two. If \(d>1\), then \(d/2<s\le d\) by applying \(P^{d/2}-1\) and \(P^d-1\) to \(g\). Consequently the first \(d/2\) elements of the orbit are independent, as are their \(P^{d/2}\) translates. A period-one orbit is already independent. Discard duplicate orbits across tracks. This partitions \(\mathcal G\) into at most \(2r\) independent sets.

For each \(g_0\in\mathcal G\), a product of \(D=D_{g_0}\le4r-1\) linear forms on \(C^\vee\) selects \(g_0\) alone on \(\mathcal G\). On the independent set containing \(g_0\), use one form selecting that element. For any other part \(B\), if \(g_0\notin\operatorname{span}B\), choose a form vanishing on \(B\) with value one on \(g_0\). Otherwise the unique expansion of \(g_0\) in \(B\) has at least two nonzero entries. Use the two coordinate forms selecting two of those entries. Both take value one on \(g_0\), while their product vanishes on \(B\). Extend the prescribed forms by linear algebra. Each form corresponds to a word \(c_i\in C\).

Write \(v_g=\sum_{j:g_j=g}(-1)^{b_j}e_j\). Then \(v_g\ne0\) and
\[
                 [b+c]=[b]+\sum_{g\in\mathcal G}g(c)v_g .
\]
Over the integers there is the identity
\[
  2^{D-1}v_{g_0}=
    \sum_{\varnothing\ne S\subseteq[D]}(-1)^{|S|+1}
     \left([b+\textstyle\sum_{i\in S}c_i]-[b]\right).
\]
At one coordinate, the alternating sum of XORs of subsets of the \(D\) bits is \(2^{D-1}\) if all are one, and zero otherwise. Each difference belongs to \(L\). Thus \(w_g=2^{D_g-1}v_g\in L\) for every \(g\). The relation between integer carries and coordinatewise products of binary codewords also appears in the literature on lattices from codes. [Kositwattanarerk and Oggier](https://arxiv.org/abs/1308.6175)

For uniform \(c\), distinct nonzero functionals \(g(c)\) are pairwise independent unbiased bits. Expanding the squared norm about the mean gives
\[
        A=q\big(\mathbb E_{c}[b+c]-x\big)
                          +\tfrac14\sum_{g\in\mathcal G}q(v_g).
\]
It follows that the cheapest \(w_g\) costs at most \(A/\sum_g4^{-D_g}\). Using \(m\ge k\) gives the stated bound. The same proof applies under an affine embedding into more physical coordinates if its linear part is injective on the span of the \(v_g\). In that case use their images and expand about the embedded mean.

Binary elimination on the at most \(rn\) columns computes the separation tests. Form each \(w_g\) directly by its support and its power of two, then compare rational energies. The power of two has \(O(r)\) bits. Expanding its integer membership proof is unnecessary. If a basis of \(L\) is supplied, membership is also independently checkable by Hermite normal form.

## Extraction with an unknown code and offset

Suppose only \(L,q,n,r\) and a lower bound \(K\le k\) are supplied in physical track coordinates. Some orbit has length \(d\ge k/r\), since each track contributes at most the maximum orbit length to \(m\). For every \(g\) in this orbit, its support in each participating track consists of one residue class of positions modulo \(d\). Other tracks contribute zero. Search as follows.

* Choose any dyadic divisor \(d\mid n\) with \(d\ge K/r\).
* For each track choose no positions or one residue class modulo \(d\). Give every chosen position an independent sign. Discard the empty support.
* Multiply by \(2^j\) for \(0\le j\le4r-2\). Test lattice membership and compare the energies of all surviving words.

The \(d\) words of the largest orbit alone suffice for the covariance bound. Thus the cheapest accepted candidate costs at most \(4^{4r-1}A/d\le r4^{4r-1}A/k\). Including rejected words, the time is
\[
        O(r(1+\log n))(1+n)^r\,2^{r^2 n/K}
                    \operatorname{poly}(\text{written bits}).
\]
In fixed rank this is quasipolynomial for \(K\ge n/(\log n)^{O(1)}\) and polynomial for \(K=\Omega(n)\). Existence of the stipulated completion family is sufficient for this energy guarantee. Constructing a basis of it, recovering its offset and enumerating its words can all be bypassed.

At odd index in \(\mathbb Z^{rn}\), multiplication by a power of two is invertible modulo \(L\). Thus \(v_g\in L\). In fact for an arbitrary binary code, take any basis of linear forms on \(C^\vee\) all taking value one on \(g_0\). Such a basis exists by taking one form with that value and adding it to a basis of forms vanishing on \(g_0\). Their simultaneous one equations select \(g_0\) alone. Cancellation at odd index now gives \(k\mu/4\le A\) without cyclic symmetry. [Independent odd-index argument](EXACT_AFFINE_FLOOR_LIMITS.md)

## What this tells us about the unrestricted problem

If a reduction places all words of a growing-dimensional binary quasi-cyclic code near a putative shortest tagged word in fixed track count, the construction above extracts a cheaper homogeneous competitor. A set of binary completions cut out by additional integer checks can have different geometry. The degree-128 Lee coset with 169 weight-four representatives has translated minimum three. An arbitrary lattice or a winning fiber of the universal compiler is not known to supply the full family used in the proof. Moreover, even a supplied saturated span generated by shortest homogeneous vectors can leave an NP-hard affine lifting problem. [Degree-128 count](../../../code/research-audits/lee-local-density/exact-floor-audit/results.json) · [Saturated-span lift](SATURATED_SPAN_AFFINE_LIFT.md)

The exact replay constructs 70 separators on five codes with arbitrary offsets and non-diagonal positive definite metrics. It checks the indicated integer identities, the entire covariance matrix and the mean squared energy at a rational center. The inputs include zero columns, repeated tracks and proper subperiods. [Executable check](../../../code/research-audits/lee-local-density/check_qc_binary_floor.py)

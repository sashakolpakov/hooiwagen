# Interleaving half-field products and orthogonal splits

Every dyadic ideal has an input-computable product presentation using three half-degree fields. A unimodular unary input has a presentation using two. Restricting to the associated product sublattices covers every original vector up to rotation. At native rank \(s\) the resulting searches have native rank \(2s\) over the standard half-degree field and the same ordinary dimension. Ordinary integral orthogonal decomposition gives a second exact operation. Here we bound the native rank needed when these two operations are applied in an arbitrary order. [Deterministic factor acquisition](DETERMINISTIC_HALF_FIELD_FACTORS.md) · [Original metric, branch indices and tensor ranks](../../HALF_FIELD_PRODUCT_ORDER.md) · [Two sign families for ordinary decomposition](../global-unconditional-audit-2026-12-06/TWO_PARITY_FAMILIES_FOR_ORDINARY_MARKED_DECOMPOSITION.md)

## A bound on one path

Let \(L\) be an integral lattice with unimodular bilinear Gram matrix, ordinary rank \(N\) and squared minimum \(\mu\). Start at \(L\). A step may restrict the current lattice to a full-rank sublattice of index \(d_i\), or take one summand in an exact integral orthogonal direct sum. Use the original metric throughout, including its pullback along known isometries. Fix \(S\ge2\) and suppose each selected summand retains at least \(1/S\) of its parent's ordinary rank. If a path reaches ordinary rank at most \(\mu/2\), then the index product \(D\) up to its first such crossing satisfies

\[
                   \log_2 D \ \ge\ \frac{\mu}{4S}\log_2(2S).
\]

Carry along all the discarded orthogonal summands. Their direct sum with the current lattice \(M\) is a full-rank sublattice of \(L\) of index \(D\). Subdivision leaves that full lattice unchanged, and a restriction multiplies its index by exactly the index in the current summand. The discarded lattice is integral, so its Gram determinant is at least one, using determinant one in rank zero. Hence \(\det\operatorname{Gram}(M)\le D^2\). If \(m\) is the rank of \(M\), Minkowski's bound applied to a cube in orthonormal coordinates gives

\[
            \mu \ \le\ \mu(M)\ \le\ m\,\det\operatorname{Gram}(M)^{1/m}
                         \ \le\ m D^{2/m}.
\]

At the root this gives \(\mu\le N\). The first crossing occurs at a split, and its child has \(\mu/(2S)<m\le\mu/2\). Thus \(\log_2D\ge(m/2)\log_2(\mu/m)\). The function \(m\log_2(\mu/m)\) is concave on this interval. The smaller endpoint value is \((\mu/(2S))\log_2(2S)\), since \(\log_2(2S)\le S\) for \(S\ge2\). This proves the stated bound for a single adaptively chosen path, including one known to contain a minimum. An earlier estimate treats an entire orthogonal tree with specified leaf dimensions and quotient sizes. [Orthogonal-tree determinant estimate](DETERMINANT_BOUNDS_FOR_ORTHOGONAL_TRELLISES_AND_PACKET_NEIGHBORS.md)

## Native rank along a sequence of half-field products

Give the root scalar field degree \(n\) and native rank \(r_0\), so \(N=r_0n\). Use the following two operations with physical sublattice images.

1. A half-field product branch at native rank \(s\) halves the field degree, preserves ordinary dimension, and has index at most \(4^s\). In each of the \(s\) ideal coordinates the untwisted product has index two and the \((1-\zeta)\)-multiple has index four. Rotations preserve index. Every cross term of the original metric is retained.
2. For a sign involution with integral orthogonal projectors, a commuting split leaves the field degree unchanged and selects a child of positive native rank at most \(s-1\). Its ordinary rank fraction is at least \(1/s\). In an anticommuting split the scalar mark exchanges the two children isometrically. The selected child has half the ordinary dimension and half the field degree, with native rank \(s\).

Let \(S\) be the maximum of two and all native ranks visited through the first crossing to ordinary rank at most \(\mu/2\). Immediately before the crossing, write the field degree as \(d=n/2^j\), where \(j\) counts preceding halvings, including anticommuting ones. The parent has ordinary rank \(sd>\mu/2\), whence \(2^j<2Sn/\mu\). Before the \(i\)-th halving the native rank is at most \(r_0 2^{i-1}\) because the ordinary dimension is at most \(N\). Only product steps contribute index. Consequently

\[
       \frac{\mu\log_2(2S)}{4S}\ \le\ \log_2 D
          \ \le\ 2r_0\sum_{i=1}^{j}2^{i-1}
          \ =\ 2r_0(2^j-1)\ <\ \frac{4SN}{\mu},
       \qquad \frac{S^2}{\log_2(2S)}>\frac{\mu^2}{16N}.
\]

There are polynomial-bit unary canonical inputs with \(\mu\ge cn\) for a fixed \(c>0\), where \(N=n\). The last inequality first gives \(S=\Omega(\sqrt n)\), so \(\log_2(2S)=\Omega(\log n)\). Substitution gives \(S=\Omega(\sqrt{n\log n})\). Starting at rank one, only a product step can raise native rank, and it doubles it. A path reaching even ordinary rank \(\mu/2\) or smaller must therefore have taken a product step at native rank \(\Omega(\sqrt{n\log n})\). A procedure that explicitly forms the full all-residue cover uses at least \(2^{s-1}\) branches at that step. There are \(4^s\) residue vectors and one product-branch orbit covers at most \(2^{s+1}\), as shown in the original reduction. A procedure that processes coupled matrices jointly or extracts a section using information about a shortest word has a different cost. [Existence of the canonical inputs](../../IDEAL_CLASS_MINIMUM.md) · [Residue cover and integral two-by-two objective](../../HALF_FIELD_PRODUCT_ORDER.md)

## A sufficient composition theorem

For example, suppose input-computable rules generate at most \(n^C\) candidate children at each step and stop after at most \(C\log n\) steps. Require that every returned word lifts to a feasible nonzero original word with its energy verified, and that for every input at least one completed path returns an original minimum. Suppose also that the work per node, including a terminal solver and transport to the root, is \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) with a fixed exponent on the original input length \(\beta\). Running the whole tree and taking the cheapest verified result then has the same quasipolynomial bound. For bounded-error complete lists, each call may be amplified against the known total node bound before using a union bound. The budget includes unsuccessful branches. The two terminal tests in the current discussion can participate where their stated hypotheses hold. The additional mathematical requirement is a proof that each original input has a path to a successful terminal. [Conjugate-relation section](LOW_DEGREE_FROBENIUS_RULES_FORCE_A_SINGLE_ORIGINAL_SECTION.md) · [Positive-generator terminal and its family hypotheses](POSITIVE_GENERATORS_FROM_THE_MEAN_TO_MINIMUM_RATIO.md)

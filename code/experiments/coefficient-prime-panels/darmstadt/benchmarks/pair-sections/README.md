# First shells and successive minima in 56 sections

At each official seed-zero rank, let $E=\mathbb Q(X^4)$, $m=n/4$, and take the first four rotations of each of the two stored words $x,y$. Intersect the organizer ideal with the $E$-span of each pair of these eight lines. This gives 28 distinct sections of ordinary rank $2m$.

| Official rank | Section rank | $q(x)$ | $q(y)$ | Distinct signed firsts across all sections |
|---:|---:|---:|---:|---:|
| 512 | 256 | 16,236,606,435,967,333 | 19,923,201,485,670,044 | 2,048 |
| 1,024 | 512 | 4,196,380,324,370,960,212,464,410,808 | 6,078,388,552,913,791,217,779,696,614 | 4,096 |

In the six $xx$ and six $yy$ sections, all $2m$ squared successive minima equal the grade of the common anchor. In each of the sixteen mixed sections, the first $m$ equal $q(x)$ and the next $m$ equal $q(y)$. To certify the latter, project away the $x$ line, enumerate all admissible multipliers on the $y$ line and enumerate their affine $x$ fibers through $q(y)$. Common rotation reduces sixteen mixed sections to four relative shifts. At each shift the signed rotations of the selected $y$ are the entire list outside the $x$ line through that cap.

Run `python3 verify.py` with assertions enabled. The compact fixture retains the four signed words, evaluation roots and moduli, input digests and original run summaries. It verifies membership, dimension and distinction of the planes, the signed rotations, and 10,240 and 20,480 first-shell incidences. The lower bounds come from the recorded saturated-section searches. The compact check reconstructs the geometry and counts from those results. Separate projection and fiber traversals agreed on the aligned degree-128 test at both ranks. At rank 1,024 that last test covers a proper subsection of the degree-256 plane.

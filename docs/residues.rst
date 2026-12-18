What does a residue remember?
=============================

Alexander Kolpakov — Advent 2026

Let :math:`x=\zeta_8=\exp(2\pi i/8)`. In :math:`\mathbb Z[x]`, the relation
:math:`x^4=-1` gives each element a unique expression
:math:`a+bx+cx^2+dx^3` with integer coefficients. Send :math:`x` to :math:`2`
and reduce coefficients modulo :math:`17`. This defines a ring map
:math:`\rho\colon\mathbb Z[\zeta_8]\to\mathbb Z/17\mathbb Z` because
:math:`2^4+1=17`. In coordinates,

.. math::

   \rho(a+bx+cx^2+dx^3)=a+2b+4c+8d\pmod{17}.

The squared Euclidean length of the coefficient vector is
:math:`q=a^2+b^2+c^2+d^2`.

.. list-table:: Four representatives of the residue 3
   :header-rows: 1
   :align: left

   * - Element
     - Evaluation at 2
     - Squared coefficient length
   * - :math:`1+x`
     - :math:`1+2=3`
     - :math:`2`
   * - :math:`x^2-1`
     - :math:`4-1=3`
     - :math:`2`
   * - :math:`3`
     - :math:`3`
     - :math:`9`
   * - :math:`1-x+x^2`
     - :math:`1-2+4=3`
     - :math:`3`

Tensor coordinates in the tower
-------------------------------

Set :math:`y=x^2`, so :math:`y^2=-1`. The element can be written as
:math:`(a+cy)+x(b+dy)`, with :math:`1,x` as the two coordinates over
:math:`\mathbb Z[y]`. Arrange the coefficients in a matrix with row labels
:math:`1,x` and column labels :math:`1,y`.

.. math::

   C=\begin{pmatrix}a&c\\b&d\end{pmatrix},\qquad
   q=\sum_{i,j} C_{ij}^2,\qquad
   \rho=(1\quad 2)\,C\,\binom{1}{4}\pmod{17}.

This tensor arrangement keeps the same four coefficients and the same length.
The last formula says how evaluation combines the two directions of the
matrix into a single residue.

The representatives form a torsor
---------------------------------

Let :math:`I=\ker\rho`, the additive group of elements with residue zero.
Adding an element of :math:`I` preserves the residue. If :math:`u` and
:math:`v` both have residue :math:`3`, there is exactly one translation in
:math:`I` that carries :math:`u` to :math:`v`, namely :math:`v-u`. For example,
the translation from :math:`1+x` to :math:`x^2-1` is
:math:`x^2-x-2=(x-2)(x+1)`.

This is the torsor property. The representatives form the translated lattice
:math:`3+I`. Choosing :math:`3` gives an origin for describing the translations,
while the residue condition itself treats every element of :math:`3+I` alike.
The lengths in the table give additional information about individual elements.

Why do two representatives tie for shortest? The zero vector has residue
zero. A vector of squared length one has just one nonzero coefficient,
so its residue must be one of :math:`\pm1,\pm2,\pm4,\pm8`. None gives
3 modulo 17. The table contains two representatives with squared length
two. Their midpoint :math:`(x+x^2)/2` is closer to the origin, but it
has fractional coefficients.

The :ref:`standalone paper <tensors-and-torsors>` develops the example further.

From four coefficients to 320
-----------------------------

Let :math:`z` be a primitive 425th root of unity. Then :math:`y=z^5`
has order 85. The tower :math:`\mathbb Q(y)\subset\mathbb Q(z)`
groups 320 coefficients into five rows of 64. For example, the coefficient
of :math:`z^{207}=z^2 y^{41}` belongs in row 2, column 41, counting from
zero. Every coefficient appears once. The rearrangement preserves length.

What the benchmark measured
---------------------------

The archived Darmstadt Ideal Lattice Challenge comparisons use the same
index and seed for both vectors in each row. Each number under a name is
the squared length in the original coefficient coordinates.

.. list-table:: Two comparisons with Christopher Smith's public Approx-SVP vectors
   :header-rows: 1
   :align: left

   * - Dimension / index / seed
     - Smith
     - Hooiwagen
     - Reduction in length
   * - 320 / 425 / 0
     - 11,113,224,920
     - 6,451,244,911
     - 23.81%
   * - 272 / 289 / 0
     - 2,792,830,493
     - 2,057,700,165
     - 14.16%

Take square roots before comparing lengths. Both dimension-320 vectors have
matrix rank five. The times for the recorded stages, 252.45 and 155.99 CPU
seconds respectively, exclude earlier basis preparation. The comparison
measures vector quality. `Same-input comparison`_

At the 18 December 2026 snapshot, the register had **70 candidates across
61 dimensions** with an advertised download or existing posting. The
nine SVP candidates beat listed leaders. The 61 Approx-SVP candidates give
22 improvements and 39 vacancy fills. Eight SVP candidates and zero
Approx-SVP candidates match a certified minimum on their own input.
The 35 archival examples at 19 further dimensions are illustrative.
`Campaign ledger`_

A second fiber to check on paper
--------------------------------

Section 8 of the :ref:`standalone paper <tensors-and-torsors>` works through
a Gaussian-plane example. One lattice translation takes a long
representative to the shortest point of its residue fiber.

.. _Same-input comparison: https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/benchmark-runs/2026-12-17/stock-free-hall/ANALYSIS.md#L3584-L3618
.. _Campaign ledger: https://github.com/sashakolpakov/hooiwagen/blob/9af71f8d29e05178747b6d129c0b4a6a0cfa9a17/code/experiments/coefficient-prime-panels/darmstadt/submissions/WHOLE-LIST.md

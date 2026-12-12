# One light catalogue for a fixed pair of native pivot sites

[Quarter-list projection](PIVOT_QUARTER_TARGET_TREE.md) prices selected exact intervals. [Quarter-turn loss](QUARTER_TURN_LOSS_READOUT.md) gives a separate marked readout, and a [Gaussian quotient tape](GAUSSIAN_RADIX_PIVOT_JOIN.md) prices compatible radix layouts.

Let \(n=2m\), \(X^n=-1\), and let \(\omega\in\mathbb F_p\) have order \(2n\). Use ordinary squared coefficient length \(q\). Write \(i=\omega^m\), so \(i^2=-1\). The native kernel and its metric are invariant under signed rotation by \(X\). This permits one fixed chart with reserved sites \(0,m\), where the two remaining lists are copies of the same physical catalogue.

## A nonzero antipodal pivot on every orbit

For a nonzero physical word \(f\) of energy \(E\), put \(b_t=|f_t|^2\) and \(L_t=\sum_{k=0}^{m-1}b_{t+k}\), with indices taken cyclically. Then
\[
      L_{t+m}=E-L_t,\qquad L_{t+1}=L_t-b_t+b_{t+m}.
\]
Reserve sites \(t,t+m\). The remaining arms on the two half-windows have energies \(L_t-b_t\) and \(E-L_t-b_{t+m}\).

If the window sums cross strictly, choose \(L_t<E/2<L_{t+1}\). Both remaining arms then have energy below \(E/2\), and \(b_{t+m}>b_t\) makes the pivot nonzero. If there is a window with \(L_t=E/2\) and the window sums vary, choose one at the end of an equality plateau. Its adjacent unequal window implies \(b_{t+m}\ne b_t\). Both remaining arms have energy at most \(E/2\) and the pivot is nonzero. If all window sums equal \(E/2\), choose any \(t\) with \(b_t>0\). This covers every nonzero word. Rotating it by \(X^{-t}\) puts the pair at \(0,m\). Another half-turn \(X^m\) swaps the arms and preserves the pair.

In particular, for any energy ceiling \(B\ge E\), every signed rotation orbit is represented with \(b_0+b_m>0\), left arm through \(\lfloor(B-1)/2\rfloor\), and right arm through \(\lfloor B/2\rfloor\). The stricter left bound follows from the positive energy left in the pivot pair. Signed wrapping changes no squared coefficients. This proof concerns a rotation-invariant input. A word chart with orientation-dependent constraints needs its own coverage proof.

## Build one index and price the actual missing digits

Build one catalogue on sites \(1,\ldots,m-1\) through \(\lfloor B/2\rfloor\). At each \(\mathbb F_p\) key retain a cheapest actual word. The right half uses the same catalogue on sites \(m+1,\ldots,n-1\), with every label multiplied by \(i\).

The pivot is a pair of integers \((a,b)\ne(0,0)\) with energy \(a^2+b^2\) and label \(c=a+i b\). Price the \(O(B)\) pairs through the cap, keeping a cheapest nonzero pair for each pivot label. For left label \(r\) and pivot label \(c\), the original native equation gives the required right-arm catalogue label
\[
                                y=i(r+c).
\]
Read the actual right word at this key and check the summed physical energy. A global sign flip permits just one of \(r,-r\) on the left. Each table substitution preserves the required label and weakly decreases energy, and a nonzero pivot keeps the returned word nonzero. The orbit lemma therefore makes the optimum exact if the cap is known to contain a native word. This includes words supported entirely on the pivot pair. Construction and scans cost the actual one-catalogue work, \(O(B)\) pivot offers, and at most their product in dictionary lookups. A binary-encoded large numerical cap retains that explicitly numerical pivot price.

## A distinct-output alternative for the same half graph

Fix a physical pivot \(c=a+i b\) and exact energies \(e_L,e_R\) with \(e_L+e_R+a^2+b^2\le B\). Let \(S_L,S_R\subseteq\mathbb F_p\) be the respective exact-grade label sets of the one half graph. With \(s=c/(1+i)\), the original equation becomes
\[
                       r+s=-i(y+s).
\]
It is an intersection of \(A=S_L+s\) and \(D=-i(S_R+s)\). For every binary prefix interval \(I\) of the field labels,
\[
       |A\cap D\cap I|
          =|A\cap I|+|D\cap I|-|(A\cup D)\cap I|.
\]
An exact distinct-output count on each affine copy and their written union therefore gives a witness by prefix descent in \(O(\log p)\) calls, without enumerating either half list. The same identity holds for distinct-output generating functions and permits a suitable exact finite-field identity test. The union counts require **distinct** labels, even when the two graphs admit many physical words at one label. Once a live label is found, an exact named physical lift in each arm completes the word. The prices of these oracles and the numerical energy and pivot menus are conditions of this alternative. [Unshifted Gaussian and subfield label projections](GAUSSIAN_HALF_SUPPORT_COUNTS.md)

## Exact native runs

The [replay](../code/experiments/fixed_gaussian_pivot.py) uses the input LLL ceiling, the one fixed pair of pivot sites, and no supplied winning orientations.

| Input | Ceiling | Exact minimum | One catalogue, physical records | Exact pair lookups |
|---|---:|---:|---:|---:|
| \(n=16,p=47809\) | 9 | 8 | 953 | 7,448 |
| \(n=64,p=67073\) | 5 | 4 | 1,923 | 7,704 |
| \(n=128,p=6394600193\) | 5 | 5 | 7,939 | 32,024 |

The earlier scalar-pivot sweep generated 174,368 and 341,504 physical side records on the first two inputs. It used a different exact join after that acquisition. Independent exact checks cover the first two minima and the third input's full signed rotation orbit. [Scalar pivots](PIVOT_COMPLETED_NATIVE_JOIN.md) · [Degree-128 audit](UNIMODULAR_NEIGHBOR_FOLD.md)

One half catalogue can still be exponential on dense inputs. The orbit lemma reduces the acquisition budget across all pivots and verifies the small catalogue when it is affordable. A generic exact distinct-label price or another preserving cut remains open.

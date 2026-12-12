# Split odd-syndrome list recovery

Run `python3 research-audits/lee-local-density/rational-list-replay/check.py` from the repository root with python-flint 0.9 installed. The script recovers every qualifying word from its odd power sums and a supplied menu. An independent loop over the Cartesian product of block alphabets checks the output for every syndrome.

For a locator polynomial $P(T)=E(T^2)+T O(T^2)$, the first $\ell$ odd power sums determine $O(S)/E(S)\bmod S^\ell$. The code reduces a basis of this polynomial congruence module. A signed locator $z$ gives one projective label from $E(z^{-2})+z^{-1}O(z^{-2})=0$. Opposite menu options give distinct labels at the same abscissa. A homogeneous interpolation polynomial vanishes with the required Hasse multiplicity at each label. Its linear factors over $\mathbb F_p(S)$ recover candidate words. The code checks the physical block condition, syndrome and agreement count before returning a word.

| $n$ | $p$ | blocks $d$ | checks $\ell$ | menu size $N$ | agreements $a$ | physical words | empty lists | singletons | lists of two |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 17 | 4 | 2 | 6 | 3 | 256 | 254 | 34 | 1 |
| 4 | 17 | 2 | 1 | 4 | 1 | 16 | 5 | 12 | 0 |

In the first fixture the primitive root is 3. The menu is the coordinatewise union of signed-exponent masks $(0,1,2,3)$ and $(0,13,2,11)$. Syndrome $(13,5)$ returns $(0,1,14,11)$ and $(8,13,2,3)$. Both words are at Lee distance four from each mask. The ordinary decoder centered at either mask has radius two. Here $a^2=9>N(d-\ell-1)=6$, while $a^2=N(d-\ell-1/2)$. Of the 289 syndromes, 288 used polynomial interpolation and factorization, with multiplicity two and matrices of at most 18 rows and 20 columns. The remaining syndrome forced a single basis column by degree. The second fixture exercises the boundary $d-\ell-1=0$.

The replay uses split primes and distinct signed locators, one per block. Its population counts include every word in these two finite fixtures.

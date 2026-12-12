# Auxiliary invariant fibers of zero-rounded cubes

Let \(\epsilon\in\{-1,1\}^s\) index a genuine block-sign chart. The original grade and rounded path are fixed across the chart. Write the auxiliary label as
\[
                    A(\epsilon)=a_0+\sum_i a_i\epsilon_i\quad\text{in a finite abelian group }G.
\]
A selection may retain any function of this label, including a field norm, a projective ratio, or an intersection of previously selected label conditions. The result here measures the original physical sign paths. [Attained zero-rounded charts](SCHUR_DIFFERENCE_CUBE_LIMIT.md)

## Exact simultaneous criterion for measured fibers

Fix a physical degree \(d\) and let \(\Phi\) be the vector of all squarefree sign monomials of order at most \(d\), of dimension \(D\). Use uniform expectation over all sign paths, so \(\mathbb E\Phi\Phi^*=I_D\). Any nonnegative source \(\sum_j|F_j(\epsilon)|^2\) with \(F_j\) of degree at most \(d\) is permitted, including a spectral direction picked after a label is known.

For each \(\chi\ne1\) in \(\widehat G\), write \(\chi(a_i)=\exp(2\pi\mathrm i\,\theta_i)\). Let \(E_\chi\) be the sum of \(\|2\theta_i\|^2\) after deleting the largest \(\min(2d,s)\) terms, with \(\|t\|\) the distance to \(\mathbb Z\). Put \(E_*=\min_{\chi\ne1}E_\chi\) and \(\eta=(|G|-1)D\exp(-2E_*)\). Then for **every** subset \(B\subseteq G\),
\[
(1-\eta)\frac{|B|}{|G|}I_D
\ \preceq\ \mathbb E[\Phi\Phi^*1_{A\in B}]
\ \preceq\ (1+\eta)\frac{|B|}{|G|}I_D. \tag{1}
\]

For a Walsh entry \(S,T\), the inserted monomial involves only \(S\mathbin{\triangle}T\), at most \(2d\) sites. A nontrivial character sum on that entry factors into sines at the marked sites and cosines on the other sites. Since \(|\cos(2\pi t)|\le\exp(-2\|2t\|^2)\), every nontrivial character term is at most \(\exp(-2E_*)\) in absolute value. Fourier inversion for each label gives deviation at most \((|G|-1)\exp(-2E_*)/|G|\) entrywise. The operator norm is at most \(D\) times this, and the subset claim follows by summing the singleton bounds.

Consequently, if \(\eta<1\), every full label has at least \((1-\eta)2^s/|G|\) paths. For any normalized admissible source its label probabilities are within relative \(\eta\) of uniform on \(G\). After conditioning on any nonempty \(B\), the probability of any one physical corner is at most
\[
                 \frac{D|G|}{(1-\eta)2^s |B|}.                         \tag{2}
\]
Indeed the weight of a corner is at most \(D\) times the sum of the squared coefficient norms, by Cauchy–Schwarz. Equation (1) prices its denominator even when the polynomials are chosen after conditioning. A target of \(M\) physical corners gains at most \(M\) times (2). The conclusion also applies separately in each leaf of an adaptive label tree from one common additive bank. Each leaf retains a subset of the joint labels, and every conditional branch probability differs from the corresponding uniform-label ratio by factors between \((1-\eta)/(1+\eta)\) and its reciprocal.

On an empty cube embedded in a larger source, (1) is a lower bound on the cube's contribution to the residual squared norm in each retained fiber. In particular take a degree-\(d\) Schur residual \(F\) refitted separately in that fiber. Its unconditioned cube lower bound multiplies by at least \((1-\eta)|B|/|G|\). For polynomial or quasipolynomial \(|G|\), an exponential lower bound survives even a singleton label. This statement needs only the cube inclusion and says nothing about unrelated paths outside it. [Enriched residual lower bounds](ENRICHED_SCHUR_CUBE_LIMIT.md)

When \(|G|\) is affordable, the test is input-computable over the written cyclic factorization of \(G\). All \(\|2\theta_i\|^2\) are rational. A conservative threshold can be checked using base-two integer powers. A failed test identifies a particular character and at most \(2d\) exceptional signs. Choose their values and set \(c_i=\operatorname{center}_{\mathbb R/\mathbb Z}(2\theta_i)\) for the other sites. At any named label, squaring the character gives a known value of \(\sum_i c_i\epsilon_i\bmod1\) there, while \(|\sum_i c_i\epsilon_i|\le\sqrt{sE_\chi}\). Thus all these branches are covered by at most \(1+2\lceil\sqrt{sE_\chi}\rceil\) actual affine rows per exceptional sign pattern. The rows have the original physical signs as their variables, and the modular condition remains exact. At odd order and for a single cyclic label this row system is also sufficient for that character's reading. A constant surviving row gives no rank gain. This is a diagnostic after failure, with a factor \(2^{2d}\) and no universal reduction in cumulative work.

## Split auxiliary primes and simultaneous invariant labels

Use a zero-rounded cube on \(s\) consecutive unit monomials \(X^i\) from one cycle of length \(2n\), or any distinct selected exponents with the same lower bounds on counts below. At a split auxiliary prime \(\ell\), let \(\rho\) be a primitive \(2n\)-th root. Choose distinct primitive roots from the written family \(\rho^a\xi^j\), with \(0<|a|\le h\) and \(\xi\in\mathbb F_\ell^\times\) of order \(b<2n\). Take \(G=\mathbb F_\ell^k\) for the \(k\) chosen evaluations. Assume \(m=\lfloor s/b\rfloor-2d\ge16h\). Then
\[
                            E_*\ge \frac{m^3}{512h^2\ell^2}.               \tag{3}
\]

For a nonzero additive Fourier vector \(t\), restrict the sites to one class \(i=c\bmod b\). The coefficient \(t\cdot a_i\) there is \(L_c(\rho^i)\) for a Laurent polynomial with exponents in \([-h,h]\setminus\{0\}\). At least one \(c\) gives a nonzero Laurent polynomial. Otherwise the invertible \(b\)-point Fourier matrices would make every coefficient \(t_j\) zero, using distinct \(\xi^j\) within each exponent \(a\). In that class, for each field value \(v\), \(L_c(\rho^i)=v\) has at most \(2h\) solutions by multiplication by \(X^h\) and the ordinary polynomial root bound. This remains true for \(2L_c(\rho^i)\). At least \(m\) points of the class remain after the \(2d\) deletions. For \(T=m/(16h)\), at most \((2T+1)2h\le 3m/8\) of them have absolute centered integer residue below \(T\). The rest contribute at least \(T^2/\ell^2\) each. This proves (3).

In particular \(b=h=1\) permits the simultaneous conjugate pair \((f(\rho),f(\rho^{-1}))\). Its exact uniform-reference norm \(f(\rho)f(\rho^{-1})\) has \(\ell-1\) pairs giving each nonzero result and \(2\ell-1\) giving zero. It is invariant across signed rotations and supplies no dramatically small physical fiber inside this cube. For the conductor pair \((f(\rho),f(-\rho))\) use \(b=2,h=1\). The projective points each have \(\ell-1\) representatives among nonzero pairs, while the zero pair is its own possible label. This is also a joint statement for any banks of conductor siblings and short Laurent exponents as above. If \(b,h,k,d\) are polylogarithmic, \(s=\Theta(n)\), and \(\ell=O(n^{3/2-\delta})\) for fixed \(\delta>0\), the error \(\eta\) is smaller than every inverse quasipolynomial. In particular all label fibers and all their independently refitted degree-\(d\) subspaces retain exponential effective width.

The lower bound extends to same-type repeated short blocks: on shifts \(X^i u(X)\) replace each \(t_j\) by \(t_j u(\rho^{a_j}\xi^{j})\) and apply the argument to a class on which the resulting Laurent polynomial survives. This condition can be checked on written blocks. Arbitrary collections of unrelated root exponents, different small primes imposed together, and large nonlinear physical marks do not inherit (3). They still admit the explicit joint criterion (1) when their joint auxiliary label table is affordable.

## Finite audit

The replay uses the verified native degree-64 scale-one chart with 24 disjoint monomial signs from the enriched Schur test. The original grade is empty by its norm bound. It propagates exact signed counts at \(9\) and \(9^{-1}\) modulo the auxiliary split prime 257, then groups by their product. Every joint cell contains 202 to 304 paths. Every nonzero norm cell contains 64,308 to 65,718 paths, and zero contains 130,276. Integer absolute row sums bound the relative operator error of every norm-conditioned degree-one Gram by \(0.193228\), against the Gram given by the uniform-reference probability of its label. [Finite replay](../code/experiments/auxiliary_invariant_cube_fibers.py)

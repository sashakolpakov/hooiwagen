# Local donor readings when neither physical half is a donor

On the degree-64 native input \(p=70657,\omega=315\), a blind search returned shortest vectors even after excluding every donor of a size that could equal either physical component. The five-site rule returned four shortest signed rotation orbits. On three of them each of the two components needed a different donor at every successful site, even after allowing a fresh signed rotation of any donor at each site. [Executable replay](../code/experiments/nonliteral_half_readings.py)

Use the 129 previously constructed native anchors \(g_i=a_i+Xb_i\) of energy six. Each \(a_i\) has lower-field energy four and \(b_i=1-Y^{d_i}\), with \(Y=X^2\). Keep their existing deterministic generation order. For \(k=1,2,4,8,16\) construct one halfword bank containing all \(a_i\) and both signed sums \(a_i\pm a_j\) over \(i<j\) in the first \(k\) anchors. Retain a sum only if its energy is at least four. Each retained halfword comes from a genuine native word: for a sum use \(g_i\pm g_j\). These full sources have even energy since the two original energies are six. They are nonzero because their retained halfword is nonzero. The independent native first-shell certificate therefore puts them strictly above the minimum five. The replay checks directly that every halfword in the tested banks has energy from four through 14.

Use this same higher-energy bank in **both** physical slots, with independent donors and independent signed rotations per slot per site. The 64th-power class of a nonzero reading enumerates its entire rotation orbit without writing the 64 labels. For each of the 41,729 physical lower words through energy three, compute its 32-site membership mask. After the requested minimum number of sites, bucket records by the physical native-site value; only pair budgets of sum at most five. A pair survives only when the intersection of its two masks has the required size. Test the actual original word, its energy and its native congruence.

For \(\gamma=3\) in Theorem B(a), five absolute lower-field readings cover the true cap three because \(70657^{10}>27^{32}\). Six suffice even at cap five by \(70657^{12}>45^{32}\). The finite computation runs the exact union of all these site choices on the stated physical grades using the masks. Its first successful donor prefix stops the doubling search. The baseline input construction, derivation of the field-radius criterion, native oracle and limits of small-grade enumeration are given in the companion proof. [Separate half-reading selector](NATIVE_SEPARATE_HALF_READINGS.md)

| Prefix \(k\) | Candidate half templates | Literal values per site | Retained physical halves | Native joins checked | Words passing five common sites |
|---:|---:|---:|---:|---:|---:|
| 1 | 129 | 1,024 to 7,936 | 6,080 | 512 | 0 |
| 2 | 131 | 1,088 to 8,000 | 6,336 | 640 | 0 |
| 4 | 141 | 1,408 to 8,640 | 8,000 | 768 | 0 |
| 8 | 185 | 2,433 to 11,072 | 17,088 | 1,280 | 0 |
| 16 | 369 | 4,865 to 20,288 | 38,848 | 1,792 | 512 |

The larger six-site threshold on the final bank retained 36,032 halves, checked 1,792 native joins, and returned 256 words in two orbits. The full physical catalog and its modular readings were built once and reused across the five banks and this final control. The program then independently enumerated the original first shell, confirmed the minimum five and identified the four returned orbits among its 21. No prior list of ground words, winning sites or successful donor indices was supplied to the join.

For example the returned \(f=-1-X^9+X^{26}+X^{37}-X^{61}\) meets the common sites with upper exponents \(3,7,13,15,37,63\); each stands for the pair \(\pm\omega^e\). On these six sites the maximum number met by any single bank template is one for \(a\), and also one for \(b\), even allowing different rotations at every site. Over the four priced orbits the corresponding maxima on their full common-site sets are \((1,1),(1,1),(1,2),(1,1)\). Across all four orbits, no single template serves both lanes at any common site. This compares donor identities across lanes in addition to the separate maxima. Their physical halfwords all have energy two or three, so no bank template can be one of them even as an integral signed rotation.

The doubled heavy-bank rule was explored on this previously studied instance. Its small-grade certificates do not bound the number of affordable halfwords at growing energy, nor establish general donor coverage.

Using independent sites and transferring the native reading after one component is recovered reaches every minimizing orbit on this instance. The same rule also reaches a minimizing orbit on three additional primes. [Independent-site guarantee and counts](INDEPENDENT_NATIVE_HALF_SITES.md)

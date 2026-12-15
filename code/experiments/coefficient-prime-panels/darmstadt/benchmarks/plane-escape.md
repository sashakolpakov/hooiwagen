# Correcting a fixed affine target outside the packet planes

The exact packet-plane certificates rule out board-qualified words in a finite family of planes. To search outside them, we combined two genuine signed unit lifts at different coefficient sites and tried two corrections of the **same original target**. One subtracts rows of the pure 128-dimensional child. The other subtracts rows of the frozen real-rank-256 Gaussian section. At rank 1024 that section lies in the board-empty head-zero plane, so new sites can move the affine target out of it. The rank-512 control uses a different working section and two sites on its formerly unused track 2. [Plane certificate](native_plane.py) · [Frozen working sections](native-bkz.md)

| Rank | Targets improved | Best squared grade, pure child | Best squared grade, working section | Best-to-best gain | Working best / standing grade | Wall / CPU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 10/10 | 138157028945310741654964290 | 1995432850448994019 | 69,236,621× | 38.17× | 2.00 / 0.31 s |
| 1024 | 36/36 | 162577544299640550878203212357760710210582592510927 | 290892314085850047165336997825499153982650 | 558,892,540× | 88,719.14× | 8.92 / 1.33 s |

At rank 1024 the winning target uses tracks 4 and 5, relative shift 31 and opposite signs. On that particular target the working section improved the pure correction’s squared grade by **1,125,486,162×**. Every working-section output passed the exact test for lying outside all root translates of the reference planes. The standing challenge words remain shorter. Times start from cached inputs and existing bases. They include up to three nearest-plane sweeps, exact physical repricing, and the tests on the two winners. The additional test on every working output has its own timing in each receipt. [Rank 512 record](plane-escape-512.json.gz) · [Rank 1024 record](plane-escape-1024.json.gz)

From this directory, run the following commands with python-flint. They reconstruct the saved winners and the pure correction on the winning working-section target directly from integer coefficients. They verify original membership, squared grades, and noncontainment. Add the option `--repeat` with NumPy and SciPy installed to reproduce the complete finite table using QR proposals and exact integer repricing. [Verifier](plane_escape.py)

    python3 plane_escape.py 512 --cache /tmp/darmstadt-hnf
    python3 plane_escape.py 1024 --cache /tmp/darmstadt-hnf

For the noncontainment test, let \(s=n/128\) and \(E=\mathbb Q[X^s]\). Outside head \(j\), a word in \(E X^j+E X^k p\) has packets proportional over \(E\) to the corresponding packets of \(X^k p\). The verifier tests all two-by-two minors exactly in \(\mathbb Z[Y]/(Y^{128}+1)\). The choices \(0\le k,j<s\) cover all signed root rotations because \(X^s\) is a unit of \(E\).

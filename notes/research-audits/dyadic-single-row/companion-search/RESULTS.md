# Exact shortest-vector certificates from a public graph row

The selector received the degree, modulus and graph row. The positive examples come from the family in the proof. All arithmetic used integer coefficients. [Protocol](PROTOCOL.md) · [Proof](../COMPANION_GRAPH_OPTIMIZATION.md) · [Code](../../../../code/research-audits/dyadic-single-row/companion-search/check.py) · [Exact output and row hashes](../../../../code/research-audits/dyadic-single-row/companion-search/results.json)

| Degree | Modulus | Certified squared minimum | Number of shortest vectors |
|---:|---:|---:|---:|
| 8,192 | 4,194,304 | 1,572,872 | 16,384 |
| 16,384 | 16,777,216 | 6,291,468 | 32,768 |
| 32,768 | 67,108,864 | 25,165,844 | 65,536 |
| 65,536 | 268,435,456 | 100,663,332 | 131,072 |

Each row passed two checks. The determinant bound confined every affordable word to the selected field line. A perturbation bound on its generator proved that its signed rotations exhaust the first shell. The code then compared that generator with the pair used to construct the example.

For the degree-four control with modulus 16, the proposed word had squared norm 100 and both checks declined. A separate exhaustive calculation priced all 65,536 first-track residues and found minimum 18, attained by 16 signed words. None lay on the selected line.

The exponential count of cheaper words under sparse-coordinate ordering is an asymptotic proof. The runs measure the direct reconstruction on specified inputs. Running `python3 -B check.py` with python-flint 0.9 reproduces the JSON.

# Organizer download catalog

The 17 December 2026 capture records the 243 dimensions linked in the organizer’s download menu. Each row of [dimensions.csv](dimensions.csv) gives a dimension and the corresponding archive URL. Each row of [indices.csv](indices.csv) gives the dimension, cyclotomic index, seed and original member name of a sample in that archive. The organizer also accepts generated instances with other integer seeds. [Challenge rules and downloads](https://www.latticechallenge.org/ideallattice-challenge/index.php)

The capture retains the [organizer page](index.html.gz) and the [ZIP central directories](zip-directories.json.gz). The parser reads actual hyperlinks, excluding four older links inside an HTML comment. The central directories identify the samples without storing their matrices a second time.

Run `python3 -B catalog.py` here to regenerate both tables in memory and compare them byte for byte with the committed CSVs. Run `python3 -B catalog.py --refresh` to fetch fresh metadata. [Whole-list assessment](../WHOLE-LIST.md)

The [generator receipts](generated-inputs.csv) pin original inputs returned by the
organizer outside the menu and captured halls. The `hall_scope` value
`online_verified` identifies directly downloaded specimens used in the strict
review queue. Run `python3 -I -B generated_inputs.py` to compare the hashes and
signed records offline. Its `--refresh` option repeats the generator requests
and preserves the existing review scopes.
[Generator-only results](../GENERATOR-ONLY.csv)

To authenticate specific archived inputs, run the following from this directory.
The example checks index 8, seeds 2 and 3.

```sh
python3 -I -B generated_inputs.py --verify-online 8 2 --verify-online 8 3
python3 -B ../registry.py rebuild
```

The first command requests only the named inputs. It updates their receipt
times and marks them `online_verified` after all requested files match the
stored originals byte for byte and all archived signed records pass verification.
The second command applies the existing acquisition reviews and Hall rules.
Each dimension retains at most one pending entry per hall.

# Organizer download catalog

The 17 December 2026 capture records the 243 dimensions linked in the organizer’s download menu. Each row of [dimensions.csv](dimensions.csv) gives a dimension and the corresponding archive URL. Each row of [indices.csv](indices.csv) gives the dimension, cyclotomic index, seed and original member name of a sample in that archive. The organizer also accepts generated instances with other integer seeds. [Challenge rules and downloads](https://www.latticechallenge.org/ideallattice-challenge/index.php)

The capture retains the [organizer page](index.html.gz) and the [ZIP central directories](zip-directories.json.gz). The parser reads actual hyperlinks, excluding four older links inside an HTML comment. The central directories identify the samples without storing their matrices a second time.

Run `python3 -B catalog.py` here to regenerate both tables in memory and compare them byte for byte with the committed CSVs. Run `python3 -B catalog.py --refresh` to fetch fresh metadata. [Whole-list assessment](../WHOLE-LIST.md)

The separate [generator receipts](generated-inputs.csv) pin 12 inputs returned by the organizer at five dimensions outside the menu and captured halls. Run `python3 -I -B generated_inputs.py` to compare the hashes and signed records offline. Its `--refresh` option repeats only the generator requests. [Generator-only results](../GENERATOR-ONLY.csv)

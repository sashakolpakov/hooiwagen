"""Verify the three rank-256 public words used in the December 15 comparison."""
import argparse
import hashlib
import itertools
import json
import math
import re
import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin
from urllib.request import urlopen

from flint import fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cofactors import original_prime

TABLE = "https://www.latticechallenge.org/ideallattice-challenge/alphasvphalloffame.php"
# Table positions change when new submissions arrive. Match the instance, credit and
# displayed norm, then require this digest of the actual signed coefficients.
RECORDS = {
    ("Niharika Gauraha", "2026-12-15", 24519): (
        601161490, "bc7a2961fb3cf5a6d227ded350616f27a03ce3087e3953d20d6c013f1feacdee"),
    ("Niharika Gauraha", "2026-12-15", 25596): (
        655135883, "bad50b8aaef8c5bc453ddfbb0a4d2e18610ead9885dc206584510d99061bfb60"),
    ("Huiwen Jia", "2021-04-6", 27038): (
        731054363, "1831e363eea2ade851129c0a0e414e515cf04aea46e9ecc2dc70787f51e9c5ca"),
}


class Standings(HTMLParser):
    def __init__(self):
        super().__init__()
        self.entries = {}
        self.row = []
        self.cell = None
        self.link = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row = []
            self.link = None
        if tag == "td":
            self.cell = []
        if tag == "a" and self.cell is not None:
            handler = dict(attrs).get("onclick", "")
            link = re.search(r"window\.open\('(solution\.php\?[^']+)'", handler)
            if link:
                self.link = urljoin(TABLE, link[1])

    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)

    def handle_endtag(self, tag):
        if tag == "td" and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        if tag == "tr" and len(self.row) >= 9 and self.row[1:4] == ["256", "512", "0"]:
            key = (self.row[5], self.row[8], int(self.row[4]))
            if key in RECORDS and self.link:
                self.entries[key] = self.link


def trial_factors(indices, limit):
    """Return every prime power dividing the given indices up to a rational prime limit."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, math.isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p)//p + 1)
    remaining = indices.copy()
    factors = {grade: {} for grade in indices}
    for p in range(2, limit + 1):
        if sieve[p]:
            for grade, index in remaining.items():
                exponent = 0
                while index % p == 0:
                    exponent += 1
                    index //= p
                if exponent:
                    remaining[grade] = index
                    factors[grade][p] = exponent
    return dict(inclusive_limit=limit, prime_count=sum(sieve), factors=factors, remaining=remaining)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path, help="official seed-zero HNF")
    parser.add_argument("--save-dir", type=Path, help="save authenticated coordinates for section searches")
    parser.add_argument("--trial-factor-limit", type=int, help="trial-divide all three rotation indices through this rational prime limit")
    args = parser.parse_args()
    if args.trial_factor_limit is not None and args.trial_factor_limit < 2:
        parser.error("--trial-factor-limit must be at least two")
    if args.save_dir:
        args.save_dir.mkdir(parents=True, exist_ok=True)
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    index, root = original_prime(args.instance)
    powers = [pow(root, i, index) for i in range(256)]
    phi = fmpz_poly([1] + [0] * 255 + [1])
    table = Standings()
    with urlopen(TABLE, timeout=60) as response:
        table.feed(response.read().decode("latin-1"))
    if table.entries.keys() != RECORDS.keys():
        raise ValueError("Missing dated submission in the official table")
    reports = []
    indices = []
    for key, (grade, digest) in RECORDS.items():
        with urlopen(table.entries[key], timeout=60) as response:
            page = response.read().decode("latin-1")
        matches = re.findall(r"\[\s*(?:[-+]?\d+\s+){255}[-+]?\d+\s*\]", page)
        if len(matches) != 1:
            raise ValueError(f"Missing coefficient vector for {key}")
        word = list(map(int, re.findall(r"-?\d+", matches[0])))
        encoded = json.dumps(word, separators=(",", ":")).encode()
        assert hashlib.sha256(encoded).hexdigest() == digest
        assert sum(x*x for x in word) == grade
        assert sum(x*y for x, y in zip(word, powers)) % index == 0
        # The 256 signed cyclic shifts span (word). Its index in I is |N(word)|/[R:I].
        norm = abs(int(phi.resultant(fmpz_poly(word))))
        cofactor, remainder = divmod(norm, index)
        assert remainder == 0 and cofactor > 0
        if args.save_dir:
            (args.save_dir / f"word-{grade}.json").write_bytes(encoded + b"\n")
        indices.append(cofactor)
        reports.append(dict(author=key[0], date=key[1], squared_norm=grade,
                            vector_sha256=digest, cyclic_index_bits=cofactor.bit_length()))
    assert all(math.gcd(a, b) == 1 for a, b in itertools.combinations(indices, 2))
    result = dict(verified=reports, pairwise_coprime_indices=True)
    if args.trial_factor_limit is not None:
        by_grade = {row["squared_norm"]: index for row, index in zip(reports, indices)}
        result["rotation_indices"] = by_grade
        result["trial_division"] = trial_factors(by_grade, args.trial_factor_limit)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

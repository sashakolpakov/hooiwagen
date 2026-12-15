"""Acquire the official rank-128 HNF and two dated signed words from the challenge halls."""
import argparse
import hashlib
import html
import io
import json
from math import gcd
import re
from pathlib import Path
from urllib.parse import urljoin
from urllib.request import urlopen
from zipfile import ZipFile

SITE = "https://www.latticechallenge.org/ideallattice-challenge/"
ARCHIVE = SITE + "download/ideallatticedim128.zip"
MEMBER = "ideallatticedim128index256seed0.txt"
HNF_SHA256 = "3eb868c277a23481ab377022b66f3773ac9e61b143230db5eabeabc5e25e62ff"
SVP_AUTHORS = "Tsukasa Ishiguro, Shinsaku Kiyomoto, Yutaka Miyake, Tsuyoshi Takagi"
# Word digests include the final newline after compact JSON.
DENG_SHA256 = "f5ef183cc39decad4bba0f2acb8c4eb728bccbaa6dc9b782592aabf2d957658c"
SVP_SHA256 = "afaf3f8bdc2b7ff4f42612603b5014cefa1370b3f479e6f66adf3b902cac16a1"


def download(url):
    with urlopen(url, timeout=90) as response:
        return response.read()


def submission_url(hall, author, date, displayed_norm):
    # Numerical solution IDs can change when the standings change.
    standings = SITE + hall + ".php"
    page = html.unescape(download(standings).decode("latin-1"))
    matches = []
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr\s*>", page, re.I | re.S):
        cells = re.findall(r"<td\b[^>]*>(.*?)</td\s*>", row, re.I | re.S)
        text = [re.sub(r"<[^>]+>", "", cell).strip() for cell in cells]
        if (len(text) < 9 or text[1:6] != ["128", "256", "0", str(displayed_norm), author]
                or text[8] != date):
            continue
        match = re.search(r"window\.open\('(solution\.php\?id=\d+&filename=" + hall + r"\.txt)'", cells[6])
        if match:
            matches.append(urljoin(standings, match[1]))
    if len(matches) != 1:
        raise ValueError(f"Could not identify the {date} entry by {author} in {hall}")
    return matches[0]


def write_checked(path, data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Unexpected contents for {path.name}")
    if path.exists():
        if path.read_bytes() != data:
            raise FileExistsError(path)
    else:
        path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--archive", type=Path, help="use a local copy of the official ZIP")
    parser.add_argument("--solution-html", type=Path, help="use a saved copy of Deng's Approx-SVP solution page")
    parser.add_argument("--svp-solution-html", type=Path, help="use a saved copy of the 2013 SVP solution page")
    parser.add_argument("--verify-span", action="store_true",
                        help="use python-flint to verify that the two rotation lattices generate the full ideal")
    args = parser.parse_args()
    archive = args.archive.read_bytes() if args.archive else download(ARCHIVE)
    with ZipFile(io.BytesIO(archive)) as zf:
        hnf = zf.read(MEMBER)
    if hashlib.sha256(hnf).hexdigest() != HNF_SHA256:
        raise ValueError("Official input differs from the benchmark")
    lines = hnf.splitlines()
    index = int(re.findall(rb"-?\d+", lines[0])[0])
    root = -int(re.findall(rb"-?\d+", lines[1])[0]) % index
    if pow(root, 128, index) != index - 1:
        raise ValueError("Unexpected evaluation root")
    powers = [pow(root, j, index) for j in range(128)]
    args.destination.mkdir(parents=True, exist_ok=True)
    write_checked(args.destination / MEMBER, hnf, HNF_SHA256)
    records = [
        ("alphasvphalloffame", "Xixuan Deng", "2023-04-11", 3782, 14_303_762, DENG_SHA256, args.solution_html),
        ("svphalloffame", SVP_AUTHORS, "2013-04-11", 2959, 8_757_825, SVP_SHA256, args.svp_solution_html),
    ]
    words = []
    for hall, authors, date, displayed, grade, digest, page_file in records:
        page = page_file.read_bytes() if page_file else download(submission_url(hall, authors, date, displayed))
        blocks = re.findall(rb"\[\s*(?:[-+]?\d+\s+){127}[-+]?\d+\s*\]", page)
        if len(blocks) != 1:
            raise ValueError(f"Expected one signed 128-coordinate vector in {hall}")
        word = list(map(int, re.findall(rb"[-+]?\d+", blocks[0])))
        if sum(a*a for a in word) != grade or sum(a*b for a, b in zip(word, powers)) % index:
            raise ValueError(f"The {hall} word failed the original norm or membership check")
        raw_word = (json.dumps(word, separators=(",", ":")) + "\n").encode()
        write_checked(args.destination / f"word-{grade}.json", raw_word, digest)
        words.append(word)
        print(f"Verified {authors}, {date}, squared norm {grade:,}.")
    if args.verify_span:
        from flint import fmpz_poly

        phi = fmpz_poly([1] + [0]*127 + [1])
        indices = []
        for word in words:
            norm = abs(int(phi.resultant(fmpz_poly(word))))
            cofactor, remainder = divmod(norm, index)
            if remainder or cofactor < 1:
                raise ValueError("Invalid index of the rotation lattice")
            indices.append(cofactor)
        if gcd(*indices) != 1:
            raise ValueError("The two rotation-lattice indices must be coprime for this certificate")
        print(f"Rotation-lattice indices {indices[0]} and {indices[1]} have gcd one.")


if __name__ == "__main__":
    main()

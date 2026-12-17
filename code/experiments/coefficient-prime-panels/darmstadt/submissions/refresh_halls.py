"""Refresh the local standings registry from the two public ideal-lattice halls."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import sqlite3
import time
from contextlib import closing
from http.client import HTTPException
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

from verification import digest, parse_vector

ROOT = Path(__file__).resolve().parent
BASE = 'https://www.latticechallenge.org/ideallattice-challenge/'
HALLS = [('SVP', 'svphalloffame', 'hall.html'), ('Approx', 'alphasvphalloffame', 'alpha.html')]
HEADINGS = ['Position', 'Dimension', 'Index', 'Seed', 'Euclidean norm',
            'Contestant', 'Solution', 'Using Ideal Structure', 'Subm. Date']


def get(url):
    request = Request(url, headers={'User-Agent': 'Hooiwagen standings reader'})
    with urlopen(request, timeout=30) as response:
        return response.read(), response.headers.get_content_charset()


class HallTable(HTMLParser):
    """Read the single standings table and its solution links in HTML order."""

    def __init__(self):
        super().__init__()
        self.inside = False
        self.completed_tables = 0
        self.cells = None
        self.text = None
        self.link = None
        self.rows = []

    def handle_starttag(self, tag, attrs):
        if tag == 'table':
            self.inside = True
        if not self.inside:
            return
        if tag == 'tr':
            self.cells, self.link = [], None
        elif self.cells is not None and tag in ('th', 'td'):
            self.text = []
        elif self.text is not None and tag == 'a' and len(self.cells) == 6:
            callback = dict(attrs).get('onclick', '')
            match = re.search(r"""window\.open\(\s*(['"])(.*?)\1""", callback)
            if match:
                self.link = match.group(2)

    def handle_data(self, text):
        if self.text is not None and text.strip():
            self.text.append(text.strip())

    def handle_endtag(self, tag):
        if tag in ('th', 'td') and self.text is not None:
            self.cells.append(' '.join(self.text))
            self.text = None
        elif tag == 'tr' and self.cells is not None:
            self.rows.append((self.cells, self.link))
            self.cells = None
        elif tag == 'table' and self.inside:
            if self.cells is not None:
                raise ValueError('incomplete row in standings table')
            self.completed_tables += 1
            self.inside = False


def hall_rows(raw, charset, track, basename):
    # The organizer specifies its encoding in a meta element on both hall pages.
    declared = re.search(rb"""<meta\b[^>]*?charset\s*=\s*["']?([\w.-]+)""",
                         raw[:4096], re.IGNORECASE)
    document_encoding = declared[1].decode('ascii') if declared else None
    try:
        html = raw.decode(charset or document_encoding or 'utf-8')
    except (UnicodeDecodeError, LookupError):
        if not charset or not document_encoding:
            raise
        html = raw.decode(document_encoding)
    table = HallTable()
    table.feed(html)
    table.close()
    if (table.inside or table.completed_tables != 1 or len(table.rows) < 2
            or table.rows[0][0] != HEADINGS):
        raise ValueError(f'{track}: missing or unrecognized standings table')
    result = []
    for expected, (fields, link) in enumerate(table.rows[1:], start=1):
        if len(fields) != len(HEADINGS):
            raise ValueError(f'{track} position {expected}: expected nine columns')
        position, rank, conductor, seed, score = map(int, fields[:5])
        if position != expected or rank < 1 or conductor < 1 or seed < 0 or score <= 0:
            raise ValueError(f'{track} position {expected}: invalid posting coordinates')
        if link != f'solution.php?id={position}&filename={basename}.txt':
            raise ValueError(f'{track} position {position}: unexpected public solution link {link!r}')
        result.append(dict(track=track, position=position, rank=rank, conductor=conductor,
                           seed=seed, score=score, contestant=fields[5], structure=fields[7],
                           submitted=fields[8], solution=BASE+link))
    return result


def price(row, folder, fetch):
    raw, _ = fetch(row['solution'])
    where = f"{row['track']} position {row['position']}"
    try:
        word = parse_vector(raw.decode('ascii'))
    except ValueError as exc:
        raise ValueError(f'{where}: invalid signed coefficient payload') from exc
    q = sum(x*x for x in word)
    nearest = (math.isqrt(4*q) + 1) // 2
    if len(word) != row['rank'] or nearest != row['score']:
        raise ValueError(f"{where}: observed {len(word)} coordinates and display {nearest}, "
                         f"table gives {row['rank']} and {row['score']}")
    path = folder / f"{row['track']}-{row['position']}.gz"
    path.write_bytes(gzip.compress(raw, mtime=0))
    return dict(row, raw_q=q, nearest=nearest, score_consistent=True,
                payload_sha256=digest(raw), word=word)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=1, ensure_ascii=False) + '\n', encoding='utf-8')


def capture(folder, fetch=get):
    """Write sync-standings input into a fresh folder, failing if either hall changes."""
    payloads = folder/'public-vectors'
    payloads.mkdir()
    snapshots, rows = {}, []
    for track, basename, name in HALLS:
        url = BASE + basename + '.php'
        raw, charset = fetch(url)
        observed = datetime.now(timezone.utc).isoformat()
        rows.extend(hall_rows(raw, charset, track, basename))
        snapshots[track] = dict(sha256=digest(raw), url=url, saved_utc=observed)
        (folder/name).write_bytes(raw)
    with ThreadPoolExecutor(max_workers=4) as pool:
        priced = list(pool.map(lambda row: price(row, payloads, fetch), rows))
    peers = defaultdict(list)
    for row in priced:
        peers[(row['track'], row['rank'], row['conductor'], row['seed'])].append(row)
    for group in peers.values():
        best_score = min(x['score'] for x in group)
        best_q = min(x['raw_q'] for x in group)
        for row in group:
            row['display_shared_rows'] = [x['position'] for x in group
                                          if x is not row and x['score'] == row['score']]
            row['leading_display'], row['leading_raw_q'] = best_score, best_q
    for track, snap in snapshots.items():
        raw, _ = fetch(snap['url'])
        if digest(raw) != snap['sha256']:
            raise ValueError(f'{track}: hall changed during collection; retry the refresh')
    write_json(folder/'snapshots.json', snapshots)
    write_json(folder/'priced.json', priced)
    return len(priced)


def pages_unchanged(store, fetch=get):
    database = store / 'entries.sqlite3'
    if not database.is_file():
        return False
    with closing(sqlite3.connect(database.resolve().as_uri() + '?mode=ro', uri=True)) as db:
        saved = dict(db.execute("""SELECT DISTINCT p.hall_url, p.hall_sha
            FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)"""))
    for _, basename, _ in HALLS:
        url = BASE + basename + '.php'
        if url not in saved or digest(fetch(url)[0]) != saved[url]:
            return False
    return True


def refresh(args):
    with TemporaryDirectory(prefix='hooiwagen-halls-') as tmp:
        folder = Path(tmp)
        count = capture(folder)
        print(f'Checked {count} signed postings across both halls.', flush=True)
        if not args.check_only:
            command = [sys.executable, str(ROOT/'registry.py'), '--store',
                       str(args.store.resolve()), 'sync-standings', str(folder)]
            if args.fixture_dir:
                command.extend(['--fixture-dir', str(args.fixture_dir.resolve())])
            subprocess.run(command, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--store', type=Path, default=ROOT, help='local registry directory')
    parser.add_argument('--fixture-dir', type=Path, help='official HNFs for inputs new to the archive')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check-only', action='store_true',
                      help='verify a fresh public capture without importing it')
    mode.add_argument('--watch-interval', type=int, metavar='SECONDS',
                      help='check the two public tables periodically and import changed standings')
    args = parser.parse_args()
    if args.watch_interval is None:
        refresh(args)
        return
    if args.watch_interval <= 0:
        parser.error('--watch-interval must be positive')
    while True:
        try:
            if not pages_unchanged(args.store):
                refresh(args)
        except (HTTPException, OSError, ValueError, sqlite3.Error, subprocess.CalledProcessError) as exc:
            print(f'Standings update pending: {exc}', file=sys.stderr, flush=True)
        time.sleep(args.watch_interval)


if __name__ == '__main__':
    main()

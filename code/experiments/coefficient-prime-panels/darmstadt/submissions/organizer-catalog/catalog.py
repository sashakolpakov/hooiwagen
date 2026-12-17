"""Rebuild or verify the offered dimension/index tables from organizer metadata."""
import argparse
import base64
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from html.parser import HTMLParser
import io
import json
from pathlib import Path
import re
import tempfile
import time
from urllib.parse import urljoin
from urllib.request import Request, urlopen
from zipfile import BadZipFile, ZipFile

HERE = Path(__file__).resolve().parent
PAGE = 'https://www.latticechallenge.org/ideallattice-challenge/index.php'
ARCHIVE = re.compile(r'download/ideallatticedim(\d+)\.zip')
MEMBER = re.compile(r'ideallatticedim(\d+)index(\d+)seed(-?\d+)\.txt')


class DownloadLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.urls = {}

    def handle_starttag(self, tag, attrs):
        if tag != 'a':
            return
        href = dict(attrs).get('href') or ''
        match = ARCHIVE.fullmatch(href)
        if match:
            self.urls[int(match[1])] = urljoin(PAGE, href)


def links(html):
    parser = DownloadLinks()
    parser.feed(html.decode('utf-8'))
    parser.close()
    if not parser.urls:
        raise ValueError('No organizer archive links found')
    return dict(sorted(parser.urls.items()))


def get_directory(item):
    rank, url = item
    for attempt in range(3):
        try:
            req = Request(url, headers={'Range': 'bytes=-65536', 'Accept-Encoding': 'identity'})
            with urlopen(req, timeout=45) as response:
                # Some servers return the complete archive even for a suffix request.
                tail = deque(maxlen=16)
                size = 0
                for block in iter(lambda: response.read(65536), b''):
                    tail.append(block)
                    size += len(block)
                expected = response.headers.get('Content-Length')
                if expected is not None and size != int(expected):
                    raise ValueError(f'Incomplete response at rank {rank}')
            buf = b''.join(tail)
            with ZipFile(io.BytesIO(buf)) as archive:
                offset = archive.start_dir
                if offset < 0 or not buf[offset:].startswith(b'PK\x01\x02'):
                    raise ValueError(f'Incomplete central directory at rank {rank}')
            return str(rank), base64.b64encode(buf[offset:]).decode('ascii')
        except (BadZipFile, OSError, ValueError) as exc:
            if attempt == 2:
                raise RuntimeError(f'Could not read archive directory for rank {rank}') from exc
            time.sleep(attempt + 1)


def table(header, records):
    output = io.StringIO(newline='')
    writer = csv.writer(output, lineterminator='\n')
    writer.writerow(header)
    writer.writerows(records)
    return output.getvalue().encode('utf-8')


def render(html, directories):
    offered = links(html)
    if set(directories) != {str(rank) for rank in offered}:
        raise ValueError('Captured archives and linked ranks disagree')
    rows = []
    for rank in offered:
        data = base64.b64decode(directories[str(rank)], validate=True)
        fixtures = {}
        with ZipFile(io.BytesIO(data)) as archive:
            for info in archive.infolist():
                match = MEMBER.fullmatch(info.filename.rsplit('/', 1)[-1])
                if not match or info.filename.startswith('__MACOSX/'):
                    continue
                dim, idx, seed = map(int, match.groups())
                if dim != rank or (idx, seed) in fixtures:
                    raise ValueError(f'Inconsistent archive member {info.filename!r}')
                fixtures[idx, seed] = info.filename
        if not fixtures:
            raise ValueError(f'No challenge member in the rank {rank} archive')
        for (idx, seed), name in sorted(fixtures.items()):
            rows.append((rank, idx, seed, name))
    return {'dimensions.csv': table(['rank', 'archive_url'], offered.items()),
            'indices.csv': table(['rank', 'idx', 'seed', 'member'], rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh', action='store_true', help='capture current official archive directories')
    args = parser.parse_args()
    if args.refresh:
        with urlopen(PAGE, timeout=30) as response:
            html = response.read()
        with ThreadPoolExecutor(max_workers=4) as pool:
            directories = dict(pool.map(get_directory, links(html).items()))
    else:
        html = gzip.decompress((HERE / 'index.html.gz').read_bytes())
        directories = json.loads(gzip.decompress((HERE / 'zip-directories.json.gz').read_bytes()))
    outputs = render(html, directories)
    if args.refresh:
        encoded = (json.dumps(directories, sort_keys=True, separators=(',', ':')) + '\n').encode()
        outputs['index.html.gz'] = gzip.compress(html, mtime=0)
        outputs['zip-directories.json.gz'] = gzip.compress(encoded, mtime=0)
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            for name, data in outputs.items():
                (Path(tmp) / name).write_bytes(data)
            for name in outputs:
                (Path(tmp) / name).replace(HERE / name)
    else:
        for name, data in outputs.items():
            if (HERE / name).read_bytes() != data:
                raise ValueError(f'{name} differs from the archived source')
    for name in ('dimensions.csv', 'indices.csv'):
        data = outputs[name]
        print(f'{name}: {len(data.splitlines())-1} rows, sha256 {hashlib.sha256(data).hexdigest()}')


if __name__ == '__main__':
    main()

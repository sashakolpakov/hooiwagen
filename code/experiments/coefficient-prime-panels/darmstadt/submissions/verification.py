"""Exact checks for the organizer's row-HNF wire format."""
from dataclasses import dataclass
from functools import lru_cache
import gzip
import hashlib
import re
import sys
import zlib

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def wire_bytes(path):
    data = path.read_bytes()
    if not data.startswith(b'\x1f\x8b'):
        return data
    try:
        return gzip.decompress(data)
    except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise ValueError(f'incomplete or invalid gzip file: {path}') from exc


def integers(line):
    return [int(token) for token in line.split()]


def vector_text(word):
    if not word or any(type(x) is not int for x in word):
        raise ValueError("expected a nonempty list of integer coordinates")
    return '[' + ' '.join(map(str, word)) + ']\n'


def parse_vector(text):
    s = text.strip()
    if not re.fullmatch(r'\[\s*[+-]?\d+(?:\s+[+-]?\d+)*\s*\]', s):
        raise ValueError('expected one bracketed, space-separated vector')
    return integers(s[1:-1])


@lru_cache(None)
def cyclotomic(index):
    if index < 1:
        raise ValueError('invalid index')
    a = [-1] + [0] * (index - 1) + [1]
    for d in range(1, index):
        if index % d:
            continue
        b = cyclotomic(d)
        quotient = [0] * (len(a) - len(b) + 1)
        for j in reversed(range(len(quotient))):
            q = quotient[j] = a[j + len(b) - 1]
            if q:
                for i, coeff in enumerate(b):
                    a[i+j] -= q * coeff
        if any(a):
            raise ValueError('cyclotomic division failed')
        a = quotient
    return tuple(a)


def integer_root(value, degree):
    x = 1 << ((value.bit_length() + degree - 1) // degree)
    while True:
        y = ((degree - 1) * x + value // x ** (degree - 1)) // degree
        if y >= x:
            return x
        x = y


@dataclass(frozen=True)
class Basis:
    rank: int
    index: int
    seed: int
    sha: str
    column: tuple
    cutoff: int

    @classmethod
    def read(cls, raw):
        lines = raw.strip().splitlines()
        if len(lines) < 4:
            raise ValueError('incomplete organizer matrix or footer')
        n, index, seed = integers(lines[-2])
        if n < 1 or len(lines) != n+3 or lines[-3].strip() != b']':
            raise ValueError('incomplete organizer matrix or footer')
        poly = parse_vector(lines[-1].decode('ascii'))
        if len(poly) != n+1 or tuple(poly) != cyclotomic(index):
            raise ValueError('wrong cyclotomic polynomial or dimension')
        column = []
        for j, line in enumerate(lines[:n]):
            start = b'[[' if j == 0 else b'['
            line = line.strip()
            if not line.startswith(start) or not line.endswith(b']'):
                raise ValueError(f'malformed organizer row {j}')
            row = integers(line[len(start):-1])
            if len(row) != n or any(row[k] != int(k == j) for k in range(1,n)):
                raise ValueError(f'wrong HNF tail in row {j}')
            column.append(row[0])
        p = column[0]
        if p <= 1 or any(not 0 <= v < p for v in column[1:]):
            raise ValueError('invalid HNF first column')
        if n > 1:
            root = -column[1] % p
            power = root
            for v in column[1:]:
                if (v + power) % p:
                    raise ValueError('HNF disagrees with evaluation site')
                power = power * root % p
            value = 0
            for coeff in reversed(poly):
                value = (value * root + coeff) % p
            if value:
                raise ValueError('evaluation site fails cyclotomic polynomial')
        cutoff = integer_root(n**(2*n) * p**2 - 1, n)
        return cls(n,index,seed,digest(raw),tuple(column),cutoff)

    def verify(self, word, claimed=None):
        vector_text(word)
        if len(word) != self.rank or not any(word):
            raise ValueError('wrong dimension or zero vector')
        t0, rem = divmod(word[0] - sum(x*c for x,c in zip(word[1:], self.column[1:])), self.column[0])
        if rem:
            raise ValueError('nonintegral coefficient on the first HNF row')
        q = sum(x*x for x in word)
        if claimed is not None and str(q) != str(claimed):
            raise ValueError(f'claimed q={claimed}, verified q={q}')
        return q,t0

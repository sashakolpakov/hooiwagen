"""One GP extern leaf, with a separately retained exact certificate."""
import argparse
import json
import sys
from random import Random
from four_squares import four_squares

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

parser = argparse.ArgumentParser()
parser.add_argument('value', type=int)
parser.add_argument('--seed', type=int)
parser.add_argument('--record', required=True)
args = parser.parse_args()
answer = four_squares(args.value, None if args.seed is None else Random(args.seed))
with open(args.record, 'x') as handle:
    json.dump(answer, handle, sort_keys=True)
    handle.write('\n')
print('[' + ','.join(map(str, answer['squares'])) + ']')

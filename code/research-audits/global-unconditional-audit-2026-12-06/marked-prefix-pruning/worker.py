import argparse
import json
from pathlib import Path
import sys
import traceback
from backend import atomic_json,prepare,run_search

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
parser=argparse.ArgumentParser()
parser.add_argument('kind',choices=['prepare','search'])
parser.add_argument('fixture',type=int)
parser.add_argument('folder',type=Path)
parser.add_argument('--prepared',type=Path)
parser.add_argument('--mode',type=int)
parser.add_argument('--node-limit',type=int,default=100000)
parser.add_argument('--soft-deadline',type=int)
args=parser.parse_args()
fixture=json.loads((Path(__file__).resolve().parent/'panel.json').read_text())[args.fixture]
try:
    if args.kind=='prepare':prepare(fixture,args.folder)
    else:
        prepared=json.loads(args.prepared.read_text())
        run_search(fixture,prepared,args.folder,args.mode,args.node_limit,args.soft_deadline)
except BaseException:
    atomic_json(args.folder/'failure.json',{'traceback':traceback.format_exc()})
    raise

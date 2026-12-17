"""Optional provenance check against the two full 65,536-row stock exports."""
import hashlib
import json
from pathlib import Path
import struct
import sys
import tarfile

from verify import ARCHIVE, HERE, require

def main(paths):
    require(len(paths)==2, 'pass the uncompressed seed-zero and seed-one stock exports')
    fixture=HERE/'fixtures.tar.gz'
    require(hashlib.sha256(fixture.read_bytes()).hexdigest()==ARCHIVE,'fixture archive SHA-256')
    with tarfile.open(fixture,'r:gz') as tar:
        meta=json.load(tar.extractfile('records.json'))
    receipts=[]
    for seed,path in enumerate(paths):
        bank=Path(path).read_bytes()
        arm=next(a for a in meta['pairs'] if a['fixture']==f'512-{seed}')
        digest=hashlib.sha256(bank).hexdigest()
        require(len(bank)==65536*160 and digest==arm['reemit']['db'], 'literal stock bank')
        matched={}
        for method,item in arm['methods'].items():
            r=item['record']; indices=[r['i'],r['j']]
            extracted=[list(struct.unpack_from('<80h',bank,160*i)) for i in indices]
            require(extracted==item['two_tail_rows'],'indexed signed source rows')
            matched[method]=indices
        receipts.append(dict(seed=seed,bank_bytes=len(bank),bank_sha256=digest,indices_checked=matched))
    print(json.dumps(receipts,indent=2))
if __name__=='__main__':
    main(sys.argv[1:])

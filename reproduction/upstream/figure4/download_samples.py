"""Fetch actual GEO contact files, retain original contacts and audit every cell.

For large processed tar.gz files, the contacts are the first member. Stream until
that member is complete, preserving its unmodified bytes inside a local gzip.
No 3D reconstructions, imputed contacts or ChIP tracks are downloaded this way.
"""
from pathlib import Path
import os
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import shutil
import tarfile
import time
import urllib.request

CODE = Path(__file__).resolve().parent
PROJECT = Path(os.environ.get('SCSTRIPE_BASE', CODE.parent.parent)).resolve()
ROOT = PROJECT / 'data/processed/figure4'
RAW = PROJECT / 'data/raw/figure4'

def process(row):
    for attempt in range(3):
        result = download_sample(row)
        if result["status"] == "complete" or result["error"].startswith("Existing raw source"):
            return result
        if attempt < 2:
            time.sleep(5 * (attempt + 1))
    return result


def download_sample(row):
    acc = row['accession']
    raw = RAW / 'raw_pairs' / (acc + '.pairs.gz')
    region = ROOT / 'chr5_pairs' / (acc + '.tsv.gz')
    audit = ROOT / 'cell_qc' / (acc + '.json')
    if audit.exists() and raw.is_file():
        cached = json.loads(audit.read_text())
        if cached.get('status') == 'complete' and raw.stat().st_size == cached.get('stored_pair_bytes'):
            return cached
        return dict(accession=acc, status='failed', error='Existing raw source fails audit; inspect it without changing it')
    started = time.monotonic()
    try:
        if not raw.exists():
            temp = raw.with_suffix('.gz.part')
            req = urllib.request.Request(row['url'], headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=90) as response:
                if row['kind'] == 'pairs':
                    with temp.open('wb') as out:
                        shutil.copyfileobj(response, out, length=1024 * 1024)
                else:
                    with tarfile.open(fileobj=response, mode='r|gz') as archive:
                        for member in archive:
                            if member.name.endswith(('.allValidPairs.gz','.allValidPairs.txt.gz')):
                                with archive.extractfile(member) as inp, temp.open('wb') as out:
                                    shutil.copyfileobj(inp, out, length=1024 * 1024)
                                break
                            elif member.name.endswith('.allValidPairs.txt'):
                                with archive.extractfile(member) as inp, gzip.open(temp, 'wb', compresslevel=1) as out:
                                    shutil.copyfileobj(inp, out, length=1024 * 1024)
                                break
                        else:
                            raise ValueError('No allValidPairs.txt member in archive')
            # Reject truncated gzip streams before treating a sample as cached.
            with gzip.open(temp, "rb") as check:
                while check.read(1024 * 1024):
                    pass
            temp.replace(raw)
        count = cis5 = 0
        cols = None
        with gzip.open(raw, 'rb') as inp, gzip.open(region.with_suffix('.gz.part'), 'wb', compresslevel=1) as out:
            for line in inp:
                if line.startswith(b'#'):
                    if line.startswith(b'#columns:'):
                        cols = line.split(b':',1)[1].split()
                    continue
                if not line.strip():
                    continue
                count += 1
                # Confirmed GEO pairs format: readID chr1 pos1 chr2 pos2 ...
                if b'\tchr5\t' not in line:
                    continue
                fields = line.split()
                if fields[1] == b'chr5' and fields[3] == b'chr5':
                    out.write(b'chr5\t'+fields[2]+b'\tchr5\t'+fields[4]+b'\n')
                    cis5 += 1
        region.with_suffix('.gz.part').replace(region)
        if cols is not None and cols[:5] != [b'readID',b'chr1',b'pos1',b'chr2',b'pos2']:
            raise ValueError('Unexpected columns: '+str(cols))
        digest = hashlib.sha256()
        with raw.open('rb') as f:
            for b in iter(lambda:f.read(1024*1024),b''):digest.update(b)
        result = dict(row, total_contacts=count, chr5_cis_contacts=cis5,
                      retained=count>=200000, stored_pair_bytes=raw.stat().st_size,
                      stored_pair_sha256=digest.hexdigest(), status='complete',
                      archive_partial_stream=row['kind']=='tar',
                      seconds=round(time.monotonic()-started,2))
        audit.write_text(json.dumps(result,indent=2),encoding='utf-8')
        return result
    except Exception as exc:
        return dict(accession=acc,status='failed',error=str(exc))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--limit',type=int,default=0)
    args=parser.parse_args()
    RAW.joinpath('raw_pairs').mkdir(parents=True, exist_ok=True)
    for folder in ['chr5_pairs','cell_qc']:(ROOT/folder).mkdir(parents=True, exist_ok=True)
    rows=json.loads((CODE/'samples.json').read_text(encoding='utf-8'))
    if args.limit:rows=rows[:args.limit]
    total=len(rows);done=kept=failed=0
    pending=[]
    for row in rows:
        audit=ROOT/'cell_qc'/(row['accession']+'.json')
        raw=RAW/'raw_pairs'/(row['accession']+'.pairs.gz')
        if audit.exists() and raw.is_file():
            cached=json.loads(audit.read_text())
            if cached.get('status')=='complete' and raw.stat().st_size==cached.get('stored_pair_bytes'):
                done+=1;kept+=bool(cached['retained']);continue
        pending.append(row)
    print('Cached complete samples:',done,'pending:',len(pending),flush=True)
    with (ROOT/'download_progress.jsonl').open('a',encoding='utf-8') as log:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures={pool.submit(process,row):row for row in pending}
            for future in concurrent.futures.as_completed(futures):
                result=future.result();done+=1
                kept+=bool(result.get('retained'));failed+=result['status']=='failed'
                log.write(json.dumps(result)+'\n');log.flush()
                print(json.dumps(dict(done=done,total=total,retained=kept,failed=failed,
                                      accession=result['accession'],status=result['status'],
                                      contacts=result.get('total_contacts'),error=result.get('error'))),flush=True)
    print('FINISHED',done,kept,failed,flush=True)
    if failed:
        raise SystemExit(1)

if __name__=='__main__':main()

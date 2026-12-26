#!/usr/bin/env python3
"""Verify all published positive witnesses with the independent auditor."""
from pathlib import Path
import argparse,csv,hashlib,json,subprocess,sys

ROOT=Path(__file__).resolve().parent.parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--deep',action='store_true',help='also enumerate all 16-bit inputs and sample 32-bit inputs')
    args=ap.parse_args()
    with (ROOT/'results_manifest.tsv').open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
    reports=ROOT/'results/verification'; reports.mkdir(parents=True,exist_ok=True)
    failures=0
    for r in rows:
        try:
            for field in ('matrix','circuit'):
                path = ROOT/r[field]
                expected = r[field+'_sha256']
                data = path.read_bytes()
                hashes = {hashlib.sha256(data).hexdigest(),
                          hashlib.sha256(data.replace(b'\r\n', b'\n')).hexdigest(),
                          hashlib.sha256(data.replace(b'\r\n', b'\n').replace(b'\n', b'\r\n')).hexdigest()}
                if expected not in hashes: raise ValueError(field+' hash mismatch')
            report=reports/(r['id']+'.json')
            cmd=[sys.executable,str(ROOT/'scripts/audit_cnot_witness_independent.py'),
                 '--matrix',str(ROOT/r['matrix']),'--layers',str(ROOT/r['circuit']),
                 '--output-mode',r['output_mode'],'--expected-depth',r['depth'],'--expected-cnot',r['CNOT'],
                 '--exhaustive-limit','16' if args.deep else '0','--random-vectors','4096' if args.deep else '0',
                 '--json-out',str(report)]
            run=subprocess.run(cmd,capture_output=True,text=True)
            if run.returncode: raise ValueError(run.stdout+run.stderr)
            data=json.loads(report.read_text())
            if data.get('status')!='VERIFIED' or not data.get('all_inputs_proved'): raise ValueError('incomplete verification')
            print(r['id']+': VERIFIED')
        except (OSError,ValueError) as exc:
            failures+=1; print(r['id']+': FAILED: '+str(exc))
    print(f'{len(rows)-failures}/{len(rows)} witnesses verified. Reports: results/verification/')
    return 1 if failures else 0
if __name__=='__main__': sys.exit(main())

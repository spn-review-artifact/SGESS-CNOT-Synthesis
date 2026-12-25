#!/usr/bin/env python3
"""Regenerate the 14 full-target proof CNFs, or check external DRAT assets."""
from pathlib import Path
import argparse,csv,hashlib,re,subprocess,sys
ROOT=Path(__file__).resolve().parent.parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=('generate','check'))
    ap.add_argument('--data-dir',type=Path,default=ROOT/'proof-data')
    ap.add_argument('--drat-trim',help='path to a locally installed drat-trim executable; required for check')
    args=ap.parse_args()
    if args.action=='check' and not args.drat_trim: ap.error('--drat-trim is required for check')
    with (ROOT/'proofs/cases.tsv').open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
    logdir=ROOT/'results/proof_checks'; logdir.mkdir(parents=True,exist_ok=True)
    for r in rows:
        cnf=args.data_dir/'cnf'/(r['id']+'.cnf')
        if args.action=='generate':
            cnf.parent.mkdir(parents=True,exist_ok=True)
            cmd=[sys.executable,str(ROOT/'scripts/cnot_depth_cnf_perm.py'),'--matrix',str(ROOT/r['matrix']),
                 '--depth',r['depth'],'--amo','pairwise','--strengthen-activity','--lightcone',
                 '--allow-output-permutation','--out',str(cnf)]
            if r['max_count']: cmd+=['--max-count',r['max_count']]
            subprocess.run(cmd,check=True)
        if sha(cnf)!=r['cnf_sha256']: raise ValueError('CNF hash mismatch: '+r['id'])
        if args.action=='check':
            proof=args.data_dir/'drat'/(r['id']+'_kissat.drat')
            if sha(proof)!=r['proof_sha256']: raise ValueError('proof hash mismatch: '+r['id'])
            log=logdir/(r['id']+'.log')
            with log.open('w',encoding='utf-8') as f:
                run=subprocess.run([args.drat_trim,str(cnf),str(proof)],stdout=f,stderr=subprocess.STDOUT)
            content=log.read_text(encoding='utf-8',errors='replace')
            if run.returncode or not re.search(r'^s VERIFIED\s*$',content,re.M):
                raise ValueError('DRAT check failed: '+r['id']+'; see '+str(log))
        print(r['id']+(': CNF HASH MATCH' if args.action=='generate' else ': DRAT VERIFIED'))
    return 0
if __name__=='__main__': sys.exit(main())

"""One entry point: fixed public MSSM microglia -> MTX chunks -> RDS -> combined RDS."""
from pathlib import Path
import argparse, subprocess, sys, shutil, json, datetime

HERE = Path(__file__).resolve().parent

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=HERE.parent/'prepared_reproduction')
    ap.add_argument('--rscript', default='Rscript', help='Rscript executable or absolute path')
    ap.add_argument('--source', help='Optional local copy of the fixed H5AD asset')
    ap.add_argument('--manifest', type=Path, default=HERE/'frozen_cell_manifest.csv.gz')
    ap.add_argument('--fingerprints', type=Path, default=HERE/'cell_count_fingerprints.csv.gz')
    ap.add_argument('--genes', type=Path, default=HERE.parent/'gene_annotation.csv')
    ap.add_argument('--inspect-only', action='store_true')
    a = ap.parse_args()
    a.output = a.output.resolve()
    if not a.inspect_only and not (shutil.which(a.rscript) or Path(a.rscript).is_file()):
        ap.error('Rscript not found; supply --rscript with its installed location.')
    a.output.mkdir(parents=True, exist_ok=True)
    acquire = [sys.executable, str(HERE/'01_download_mssm_microglia.py'),
               '--output',str(a.output/'matrix_batches'), '--manifest',str(a.manifest),
               '--fingerprints',str(a.fingerprints), '--genes',str(a.genes)]
    if a.source: acquire += ['--source',a.source]
    if a.inspect_only: acquire += ['--inspect-only']
    commands = [acquire]
    if not a.inspect_only:
        commands += [[a.rscript,str(HERE/'02_mtx_to_rds.R'),str(a.output/'matrix_batches'),str(a.output)],
                     [a.rscript,str(HERE/'04_merge_prepared_rds.R'),str(a.output)]]
    log = a.output/'RUN_HISTORY.jsonl'
    for step, command in enumerate(commands, 1):
        record = {'time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  'step':step,'command':command,'status':'STARTED'}
        with log.open('a') as f: f.write(json.dumps(record)+'\n')
        result = subprocess.run(command)
        record.update(status='COMPLETE' if result.returncode==0 else 'FAILED',
                      returncode=result.returncode,
                      time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        with log.open('a') as f: f.write(json.dumps(record)+'\n')
        if result.returncode: raise SystemExit(result.returncode)
    print('Preparation complete.' if not a.inspect_only else 'Source inspection complete.')

if __name__ == '__main__': main()

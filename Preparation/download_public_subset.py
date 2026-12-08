"""Optional public re-acquisition of the exact historical cells via HTTP ranges.

No 36-GB download is required. Uses the frozen public cell manifest and feature
order, because the current collection has more cells and changed annotations.
Writes MatrixMarket files readable by prepare_local_rna.R. This may take hours
depending on network latency; using the validated RDS handoff is faster.
"""
from pathlib import Path
import argparse,json,gzip,hashlib
import fsspec,h5py,numpy as np,pandas as pd
from scipy import sparse,io
ROOT=Path(__file__).resolve().parents[1]
URL='https://datasets.cellxgene.cziscience.com/bd4f1702-c5c0-4f76-9717-7ffdea263043.h5ad'
def col(g):
 if isinstance(g,h5py.Group):return pd.Categorical.from_codes(g['codes'][:],col(g['categories']))
 return g.asstr()[:] if h5py.check_string_dtype(g.dtype) else g[:]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',default=str(ROOT/'downloaded_public'));ap.add_argument('--inspect-only',action='store_true');a=ap.parse_args()
 out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
 meta=pd.read_csv(ROOT/'Preparation/frozen_cell_manifest.csv.gz',low_memory=False)
 genes=pd.read_csv(ROOT/'gene_annotation.csv');parts=out/'parts';parts.mkdir(exist_ok=True)
 hashes=pd.read_csv(ROOT/'Preparation/cell_count_fingerprints.csv.gz').set_index('barcodekey').sparse_count_sha256
 with fsspec.open(URL,'rb',block_size=4*1024*1024,cache_type='blockcache',cache_options={'maxblocks':32}) as f:
  with h5py.File(f,'r') as h:
   names=np.asarray(col(h['obs'][h['obs'].attrs.get('_index','_index')]))
   idx=pd.Index(names).get_indexer(meta.barcodekey)
   assert (idx>=0).all() and len(np.unique(idx))==len(idx),'Frozen cells missing from this asset'
   var=h['var'];vid=np.asarray(col(var[var.attrs.get('_index','_index')]))
   assert np.array_equal(vid,genes.ensembl.to_numpy()),'Feature identity/order changed'
   X=h['X'];assert X.attrs['encoding-type']=='csr_matrix'
   ip=X['indptr'][:]
   if a.inspect_only:
    print('All frozen cells and features present; X is CSR. No counts downloaded.');return
   for k,start in enumerate(range(0,len(idx),1000)):
    dest=parts/f'part_{k:04d}.npz'
    if dest.exists():continue
    rows=[]
    for position,j in enumerate(idx[start:start+1000],start):
     left,right=int(ip[j]),int(ip[j+1]);v=X['data'][left:right];ii=X['indices'][left:right]
     assert np.isfinite(v).all() and (v>=0).all() and np.equal(v,np.floor(v)).all()
     digest=hashlib.sha256();digest.update(np.asarray(ii,dtype='<i4').tobytes());digest.update(np.asarray(v,dtype='<f8').tobytes())
     assert digest.hexdigest()==hashes.loc[meta.barcodekey.iloc[position]],'Count-level change in current public source'
     rows.append(sparse.csr_matrix((v,ii,np.array([0,len(ii)])),shape=(1,len(genes))))
    sparse.save_npz(dest,sparse.vstack(rows,format='csr'));print(dest.name,flush=True)
 # Reassembly needs more RAM than the streamed download. No biological filtering.
 x=sparse.vstack([sparse.load_npz(p) for p in sorted(parts.glob('part_*.npz'))],format='csr')
 assert x.shape==(len(meta),len(genes))
 io.mmwrite(out/'matrix.mtx',x.T,field='real');meta.to_csv(out/'metadata.csv',index=False)
 meta.barcodekey.to_csv(out/'barcodes.tsv',index=False,header=False);genes.ensembl.to_csv(out/'features.tsv',index=False,header=False)
 print('Acquisition complete. Compare checksums/count validation before claiming exact replication.')
if __name__=='__main__':main()

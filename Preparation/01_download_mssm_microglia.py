"""Retrieve the frozen MSSM microglia subset; export 20-donor MatrixMarket chunks.

Reconstructed public-source acquisition, not the missing original thesis downloader.
Uses HTTP ranges rather than downloading the complete H5AD. Counts are verified
against the frozen per-nucleus fingerprints before any chunk is declared complete.
"""
from pathlib import Path
import argparse, contextlib, hashlib, json
import fsspec, h5py, numpy as np, pandas as pd
from scipy import sparse, io

PREP = Path(__file__).resolve().parent
REPO = PREP.parent
URL = 'https://datasets.cellxgene.cziscience.com/bd4f1702-c5c0-4f76-9717-7ffdea263043.h5ad'

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''): h.update(block)
    return h.hexdigest()

def column(node):
    if isinstance(node, h5py.Group):
        return pd.Categorical.from_codes(node['codes'][:], column(node['categories']))
    return node.asstr()[:] if h5py.check_string_dtype(node.dtype) else node[:]

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--source', default=URL, help='Fixed public URL, or a local copy of that H5AD')
    ap.add_argument('--manifest', type=Path, default=PREP/'frozen_cell_manifest.csv.gz')
    ap.add_argument('--fingerprints', type=Path, default=PREP/'cell_count_fingerprints.csv.gz')
    ap.add_argument('--genes', type=Path, default=REPO/'gene_annotation.csv')
    ap.add_argument('--inspect-only', action='store_true')
    a = ap.parse_args()
    m = pd.read_csv(a.manifest, low_memory=False)
    genes = pd.read_csv(a.genes)
    hashes = pd.read_csv(a.fingerprints).set_index('barcodekey').sparse_count_sha256
    assert not m.barcodekey.duplicated().any() and not genes.ensembl.duplicated().any()
    assert m.cell_type.eq('microglial cell').all(), 'Frozen manifest contains non-microglia'
    assert set(m.barcodekey).issubset(hashes.index)
    identity = {'source': a.source, 'manifest_sha256': sha(a.manifest),
                'fingerprints_sha256': sha(a.fingerprints), 'genes_sha256': sha(a.genes),
                'donors_per_chunk': 20, 'counts_layer': 'X', 'version': '2026-12-07.1'}
    if not a.source.startswith(('http://', 'https://')):
        identity['local_h5ad_sha256'] = sha(a.source)
    a.output.mkdir(parents=True, exist_ok=True)
    identity_file = a.output/'INPUT_IDENTITY.json'
    if identity_file.exists():
        assert json.loads(identity_file.read_text()) == identity, 'Output belongs to different inputs'
    else: identity_file.write_text(json.dumps(identity, indent=2))
    resource = (fsspec.open(a.source, 'rb', block_size=4*1024*1024, cache_type='blockcache',
                           cache_options={'maxblocks':32}) if a.source.startswith(('http://','https://'))
                else contextlib.nullcontext(a.source))
    with resource as handle, h5py.File(handle, 'r') as h:
        obs, var = h['obs'], h['var']
        ids = np.asarray(column(obs[obs.attrs.get('_index', '_index')]))
        positions = pd.Index(ids).get_indexer(m.barcodekey)
        assert (positions >= 0).all(), 'Frozen nuclei missing from this asset'
        assert np.array_equal(np.asarray(column(var[var.attrs.get('_index','_index')])), genes.ensembl)
        current_types = np.asarray(column(obs['cell_type']))[positions]
        assert (current_types == 'microglial cell').all()
        X = h['X']
        assert X.attrs['encoding-type'] == 'csr_matrix', 'Expected CSR count storage'
        ptr = X['indptr'][:]
        if a.inspect_only:
            print(f'Confirmed {len(m)} frozen microglia and {len(genes)} genes; no counts downloaded.')
            return
        donors = sorted(m.donor_id.unique())
        index = []
        for start in range(0, len(donors), 20):
            selected = np.flatnonzero(m.donor_id.isin(donors[start:start+20]))
            tag = f'batch_{start//20+1:03d}'
            folder = a.output/tag
            folder.mkdir(exist_ok=True)
            complete = folder/'COMPLETE.json'
            if complete.exists():
                recorded = json.loads(complete.read_text())
                assert recorded['identity'] == identity
                assert recorded['cell_ids'] == m.barcodekey.iloc[selected].tolist()
                assert all((folder/name).is_file() and sha(folder/name) == digest
                           for name,digest in recorded['files'].items()), 'Cached chunk changed'
                print(tag, 'verified existing chunk', flush=True)
            else:
                rows = []
                for pos in selected:
                    source_row = positions[pos]
                    lo, hi = map(int, ptr[source_row:source_row+2])
                    values, cols = X['data'][lo:hi], X['indices'][lo:hi]
                    assert np.isfinite(values).all() and (values >= 0).all()
                    assert np.equal(values, np.floor(values)).all(), 'Not integer raw counts'
                    digest = hashlib.sha256()
                    digest.update(np.asarray(cols,dtype='<i4').tobytes())
                    digest.update(np.asarray(values,dtype='<f8').tobytes())
                    assert digest.hexdigest() == hashes.loc[m.barcodekey.iloc[pos]], 'Counts differ from frozen source'
                    rows.append(sparse.csr_matrix((values,cols,np.array([0,len(cols)])),
                                                  shape=(1,len(genes))))
                x = sparse.vstack(rows, format='csr')
                io.mmwrite(folder/'matrix.mtx', x.T, field='integer')
                m.iloc[selected].to_csv(folder/'metadata.csv', index=False)
                m.barcodekey.iloc[selected].to_csv(folder/'barcodes.tsv', index=False, header=False)
                genes.ensembl.to_csv(folder/'features.tsv', index=False, header=False)
                checks = {name:sha(folder/name) for name in
                          ['matrix.mtx','metadata.csv','features.tsv','barcodes.tsv']}
                complete.write_text(json.dumps({'identity':identity,
                    'cell_ids':m.barcodekey.iloc[selected].tolist(),'files':checks},indent=2))
                print(tag, len(selected), 'nuclei exported and verified', flush=True)
            index.append({'batch':tag,'n_cells':len(selected),
                          'n_donors':m.donor_id.iloc[selected].nunique()})
    pd.DataFrame(index).to_csv(a.output/'batch_index.csv',index=False)
    genes.to_csv(a.output/'gene_annotation.csv',index=False)
    print('Microglia MatrixMarket export complete.', flush=True)

if __name__ == '__main__': main()

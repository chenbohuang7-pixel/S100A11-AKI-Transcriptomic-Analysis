from pathlib import Path
import json
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from common import sha,write_json
from singlecell import integer_counts
def aggregate(cfg):
    out=Path(cfg['output_dir']);dest=out/'pseudobulk/data';dest.mkdir(parents=True,exist_ok=True)
    source=json.loads((out/'ingest.json').read_text(encoding='utf-8'))
    if source.get('source')!='Cell Ranger filtered feature-barcode UMI matrices' or not source.get('sample_h5_sha256'):
        raise ValueError('Missing genuine Cell Ranger UMI source provenance; prior integer-cast GEO objects are not accepted')
    x=ad.read_h5ad(out/'05_PT_raw_counts.h5ad');labels=ad.read_h5ad(out/'06_PT_reclustered.h5ad',backed='r')
    if 'log1p' in x.uns:raise ValueError('PT master unexpectedly contains log-normalization metadata')
    c=labels.obs['PT_leiden_0.5'].reindex(x.obs_names)
    if c.isna().any():raise ValueError('Missing aligned PT labels')
    c=c.astype(str);selected=list(map(str,cfg['annotation']['injury_pt_clusters']))
    if not set(selected).issubset(set(c)):raise ValueError('Selected injury-state cluster does not exist')
    X=sp.csr_matrix(x.X);integer_counts(X);X=X.astype(np.int64)
    if not x.var_names.is_unique or not x.obs_names.is_unique:raise ValueError('Duplicated genes/barcodes')
    rows=[];counts=[];totals={};tm=[]
    for s in sorted(x.obs['sample'].unique()):
        sample=x.obs['sample'].eq(s).to_numpy();conditions=x.obs.loc[sample,'condition'].astype(str).unique()
        if len(conditions)!=1:raise ValueError('One sample maps to multiple conditions')
        totals[s]=np.asarray(X[sample].sum(axis=0)).ravel();tm.append({'sample':s,'condition':conditions[0]})
        vparts=[]
        for state in ['OtherPT','Target']:
            mask=sample&(c.isin(selected).to_numpy() if state=='Target' else ~c.isin(selected).to_numpy())
            v=np.asarray(X[mask].sum(axis=0)).ravel();vparts.append(v);counts.append(v)
            rows.append({'pb_id':s+'__'+state,'sample':s,'condition':conditions[0],'state':state,
              'n_cells':int(mask.sum()),'library_size':int(v.sum()),'detected_genes':int((v>0).sum())})
        if not np.array_equal(vparts[0]+vparts[1],totals[s]):raise ValueError('Counts do not conserve across paired populations')
    index=pd.Index(x.var_names,name='gene')
    pd.DataFrame(np.array(counts).T,index=index,columns=[r['pb_id'] for r in rows]).to_csv(dest/'state_counts.csv.gz')
    pd.DataFrame(rows).to_csv(dest/'state_metadata.csv',index=False)
    pd.DataFrame(totals,index=index).to_csv(dest/'allPT_counts.csv.gz')
    pd.DataFrame(tm).to_csv(dest/'allPT_metadata.csv',index=False)
    x.obs.assign(PT_cluster=c.values,target_state=c.isin(selected).values).to_csv(dest/'cell_assignments.csv.gz')
    write_json(dest/'provenance.json',{'source':'genuine_CellRanger_UMI','input_h5_sha256':source['sample_h5_sha256'],
      'PT_count_h5_sha256':sha(out/'05_PT_raw_counts.h5ad'),'PT_label_h5_sha256':sha(out/'06_PT_reclustered.h5ad'),
      'selected_new_PT_clusters':selected,'state_label':'Target; not assumed to equal historical Cluster 1',
      'integer_validation':True,'count_conservation':True,
      'pseudobulk_sha256':{n:sha(dest/n) for n in ['state_counts.csv.gz','state_metadata.csv','allPT_counts.csv.gz','allPT_metadata.csv']}})

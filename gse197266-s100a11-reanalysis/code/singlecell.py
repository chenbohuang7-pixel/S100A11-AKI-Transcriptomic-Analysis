"""GEO matrix or Cell Ranger counts -> QC -> Scrublet -> kidney/PT clustering.
No original manuscript objects are overwritten. Commands are explicit stages.
"""
from pathlib import Path
import argparse,json,importlib.metadata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

ROOT=Path(__file__).resolve().parents[1]
MAP={'con1':'Control1','con2':'Control2','CP1':'CP1','CP2':'CP2','FA1':'FA1','FA2':'FA2','IRI1':'IRI1','IRI2':'IRI2','SO1':'SO1','SO2':'SO2','UK1':'UUO1','UK2':'UUO2'}
def metadata(obs):
    obs['condition']=obs['sample'].str.replace(r'\d+$','',regex=True)
    obs['replicate']=obs['sample'].str.extract(r'(\d+)$')[0].values
    obs['barcode']=obs.index
    return obs
def integer_counts(X):
    if not np.isfinite(X.data).all() or (X.data<0).any():raise ValueError('Counts contain nonfinite or negative values')
    if not np.allclose(X.data,np.rint(X.data),rtol=0,atol=1e-8):raise ValueError('Input is not integer counts; never cast normalized expression to fabricate UMIs')
def matrix(path,chunks):
    parts=[];genes=[];cells=None
    for z in pd.read_csv(path,sep='\t',index_col=0,chunksize=chunks):
        if cells is None:cells=z.columns.astype(str)
        assert list(cells)==list(z.columns)
        X=sp.csr_matrix(z.to_numpy(dtype=float).T);integer_counts(X)
        parts.append(X.astype(np.int32));genes.extend(z.index.astype(str))
    X=sp.hstack(parts,format='csr');obs=pd.DataFrame(index=cells)
    obs['raw_sample']=obs.index.str.split('_').str[0]
    obs['sample']=obs.raw_sample.map(MAP)
    assert obs['sample'].notna().all() and obs.index.is_unique and len(set(genes))==len(genes)
    return ad.AnnData(X,obs=metadata(obs),var=pd.DataFrame(index=pd.Index(genes,name='gene')))
def ingest(a):
    if a.source!='cellranger':raise ValueError('Normalized GEO supplementary matrices are not accepted in the corrected pipeline')
    if a.source=='geo':
        ctrl=matrix(a.raw/'GSE197266_Ctrl_merge_as_matrix_RNA_data.txt.gz',a.chunk_genes)
        aki=matrix(a.raw/'GSE197266_AKI_merge_as_matrix_RNA_data.txt.gz',a.chunk_genes)
        provenance={'source':'GEO submitted already-processed matrices; no new alignment',
          'control_genes':ctrl.n_vars,'injury_genes':aki.n_vars,
          'genes_not_shared':len(set(ctrl.var_names)^set(aki.var_names)),
          'union_policy':'outer join; absent genes padded with zeros to match historical workflow'}
        x=ad.concat([ctrl,aki],join='outer',fill_value=0,index_unique=None,merge='first')
        # Original project outer concatenation uses lexicographically ordered gene union.
        x=x[:,sorted(x.var_names)].copy()
    else:
        import scanpy as sc
        samples=pd.read_csv(ROOT/'metadata/samples_runs.csv');items=[]
        hashes={};reference_ids=None
        for z in samples.itertuples():
            source=a.cellranger_root/z.sample/'outs/filtered_feature_bc_matrix.h5'
            for f in [source,source.parent/'metrics_summary.csv',source.parent/'web_summary.html']:
                if not f.is_file():raise FileNotFoundError(f'Missing Cell Ranger output: {f}')
            import h5py,hashlib
            with h5py.File(source,'r') as h:
                if 'matrix/features/id' not in h:raise ValueError('Only actual 10x feature-barcode H5 inputs are accepted')
            with open(source,'rb') as f:hashes[z.sample]=hashlib.file_digest(f,'sha256').hexdigest()
            x=sc.read_10x_h5(source)
            ids=x.var['gene_ids'].astype(str).tolist()
            if reference_ids is None:reference_ids=ids
            elif reference_ids!=ids:raise ValueError('Samples have different gene feature sets/order; use the same reference for all samples')
            x.var_names_make_unique();x.obs_names=[z.raw_prefix+'_'+b for b in x.obs_names]
            integer_counts(sp.csr_matrix(x.X))
            if x.obs_names.has_duplicates:raise ValueError('Duplicate cell barcodes')
            x.obs['sample']=z.sample;x.obs['raw_sample']=z.raw_prefix
            x.obs=metadata(x.obs);items.append(x)
        x=ad.concat(items,join='outer',fill_value=0,index_unique=None,merge='first')
        provenance={'source':'Cell Ranger filtered feature-barcode UMI matrices','not_historical_reproduction':True,'sample_h5_sha256':hashes,'same_gene_feature_ids':True}
    if a.source!='cellranger':raise ValueError('Normalized GEO matrices are excluded from this corrected pipeline')
    integer_counts(sp.csr_matrix(x.X));x.uns['ingest_provenance']=provenance
    x.write_h5ad(a.out/'01_raw_union.h5ad',compression='gzip')
    (a.out/'ingest.json').write_text(json.dumps(provenance,indent=2))
def qc(a):
    import scanpy as sc
    x=ad.read_h5ad(a.out/'01_raw_union.h5ad');x.X=sp.csr_matrix(x.X)
    x.var['mt']=x.var_names.str.lower().str.startswith('mt-')
    sc.pp.calculate_qc_metrics(x,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
    x.obs['nFeature_RNA']=x.obs['n_genes_by_counts'];x.obs['nCount_RNA']=x.obs['total_counts'];x.obs['percent_mt']=x.obs['pct_counts_mt']
    q=getattr(a,'qc_config',{})
    x.obs['pass_hardQC']=(x.obs.nFeature_RNA>=q.get('min_genes',300))&(x.obs.nCount_RNA>=q.get('min_umi',500))&(x.obs.percent_mt<q.get('max_mito_percent',20))
    if q.get('max_genes') is not None:x.obs['pass_hardQC'] &= x.obs.nFeature_RNA<=q['max_genes']
    if q.get('max_umi') is not None:x.obs['pass_hardQC'] &= x.obs.nCount_RNA<=q['max_umi']
    x.obs.to_csv(a.out/'02_QC_all_cells.csv.gz')
    counts=x.obs.groupby(['sample','condition'],observed=True).pass_hardQC.agg(['size','sum'])
    counts.columns=['before','after'];counts['removed']=counts.before-counts.after;counts.to_csv(a.out/'02_QC_by_sample.csv')
    x=x[x.obs.pass_hardQC].copy();x.write_h5ad(a.out/'02_hardQC.h5ad',compression='gzip')
def doublets(a):
    import scrublet as scr
    x=ad.read_h5ad(a.out/'02_hardQC.h5ad');x.X=sp.csr_matrix(x.X)
    x.obs['doublet_score']=np.nan;x.obs['predicted_doublet']=False;rows=[]
    for s in sorted(x.obs['sample'].unique()):
        d=getattr(a,'doublet_config',{})
        idx=np.flatnonzero(x.obs['sample'].eq(s));obj=scr.Scrublet(x.X[idx],expected_doublet_rate=d.get('expected_rate',.06),random_state=d.get('seed',123))
        scores,pred=obj.scrub_doublets(min_counts=2,min_cells=3,min_gene_variability_pctl=85,n_prin_comps=d.get('n_pcs',30))
        assert pred is not None and np.isfinite(obj.threshold_),'Scrublet threshold unavailable; inspect sample, do not silently call singlets'
        x.obs.iloc[idx,x.obs.columns.get_loc('doublet_score')]=scores
        x.obs.iloc[idx,x.obs.columns.get_loc('predicted_doublet')]=pred
        rows.append({'sample':s,'n_cells':len(idx),'n_predicted':int(pred.sum()),'threshold':obj.threshold_})
    x.obs.to_csv(a.out/'03_doublet_scores.csv.gz');pd.DataFrame(rows).to_csv(a.out/'03_doublet_summary.csv',index=False)
    if a.doublet_policy=='remove':x=x[~x.obs.predicted_doublet].copy()
    x.uns['doublet_policy']=a.doublet_policy
    x.write_h5ad(a.out/'03_analysis_counts.h5ad',compression='gzip')
def cluster(x,n_hvg,n_pcs,resolutions,prefix):
    import scanpy as sc
    x.layers['counts']=x.X.copy();sc.pp.normalize_total(x,target_sum=1e4);sc.pp.log1p(x);x.raw=x
    sc.pp.highly_variable_genes(x,flavor='seurat',n_top_genes=n_hvg,batch_key='sample')
    x.var.loc[x.var_names.str.lower().str.startswith('mt-'),'highly_variable']=False
    y=x[:,x.var.highly_variable].copy();sc.pp.scale(y,max_value=10)
    sc.tl.pca(y,n_comps=50,svd_solver='arpack',random_state=123)
    sc.pp.neighbors(y,n_neighbors=30,n_pcs=n_pcs,metric='euclidean',random_state=123)
    sc.tl.umap(y,min_dist=.3,spread=1,random_state=123)
    for res in resolutions:
        sc.tl.leiden(y,resolution=res,key_added=f'{prefix}{res}',random_state=123,flavor='leidenalg',n_iterations=-1,directed=True)
    return y
MARKERS={'PT':['Slc34a1','Lrp2','Cubn','Slc5a2','Aqp1'],'TAL':['Umod','Slc12a1','Kcnj1'],
 'DCT':['Slc12a3','Pvalb'],'CD':['Aqp2','Aqp3'],'IC':['Atp6v1b1','Slc4a1'],
 'Endothelial':['Pecam1','Kdr','Emcn'],'Myeloid':['Lyz2','Tyrobp','Csf1r'],
 'Lymphoid':['Cd3d','Cd3e','Nkg7','Ms4a1'],'Stromal':['Col1a1','Dcn','Pdgfra'],
 'Podocyte':['Nphs1','Nphs2'],'Injury':['Havcr1','Krt8','Krt18','Vcam1']}
def marker_audit(x,key,out):
    rows=[]
    for c in sorted(x.obs[key].astype(str).unique(),key=lambda c:int(c)):
        mask=x.obs[key].astype(str).eq(c).to_numpy()
        for lineage,gs in MARKERS.items():
            for g in gs:
                if g in x.raw.var_names:
                    v=x.raw[mask,g].X
                    rows.append({'cluster':c,'lineage':lineage,'gene':g,'n_cells':int(mask.sum()),
                      'mean_log_expression':float(v.mean()),'fraction_detected':float((v>0).mean())})
    pd.DataFrame(rows).to_csv(out,index=False)
def kidney(a):
    x=ad.read_h5ad(a.out/'03_analysis_counts.h5ad');y=cluster(x,3000,40,[.6],'leiden_')
    y.write_h5ad(a.out/'04_kidney_clustered.h5ad',compression='gzip')
    y.obs.to_csv(a.out/'04_kidney_labels.csv.gz');marker_audit(y,'leiden_0.6',a.out/'04_lineage_marker_audit.csv')
    pd.crosstab(y.obs['sample'],y.obs['leiden_0.6']).to_csv(a.out/'04_cluster_by_sample.csv')
def pt(a):
    x=ad.read_h5ad(a.out/'03_analysis_counts.h5ad');y=ad.read_h5ad(a.out/'04_kidney_clustered.h5ad',backed='r')
    labels=y.obs['leiden_0.6'].reindex(x.obs_names);assert labels.notna().all();labels=labels.astype(str)
    if a.pt_cells:
        cells=pd.read_csv(a.pt_cells,index_col=0).index
        assert set(cells).issubset(x.obs_names),'PT cell list includes cells absent from this branch'
        keep=x.obs_names.isin(cells);selection='explicit barcode list'
    elif a.pt_clusters:
        selected=a.pt_clusters.split(',');assert set(selected).issubset(set(labels))
        keep=labels.isin(selected).values;selection='explicit newly reviewed kidney clusters: '+a.pt_clusters
    else:raise ValueError('Supply --pt-clusters after inspecting 04_lineage_marker_audit.csv, or --pt-cells for exact historical membership. Never reuse numeric cluster IDs blindly.')
    x.obs['wholekidney_leiden']=labels.values;x=x[keep].copy()
    import scanpy as sc
    sc.pp.filter_genes(x,min_cells=3);x.layers['counts']=x.X.copy()
    x.uns['pt_selection']=selection;x.write_h5ad(a.out/'05_PT_raw_counts.h5ad',compression='gzip')
    y=cluster(x,2500,35,[.3,.5,.7],'PT_leiden_')
    y.write_h5ad(a.out/'06_PT_reclustered.h5ad',compression='gzip')
    y.obs.to_csv(a.out/'06_PT_labels.csv.gz');marker_audit(y,'PT_leiden_0.5',a.out/'06_PT_state_marker_audit.csv')
    pd.crosstab(y.obs['sample'],y.obs['PT_leiden_0.5']).to_csv(a.out/'06_PT_cluster_by_sample.csv')
    # PT output contains raw counts + labels for a new sample-level pseudobulk analysis.
def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['ingest','qc','doublets','kidney','pt'])
    p.add_argument('--out',type=Path,required=True);p.add_argument('--source',choices=['geo','cellranger'],default='cellranger')
    p.add_argument('--raw',type=Path,default=ROOT/'downloads/geo');p.add_argument('--cellranger-root',type=Path)
    p.add_argument('--chunk-genes',type=int,default=128);p.add_argument('--doublet-policy',choices=['annotate','remove'],default='annotate')
    p.add_argument('--pt-clusters');p.add_argument('--pt-cells',type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    versions={}
    for mod in ['anndata','numpy','pandas','scipy','scanpy','scrublet','igraph','leidenalg','umap-learn']:
        try:versions[mod]=md.version(mod)
        except md.PackageNotFoundError:versions[mod]='not installed'
    (a.out/f'command_{a.stage}.json').write_text(json.dumps({'arguments':{k:str(v) for k,v in vars(a).items()},'versions':versions},indent=2))
    globals()[a.stage](a)
if __name__=='__main__':main()

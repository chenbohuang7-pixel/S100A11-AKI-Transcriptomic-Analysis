"""Unified GSE197266 analysis entry point; see README_ZH.txt for configuration."""
from pathlib import Path
import sys,argparse,json,subprocess,importlib.util,csv,gzip,urllib.request,shutil,hashlib,platform
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parent/'code'))
from common import ROOT,load_config,write_json,checkpoint,sha

def samples():
    with open(ROOT/'metadata/samples_runs.csv',encoding='utf-8') as f:return list(csv.DictReader(f))
def download_rows():
    with open(ROOT/'metadata/download_manifest.csv',encoding='utf-8') as f:return [r for r in csv.DictReader(f) if r['kind']=='fastq']
def preflight(cfg):
    modules=['numpy','scipy','pandas','anndata','scanpy','h5py','scrublet','igraph','leidenalg','matplotlib']
    result={'python':sys.version,'platform':platform.platform(),'modules':{m:bool(importlib.util.find_spec(m)) for m in modules},
      'rscript_on_path_or_exists':bool(shutil.which(cfg['rscript']) or Path(cfg['rscript']).is_file()),
      'cellranger_on_path_or_exists':bool(shutil.which(cfg['alignment']['executable']) or Path(cfg['alignment']['executable']).is_file()),
      'transcriptome_configured':bool(cfg['alignment']['transcriptome']),'annotation':cfg['annotation']}
    print(json.dumps(result,indent=2,ensure_ascii=False));return result
def downloads(cfg):
    for row in download_rows():
        dst=ROOT/row['relative_path'];dst.parent.mkdir(parents=True,exist_ok=True)
        def valid(p):
            if not p.is_file() or p.stat().st_size!=int(row['bytes']):return False
            with open(p,'rb') as f:return hashlib.file_digest(f,row['hash_algorithm']).hexdigest()==row['checksum']
        if valid(dst):print('Verified FASTQ:',dst.name,flush=True);continue
        if dst.exists():raise RuntimeError(f'Existing FASTQ failed checksum: {dst}')
        print('Downloading:',row['sample'],dst.name,flush=True)
        partial=dst.with_suffix(dst.suffix+'.part')
        with urllib.request.urlopen(row['url'],timeout=120) as src,open(partial,'wb') as f:shutil.copyfileobj(src,f,2**20)
        if not valid(partial):raise RuntimeError('FASTQ hash/size mismatch; retained .part file: '+str(partial))
        partial.rename(dst)
def align(cfg):
    a=cfg['alignment'];out=Path(cfg['cellranger_root']);out.mkdir(parents=True,exist_ok=True)
    if sys.platform=='win32':raise RuntimeError('Cell Ranger requires Linux/WSL/HPC; run this stage there')
    if not a['transcriptome'] or not a.get('reference_label'):raise ValueError('Set alignment.transcriptome and reference_label')
    if not a['read_roles_checked']:raise ValueError('Inspect FASTQ R1 barcode/UMI and R2 cDNA roles; record read_roles_checked=true only after inspection')
    version=subprocess.check_output([a['executable'],'--version'],text=True).strip()
    if a['required_version'] not in version:raise ValueError('Cell Ranger version mismatch: '+version)
    reference=Path(a['transcriptome']);refhash={}
    for label,rel in [('fasta','fasta/genome.fa'),('gtf','genes/genes.gtf')]:
        f=reference/rel
        if not f.is_file():raise FileNotFoundError('Reference must contain uncompressed '+rel)
        refhash[label]=sha(f);expected=a.get('reference_'+label+'_sha256')
        if expected and expected!=refhash[label]:raise ValueError('Reference '+label+' hash mismatch')
    write_json(out/'reference_provenance.json',{'version':version,'label':a['reference_label'],'reference_path':str(reference),'sha256':refhash})
    manifest={r['relative_path']:r for r in download_rows()}
    for s in samples():
        staging=ROOT/'work/cellranger_fastqs'/s['sample'];staging.mkdir(parents=True,exist_ok=True)
        inputs=[];readlengths=[]
        for read in [1,2]:
            src=ROOT/'downloads/fastq'/s['sample']/f'{s["SRR"]}_{read}.fastq.gz'
            row=manifest[src.relative_to(ROOT).as_posix()]
            with open(src,'rb') as f:digest=hashlib.file_digest(f,'md5').hexdigest()
            if src.stat().st_size!=int(row['bytes']) or digest!=row['checksum']:raise ValueError('FASTQ provenance mismatch: '+str(src))
            with gzip.open(src,'rt') as f:
                f.readline();readlengths.append(len(f.readline().strip()))
            link=staging/f'{s["sample"]}_S1_L001_R{read}_001.fastq.gz'
            if link.is_symlink() and link.resolve()!=src.resolve():raise ValueError('Existing FASTQ link has wrong target')
            if not link.exists():link.symlink_to(src.resolve())
            inputs.append(src)
        if min(readlengths)<26:raise ValueError('Read too short for barcode/UMI or cDNA; inspect archive layout')
        cmd=[a['executable'],'count','--id='+s['sample'],'--transcriptome='+str(reference),
             '--fastqs='+str(staging),'--sample='+s['sample'],'--localcores='+str(a['cores']),'--localmem='+str(a['memory_gb'])]
        expected=[out/s['sample']/'outs'/n for n in ['filtered_feature_bc_matrix.h5','web_summary.html','metrics_summary.csv']]
        def action(cmd=cmd,s=s):
            with open(out/(s['sample']+'_cellranger.log'),'w') as log:subprocess.run(cmd,cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
        checkpoint(out,'align_'+s['sample'],{'command':cmd,'version':version,'refhash':refhash,'read_lengths':readlengths},inputs,expected,action)
def upstream(cfg):
    import singlecell as sc
    out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
    a=SimpleNamespace(out=out,source='cellranger',cellranger_root=Path(cfg['cellranger_root']),
      qc_config=cfg['qc'],doublet_config=cfg['doublets'],doublet_policy=cfg['doublets']['policy'])
    inputs=[a.cellranger_root/s['sample']/'outs/filtered_feature_bc_matrix.h5' for s in samples()]
    checkpoint(out,'ingest',{'source':'Cell Ranger filtered H5','sample_map_sha256':sha(ROOT/'metadata/samples_runs.csv')},inputs,[out/'01_raw_union.h5ad',out/'ingest.json'],lambda:sc.ingest(a))
    checkpoint(out,'qc',cfg['qc'],[out/'01_raw_union.h5ad'],[out/'02_hardQC.h5ad',out/'02_QC_all_cells.csv.gz',out/'02_QC_by_sample.csv'],lambda:sc.qc(a))
    checkpoint(out,'doublets',cfg['doublets'],[out/'02_hardQC.h5ad'],[out/'03_analysis_counts.h5ad',out/'03_doublet_scores.csv.gz',out/'03_doublet_summary.csv'],lambda:sc.doublets(a))
    checkpoint(out,'kidney',{'hvg':3000,'pcs':40,'neighbors':30,'resolution':.6,'seed':123},[out/'03_analysis_counts.h5ad'],
      [out/'04_kidney_clustered.h5ad',out/'04_kidney_labels.csv.gz',out/'04_lineage_marker_audit.csv'],lambda:sc.kidney(a))
    from figures import plot_upstream
    plot_upstream(out)
def pt(cfg):
    import singlecell as sc
    ids=cfg['annotation']['pt_kidney_clusters']
    if not ids:return False
    out=Path(cfg['output_dir']);a=SimpleNamespace(out=out,pt_cells=None,pt_clusters=','.join(map(str,ids)))
    checkpoint(out,'pt',{'clusters':ids,'hvg':2500,'pcs':35,'resolutions':[.3,.5,.7],'seed':123},
      [out/'03_analysis_counts.h5ad',out/'04_kidney_clustered.h5ad'],[out/'05_PT_raw_counts.h5ad',out/'06_PT_reclustered.h5ad',out/'06_PT_state_marker_audit.csv',out/'06_PT_labels.csv.gz'],lambda:sc.pt(a))
    from figures import plot_pt
    plot_pt(out);return True
def statistics(cfg):
    if not cfg['annotation']['injury_pt_clusters']:return False
    from pseudobulk import aggregate
    out=Path(cfg['output_dir']);data=out/'pseudobulk/data';results=out/'pseudobulk/results'
    checkpoint(out,'pseudobulk_counts',{'selection':cfg['annotation']['injury_pt_clusters'],'settings':cfg['pseudobulk']},
      [out/'05_PT_raw_counts.h5ad',out/'06_PT_reclustered.h5ad',out/'ingest.json'],
      [data/n for n in ['state_counts.csv.gz','state_metadata.csv','allPT_counts.csv.gz','allPT_metadata.csv','provenance.json']],lambda:aggregate(cfg))
    pb=cfg['pseudobulk'];settings=out/'pseudobulk/settings.json';write_json(settings,pb)
    manifest=json.loads((data/'provenance.json').read_text(encoding='utf-8'))
    for name,digest in manifest['pseudobulk_sha256'].items():
        if sha(data/name)!=digest:raise RuntimeError('Pseudobulk input changed after aggregation: '+name)
    def fit():subprocess.run([cfg['rscript'],str(ROOT/'code/edgeR_analysis.R'),str(out/'pseudobulk')],check=True)
    checkpoint(out,'edgeR',pb,[data/'state_counts.csv.gz',data/'state_metadata.csv',data/'allPT_counts.csv.gz',data/'allPT_metadata.csv',data/'provenance.json',ROOT/'code/edgeR_analysis.R'],
      [results/'S100a11_paired_by_model.csv',results/'S100a11_allPT_vs_Control.csv',results/'analysis_summary.json'],fit)
    from figures import plot_statistics
    plot_statistics(out);return True
def report(cfg,status):
    out=Path(cfg['output_dir']);write_json(out/'run_status.json',status)
    from figures import write_report
    write_report(cfg,status)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,default=ROOT/'config.json')
    p.add_argument('--stage',choices=['plan','preflight','download','align','upstream','pt','statistics','figures','all'],default='plan')
    p.add_argument('--execute',action='store_true');args=p.parse_args();cfg=load_config(args.config)
    if args.stage=='preflight':preflight(cfg);return
    if args.stage=='plan' or not args.execute:
        print('PLAN ONLY. Add --execute for computation/download.');print('Stages: download -> align -> upstream -> PT annotation -> pt -> injury-state annotation -> statistics')
        print('FASTQ compressed bytes:',sum(int(r['bytes']) for r in download_rows()));print('Output:',cfg['output_dir']);return
    out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True);status={'requested_stage':args.stage,'status':'running','config':cfg}
    try:
        if args.stage=='all':
            check=preflight(cfg)
            if not all(check['modules'].values()) or not check['rscript_on_path_or_exists'] or not check['cellranger_on_path_or_exists']:
                raise RuntimeError('Install missing dependencies before --stage all; no FASTQ download started')
            if not cfg['alignment']['transcriptome'] or not cfg['alignment']['reference_label'] or not cfg['alignment']['read_roles_checked']:
                raise RuntimeError('Configure reference provenance and read-role inspection before --stage all; no download started')
        import importlib.metadata as md
        env={}
        for name in ['numpy','scipy','pandas','anndata','scanpy','h5py','scrublet','igraph','leidenalg','matplotlib','umap-learn']:
            try:env[name]=md.version(name)
            except md.PackageNotFoundError:env[name]='not installed'
        write_json(out/'environment.json',{'python':sys.version,'platform':platform.platform(),'packages':env})
        if args.stage in ['download','all']:downloads(cfg)
        if args.stage in ['align','all']:align(cfg)
        if args.stage in ['upstream','all']:upstream(cfg)
        if args.stage in ['pt','all'] and not pt(cfg):
            status.update(status='needs_PT_annotation',next_action='Inspect 04_lineage_marker_audit.csv and kidney UMAP; set annotation.pt_kidney_clusters; then run --stage pt');report(cfg,status);print(status['next_action']);return
        if args.stage in ['statistics','all'] and not statistics(cfg):
            status.update(status='needs_injury_state_annotation',next_action='Inspect 06_PT_state_marker_audit.csv and PT UMAP; set annotation.injury_pt_clusters; then run --stage statistics');report(cfg,status);print(status['next_action']);return
        if args.stage=='figures':
            from figures import plot_upstream,plot_pt,plot_statistics
            plot_upstream(out);plot_pt(out);plot_statistics(out)
        status['status']='completed_requested_stage';report(cfg,status)
    except Exception as exc:
        status.update(status='failed',error=str(exc));write_json(out/'run_status.json',status);raise
if __name__=='__main__':main()

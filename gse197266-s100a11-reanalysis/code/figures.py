from pathlib import Path
import json,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binomtest
from common import write_json

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7,
 'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
def save(fig,path):
    path.parent.mkdir(parents=True,exist_ok=True)
    for ext in ['pdf','svg','png']:
        fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight')
    plt.close(fig)
def umap(x,key,ax):
    values=x.obs[key].astype(str);groups=sorted(values.unique());colors=plt.get_cmap('tab20')
    for i,v in enumerate(groups):
        mask=values.eq(v).to_numpy();xy=x.obsm['X_umap'][mask]
        ax.scatter(xy[:,0],xy[:,1],s=1,c=[colors(i%20)],rasterized=True,label=v)
        if key!='condition':ax.text(*np.median(xy,axis=0),v,fontsize=6)
    ax.set(xlabel='UMAP 1',ylabel='UMAP 2',title=key)
    if key=='condition':ax.legend(markerscale=4,fontsize=5,frameon=False)
def marker_heat(path,figpath):
    z=pd.read_csv(path)
    z.to_csv(figpath.parent/(figpath.name+'_source.csv'),index=False)
    matrix=z.pivot(index='cluster',columns='gene',values='mean_log_expression')
    scaled=(matrix-matrix.mean())/matrix.std(ddof=0).replace(0,1)
    fig,ax=plt.subplots(figsize=(max(6,.2*matrix.shape[1]),max(3,.2*matrix.shape[0])))
    im=ax.imshow(scaled.fillna(0).values,aspect='auto',cmap='RdBu_r',vmin=-2,vmax=2)
    ax.set_xticks(range(matrix.shape[1]),matrix.columns,rotation=90,fontsize=5)
    ax.set_yticks(range(matrix.shape[0]),matrix.index);ax.set_ylabel('New cluster label')
    fig.colorbar(im,ax=ax,label='Across-cluster z score of mean log expression');save(fig,figpath)
def plot_upstream(out):
    import anndata as ad
    out=Path(out);f=out/'figures';f.mkdir(exist_ok=True)
    q=pd.read_csv(out/'02_QC_all_cells.csv.gz',index_col=0)
    fig,axs=plt.subplots(1,3,figsize=(9,2.8));ss=sorted(q['sample'].unique())
    for ax,col,label in zip(axs,['nFeature_RNA','nCount_RNA','percent_mt'],['Detected genes','Raw UMI per cell','Mitochondrial UMI (%)']):
        ax.boxplot([q.loc[q['sample']==s,col].values for s in ss],showfliers=False,tick_labels=ss)
        ax.tick_params(axis='x',rotation=90,labelsize=5);ax.set_ylabel(label)
    fig.tight_layout();save(fig,f/'01_QC_raw_UMI')
    x=ad.read_h5ad(out/'04_kidney_clustered.h5ad',backed='r');fig,axs=plt.subplots(1,2,figsize=(7.2,3.1))
    umap(x,'leiden_0.6',axs[0]);umap(x,'condition',axs[1]);fig.tight_layout();save(fig,f/'02_kidney_UMAP');x.file.close()
    marker_heat(out/'04_lineage_marker_audit.csv',f/'03_kidney_marker_heatmap')
def plot_pt(out):
    import anndata as ad
    out=Path(out);f=out/'figures';f.mkdir(exist_ok=True)
    x=ad.read_h5ad(out/'06_PT_reclustered.h5ad',backed='r');fig,axs=plt.subplots(1,2,figsize=(7.2,3.1))
    umap(x,'PT_leiden_0.5',axs[0]);umap(x,'condition',axs[1]);fig.tight_layout();save(fig,f/'04_PT_UMAP');x.file.close()
    marker_heat(out/'06_PT_state_marker_audit.csv',f/'05_PT_state_marker_heatmap')
def plot_statistics(out):
    out=Path(out);r=out/'pseudobulk/results';f=out/'figures';f.mkdir(exist_ok=True)
    settings=json.loads((out/'pseudobulk/settings.json').read_text());gene=settings['gene'];models=settings['models']
    paired=pd.read_csv(r/'S100a11_paired_by_model.csv');allres=pd.read_csv(r/'S100a11_allPT_vs_Control.csv')
    effects=[]
    if (r/'paired_libraries.csv').exists():
        libs=pd.read_csv(r/'paired_libraries.csv');log=pd.read_csv(r/'paired_logCPM.csv',index_col=0)
        if gene in log.index:
            libs['logCPM']=libs.pb_id.map(log.loc[gene]);libs.to_csv(r/'target_paired_expression_source.csv',index=False)
            for s,group in libs.groupby('sample'):
                group=group.set_index('state');effects.append({'sample':s,'model':group.loc['Target','condition'],
                 'Target_logCPM':group.loc['Target','logCPM'],'OtherPT_logCPM':group.loc['OtherPT','logCPM'],
                 'delta_log2CPM':group.loc['Target','logCPM']-group.loc['OtherPT','logCPM']})
    effect=pd.DataFrame(effects,columns=['sample','model','Target_logCPM','OtherPT_logCPM','delta_log2CPM']);effect.to_csv(r/'target_sample_effects.csv',index=False)
    signs=[]
    for m in ['All_eligible_models']+models:
        v=effect.delta_log2CPM if m=='All_eligible_models' else effect.loc[effect.model==m,'delta_log2CPM']
        nonzero=v[v!=0];n=len(nonzero);k=int((nonzero>0).sum())
        signs.append({'group':m,'n_pairs':len(v),'n_nonzero':n,'n_positive':k,'two_sided_sign_P':binomtest(k,n,.5).pvalue if n else np.nan})
    pd.DataFrame(signs).to_csv(r/'target_exact_sign_tests.csv',index=False)
    am=None
    if (r/'allPT_libraries.csv').exists():
        al=pd.read_csv(r/'allPT_logCPM.csv',index_col=0)
        if gene in al.index:
            am=pd.read_csv(r/'allPT_libraries.csv');am['logCPM']=am.pb_id.map(al.loc[gene]);am.to_csv(r/'target_allPT_expression_source.csv',index=False)
    fig,axs=plt.subplots(1,3,figsize=(9.5,3.1));colors=plt.get_cmap('tab10')
    for j,m in enumerate(models):
        z=effect[effect.model==m]
        for k,row in enumerate(z.itertuples()):
            x=np.array([j*3,j*3+1])+(k-(len(z)-1)/2)*.07
            axs[0].plot(x,[row.OtherPT_logCPM,row.Target_logCPM],marker='o',ms=2,lw=.6,color=colors(j))
        axs[1].scatter(z.delta_log2CPM,np.full(len(z),j),s=15,color=colors(j))
        modelrow=paired[paired.model==m].iloc[0]
        if pd.notna(modelrow.logFC):axs[1].scatter(modelrow.logFC,j,c='black',marker='D',s=15)
        q=modelrow.BH_target_model_family
        label=f'q(BH{len(models)})={q:.3g}' if pd.notna(q) else 'not tested'
        axs[1].text(1.02,j,label,transform=axs[1].get_yaxis_transform(),fontsize=5,va='center')
    axs[0].set_xticks([j*3+.5 for j in range(len(models))],models);axs[0].set_ylabel(gene+' (TMM log2 CPM)')
    axs[0].set_title('Other PT → target state',fontsize=8)
    axs[1].axvline(0,c='#999999',ls='--',lw=.6);axs[1].set_yticks(range(len(models)),models)
    axs[1].set_ylim(-.5,len(models)-.5);axs[1].invert_yaxis();axs[1].set_xlabel('Target − other PT (log2 scale)')
    axs[1].set_title('Circles: samples; diamonds: edgeR',fontsize=8)
    conditions=[settings['control']]+models
    if am is not None:
        for j,m in enumerate(conditions):
            vals=am.loc[am.condition==m,'logCPM'].values
            if len(vals):
                axs[2].scatter(j+np.linspace(-.08,.08,len(vals)),vals,s=15,color=colors(j))
                axs[2].plot([j-.15,j+.15],[vals.mean()]*2,c=colors(j),lw=1)
    axs[2].set_xticks(range(len(conditions)),conditions,rotation=45);axs[2].set_ylabel(gene+' (TMM log2 CPM)');axs[2].set_title('All PT: injury vs control',fontsize=8)
    # q labels for allPT are kept in the adjacent source table to avoid clutter.
    fig.subplots_adjust(left=.07,right=.98,bottom=.23,wspace=.85)
    for label,ax in zip('abc',axs):ax.text(-.16,1.08,label,transform=ax.transAxes,fontweight='bold')
    save(fig,f/'06_target_pseudobulk')
    (f/'06_target_pseudobulk_legend.txt').write_text('Target state uses newly reviewed PT clusters, not historical Cluster 1. Lines connect cell populations from the same biological sample. q(BH4) is BH correction across target-gene model contrasts within the paired panel; whole-gene FDRs are in the result tables. Diamonds are model log2FC estimates; circles are observed sample logCPM differences. No confidence intervals are drawn. AllPT dots are biological samples and bars are means. See sample counts and eligibility tables; missing tests are not assigned P values.\n',encoding='utf-8')
def write_report(cfg,status):
    out=Path(cfg['output_dir']);r=out/'pseudobulk/results';tables=''
    for name in ['S100a11_paired_by_model.csv','S100a11_allPT_vs_Control.csv','target_paired_average.csv','target_sample_effects.csv']:
        if (r/name).exists():tables+='<h3>'+html.escape(name)+'</h3>'+pd.read_csv(r/name).to_html(index=False,border=0)
    pictures=''.join('<h3>'+html.escape(p.stem)+'</h3><img style="max-width:100%" src="figures/'+p.name+'">' for p in sorted((out/'figures').glob('*.png')))
    body='''<!doctype html><meta charset="utf-8"><title>GSE197266 corrected UMI analysis</title>
<style>body{font:15px/1.6 Arial,sans-serif;max-width:1100px;margin:30px auto;padding:20px}table{border-collapse:collapse;font-size:12px}td,th{padding:6px;border-bottom:1px solid #ddd}pre{white-space:pre-wrap}</style>
<h1>GSE197266 corrected UMI analysis</h1><p>Status: '''+html.escape(status['status'])+'''</p><p>Uses Cell Ranger UMI outputs. No historical integer-cast normalized matrix is an accepted input. A completed code stage is not independent biological validation. AllPT contrasts may reflect state composition. New target-state identities require marker-based annotation; n=2 limits inference.</p>'''
    body+='<pre>'+html.escape(json.dumps(status,ensure_ascii=False,indent=2))+'</pre>'+tables+pictures
    (out/'analysis_report.html').write_text(body,encoding='utf-8')
    (out/'METHODS_parameters.txt').write_text('Generated run parameters and status; do not claim unexecuted stages were performed.\n'+json.dumps(status,ensure_ascii=False,indent=2),encoding='utf-8')

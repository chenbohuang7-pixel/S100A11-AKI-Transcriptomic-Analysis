"""Software integrity checks; synthetic fixtures are not research results."""
from pathlib import Path
import sys,tempfile,unittest,json,subprocess,os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from singlecell import integer_counts
from common import checkpoint,write_json
from pseudobulk import aggregate

class Integrity(unittest.TestCase):
    def test_fractional_values_are_rejected_before_cast(self):
        with self.assertRaises(ValueError):integer_counts(sp.csr_matrix([[.521279818944035,6.53191831883865]]))
        for bad in [-1,np.inf,np.nan]:
            with self.assertRaises(ValueError):integer_counts(sp.csr_matrix([[bad]]))
        integer_counts(sp.csr_matrix([[0,1,200]]))
    def test_modified_outputs_cannot_be_resumed(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d);src=d/'input';src.write_text('raw');dst=d/'output'
            checkpoint(d,'s',{'a':1},[src],[dst],lambda:dst.write_text('result'))
            checkpoint(d,'s',{'a':1},[src],[dst],lambda:self.fail('should resume'))
            dst.write_text('changed')
            with self.assertRaises(RuntimeError):checkpoint(d,'s',{'a':1},[src],[dst],lambda:None)
    def test_aggregation_preserves_raw_counts(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d);X=sp.csr_matrix([[1,2,0],[3,0,4],[0,5,6],[7,8,9]])
            obs=pd.DataFrame({'sample':['CP1','CP1','Control1','Control1'],'condition':['CP','CP','Control','Control']},index=['a','b','c','d'])
            x=ad.AnnData(X,obs=obs,var=pd.DataFrame(index=['S100a11','G2','G3']));x.write_h5ad(d/'05_PT_raw_counts.h5ad')
            x.obs['PT_leiden_0.5']=pd.Categorical(['0','2','0','2']);x.write_h5ad(d/'06_PT_reclustered.h5ad')
            write_json(d/'ingest.json',{'source':'Cell Ranger filtered feature-barcode UMI matrices','sample_h5_sha256':{'fixture':'synthetic_unit_test_only'}})
            aggregate({'output_dir':str(d),'annotation':{'injury_pt_clusters':['2']}})
            ct=pd.read_csv(d/'pseudobulk/data/state_counts.csv.gz',index_col=0)
            np.testing.assert_array_equal(ct['CP1__Target'],[3,0,4]);np.testing.assert_array_equal(ct['Control1__OtherPT'],[0,5,6])
            total=pd.read_csv(d/'pseudobulk/data/allPT_counts.csv.gz',index_col=0)
            np.testing.assert_array_equal(total['CP1'],[4,2,4]);np.testing.assert_array_equal(total['Control1'],[7,13,15])
    @unittest.skipUnless(os.environ.get('GSE197266_TEST_RSCRIPT'),'Set GSE197266_TEST_RSCRIPT to run the statistical software check')
    def test_edger_paired_design_and_BH_families(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d)/'pseudobulk';(d/'data').mkdir(parents=True);rng=np.random.default_rng(31);models=['CP','FA','IRI','SO'];samples=['Control1','Control2']+[m+str(i) for m in models for i in [1,2]]
            genes=['S100a11']+[f'gene_{i}' for i in range(249)];rows=[];columns=[]
            for s in samples:
                cond=s.rstrip('12')
                for state in ['OtherPT','Target']:
                    vals=rng.negative_binomial(10,.2,len(genes)).astype(int)
                    vals[0]=int(rng.poisson(60 if state=='Target' else 30))
                    columns.append(vals);rows.append({'pb_id':s+'__'+state,'sample':s,'condition':cond,'state':state,'n_cells':4 if cond=='Control' and state=='Target' else 80,'library_size':int(vals.sum())})
            ct=pd.DataFrame(np.array(columns).T,index=genes,columns=[r['pb_id'] for r in rows]);ct.to_csv(d/'data/state_counts.csv.gz')
            pd.DataFrame(rows).to_csv(d/'data/state_metadata.csv',index=False)
            total=pd.DataFrame({s:ct[[s+'__OtherPT',s+'__Target']].sum(axis=1) for s in samples});total.to_csv(d/'data/allPT_counts.csv.gz')
            pd.DataFrame({'sample':samples,'condition':[s.rstrip('12') for s in samples]}).to_csv(d/'data/allPT_metadata.csv',index=False)
            from common import sha
            write_json(d/'data/provenance.json',{'source':'genuine_CellRanger_UMI','test_fixture':True,'integer_validation':True,'count_conservation':True,
              'pseudobulk_sha256':{n:sha(d/'data'/n) for n in ['state_counts.csv.gz','state_metadata.csv','allPT_counts.csv.gz','allPT_metadata.csv']}})
            write_json(d/'settings.json',{'models':models,'gene':'S100a11','control':'Control','min_cells_per_state':20,'min_pairs_per_model':2})
            subprocess.run([os.environ['GSE197266_TEST_RSCRIPT'],str(ROOT/'code/edgeR_analysis.R'),str(d)],check=True,stdout=subprocess.DEVNULL)
            design=pd.read_csv(d/'results/paired_design.csv',index_col=0)
            self.assertEqual(design.shape,(16,12));self.assertEqual(np.linalg.matrix_rank(design),12)
            result=pd.read_csv(d/'results/S100a11_paired_by_model.csv')
            self.assertTrue(result.status.eq('tested').all());self.assertTrue(result.n_pairs.eq(2).all())
            p=result.PValue.to_numpy();order=np.argsort(p);expected=np.empty(4);expected[order]=np.minimum(1,np.minimum.accumulate((p[order]*4/np.arange(1,5))[::-1])[::-1])
            np.testing.assert_allclose(result.BH_target_model_family,expected,rtol=1e-10)
            alltab=pd.read_csv(d/'results/Target_vs_OtherPT_CP_all_genes.csv')
            self.assertIn('FDR',alltab);self.assertEqual(len(alltab),250)
            from figures import plot_statistics
            plot_statistics(d.parent)
            self.assertTrue((d.parent/'figures/06_target_pseudobulk.pdf').is_file())
            self.assertTrue((d/'results/target_sample_effects.csv').is_file())
            # An unavailable model must be recorded as untested, not assigned P=1.
            metadata=pd.DataFrame(rows);metadata.loc[(metadata.condition=='FA')&(metadata.state=='Target'),'n_cells']=19
            metadata.to_csv(d/'data/state_metadata.csv',index=False)
            subprocess.run([os.environ['GSE197266_TEST_RSCRIPT'],str(ROOT/'code/edgeR_analysis.R'),str(d)],check=True,stdout=subprocess.DEVNULL)
            failed=pd.read_csv(d/'results/S100a11_paired_by_model.csv').set_index('model').loc['FA']
            self.assertEqual(failed.status,'insufficient_sample_pairs');self.assertTrue(pd.isna(failed.PValue))
if __name__=='__main__':unittest.main(verbosity=2)

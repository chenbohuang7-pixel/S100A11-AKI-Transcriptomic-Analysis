"""Run local/static and temporary synthetic checks; never download research data."""
from pathlib import Path
import os,shutil,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
env=os.environ.copy()
r=env.get('GSE197266_TEST_RSCRIPT') or shutil.which('Rscript')
if r:env['GSE197266_TEST_RSCRIPT']=r
else:print('Rscript unavailable: R-dependent test will be explicitly skipped.',flush=True)
for command in [[sys.executable,'tests/verify_bundle.py'],[sys.executable,'tests/test_integrity.py'],[sys.executable,'run_analysis.py','--stage','plan']]:
    subprocess.run(command,cwd=ROOT,env=env,check=True)
if r:
    subprocess.run([r,'-e','invisible(parse("code/edgeR_analysis.R")); cat("R syntax PASS\\n")'],cwd=ROOT,check=True)

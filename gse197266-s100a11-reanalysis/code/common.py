from pathlib import Path
import json,hashlib,datetime
ROOT=Path(__file__).resolve().parents[1]
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write_json(path,value):
    Path(path).parent.mkdir(exist_ok=True,parents=True)
    Path(path).write_text(json.dumps(value,indent=2,ensure_ascii=False),encoding='utf-8')
def load_config(path):
    path=Path(path).resolve();cfg=json.loads(path.read_text(encoding='utf-8'));cfg['_config_path']=str(path)
    for key in ['output_dir','cellranger_root']:
        p=Path(cfg[key]);cfg[key]=str(p if p.is_absolute() else path.parent/p)
    if cfg['alignment'].get('transcriptome'):
        p=Path(cfg['alignment']['transcriptome']);cfg['alignment']['transcriptome']=str(p if p.is_absolute() else path.parent/p)
    if cfg['doublets']['policy'] not in ['remove','annotate']:raise ValueError('Unknown doublet policy')
    if len(set(cfg['pseudobulk']['models']))!=len(cfg['pseudobulk']['models']):raise ValueError('Duplicated models')
    return cfg
def checkpoint(out,name,params,inputs,outputs,action):
    out=Path(out);state=out/'checkpoints'/f'{name}.json'
    inputs=[Path(p) for p in inputs];outputs=[Path(p) for p in outputs]
    for p in inputs:
        if not p.is_file():raise FileNotFoundError(p)
    signature={'parameters':params,'inputs':{str(p):sha(p) for p in inputs}}
    if state.exists():
        previous=json.loads(state.read_text(encoding='utf-8'))
        if previous['signature']!=signature:raise RuntimeError(f'{name}: inputs/settings changed. Use a new output_dir to avoid mixing analyses.')
        if not all(p.exists() and previous['outputs'].get(str(p))==sha(p) for p in outputs):raise RuntimeError(f'{name}: recorded output missing/modified. Use a new output directory.')
        print('Verified checkpoint:',name,flush=True);return
    if any(p.exists() for p in outputs):raise RuntimeError(f'{name}: untracked existing output. Inspect it and use a new output directory.')
    print('Running:',name,flush=True);action()
    if not all(p.exists() for p in outputs):raise RuntimeError(f'{name}: expected output missing')
    write_json(state,{'signature':signature,'outputs':{str(p):sha(p) for p in outputs},'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})

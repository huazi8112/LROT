"""Reproduce Figure S9 and the paired omission at full scale, using local inputs only."""
from pathlib import Path
import os,sys,json,hashlib,argparse,ast,time
ROOT=Path(__file__).resolve().parents[2]
if not sys.flags.dont_write_bytecode or not __debug__:
    raise RuntimeError('Run with python -B, without -O')
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,required=True)
ap.add_argument('--raw',type=Path,help='Folder with the 5 DLPFC input files (prepare only)')
ap.add_argument('arm',choices=['prepare','fgw','full10','omit10','full05','omit05'])
args=ap.parse_args()
HERE=args.out.resolve()
if ROOT==HERE or ROOT in HERE.parents or HERE==Path.cwd().anchor:raise ValueError('Use an external working directory')
if args.arm=='prepare':
    HERE.mkdir(parents=True,exist_ok=False)
    for name in ['tmp','cache']:(HERE/name).mkdir()
elif not (HERE/'prepared.json').exists():raise ValueError('Run prepare first')
for key in ['TEMP','TMP','TMPDIR']:
    os.environ[key]=str(HERE/'tmp')
for key in ['MPLCONFIGDIR','NUMBA_CACHE_DIR','JOBLIB_TEMP_FOLDER','XDG_CACHE_HOME']:
    os.environ[key]=str(HERE/'cache')
os.environ.update(MPLBACKEND='Agg',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',NUMEXPR_NUM_THREADS='2')
def guard(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.bind'):
        raise PermissionError('This experiment is local only')
    if event=='open':
        filename,mode,flags=args
        if isinstance(filename,(str,bytes)) and flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND):
            file=Path(os.fsdecode(filename)).resolve()
            if not file.is_relative_to(HERE) and file!=Path(os.devnull).resolve():
                raise PermissionError('Writing outside the trial folder is disabled')
sys.addaudithook(guard)
sys.path[:0]=[str(ROOT),str(Path(__file__).resolve().parent)]
from paper_protocol.binding import bind,solve_locked,verify
from paper_protocol.archived_wrapper import arrayhash
from priors import load_priors,human_functions
import numpy as np
def read(path):
    return json.loads(path.read_text('utf8'))
def save(path,value):
    with path.open('x',encoding='utf8') as f:
        json.dump(value,f,ensure_ascii=False,allow_nan=False,indent=2)
def show(s):
    print(s,flush=True)

raw_hashes={
    "151507_filtered_feature_bc_matrix.h5": "686521ab02a68dfdd810c3cde26daea2257d016c8047859877ffb8c7ac5bdd01",
    "151507_tissue_positions_list.txt": "5c5be4dcd51c914bad02634f1ed2d96bd0c200ae487e236f644d94ded983efd0",
    "151508_filtered_feature_bc_matrix.h5": "48ab74b340c79f19070e433b8b7db67932a6e889d421a691f70293587fff0621",
    "151508_tissue_positions_list.txt": "cf10de46b124381a2cd28dbe3e8bdcfa469ceb5659f26de1039c9a5b9da1a257",
    "barcode_level_layer_map.tsv": "b5d81f0e61810bb74d8a02495eda8f84e0eb9335211dcdd03513d747036e5ca9"
}
refs={e['final_parameters']['gamma']:e for e in read(ROOT/'figures/supplement/inputs/S9.json')['provenance'] if e['driver']=='run_dlpfc_full_scale.py'}
assert set(refs)=={0,.05,.10} and all(e['accepted'] for e in refs.values())
full,omit,mask=load_priors('human')
score,rotate=human_functions()
fingerprint=verify()['solver_fingerprint']
def prepare():
    data=args.raw.resolve()
    for name,expected in raw_hashes.items():
        f=data/name
        assert f.resolve().parent==data and hashlib.sha256(f.read_bytes()).hexdigest()==expected,name
    driver=ROOT/'experiments/run_dlpfc_visium.py'
    body=ast.parse(driver.read_text(encoding='utf8')).body
    loader=next(f for f in body if isinstance(f,ast.FunctionDef) and f.name=='load_dlpfc_slice')
    env=dict(os=os,np=np,DATA_DIR=str(data),LAYER_ORDER=['L1','L2','L3','L4','L5','L6','WM'])
    exec(compile(ast.Module(body=[loader],type_ignores=[]),str(driver),'exec'),env)
    entries={}
    for k,sample,seed,n in [('A','151507',42,4221),('B','151508',99,4381)]:
        d=env['load_dlpfc_slice'](sample,target_spots=10**6,seed=seed)
        if k=='B':d['coords']=rotate(d['coords'],rotation_deg=2.,translation=.5)
        d['region_labels']=d['region_labels'].astype(np.int64,copy=False)
        assert d['expr'].shape==(n,33538)
        for name in ('coords','expr','region_labels'):
            assert arrayhash(d[name])==refs[0]['input_identity'][k][name],(k,name,arrayhash(d[name]))
            np.save(HERE/(k+'_'+name+'.npy'),d[name],allow_pickle=False)
        entries[k]=d
        show(k+' arrays agree with S9')
    a,b=entries.values()
    assert a['gene_names']==b['gene_names'] and len(set(mask)&set(a['gene_names']))==115
    save(HERE/'genes.json',a['gene_names'])
    meta={'raw_sha256':raw_hashes,'mask':mask,'solver':fingerprint}
    for name,db in [('full',full),('omit',omit)]:
        s,t=score(a,b,db)
        if name=='full':assert arrayhash(s)==refs[.1]['input_identity']['lr']
        np.save(HERE/(name+'.npy'),s,allow_pickle=False)
        idx={g.upper():i for i,g in enumerate(a['gene_names'])}
        ranks=sorted([(float(c)*a['expr'][:,idx[l]].sum(dtype=float)*b['expr'][:,idx[r]].sum(dtype=float),l,r,c) for (l,r),c in db.items() if l in idx and r in idx],reverse=True)
        assert [tuple(r[1:]) for r in ranks[:3]]==t[:3]
        meta[name]=dict(matrix_hash=arrayhash(s),raw_top_three=ranks[:3],rank_count=len(ranks),total=sum(x[0] for x in ranks),removed=next((x[0] for x in ranks if x[1:3]==('NTNG1','NTRK2')),0))
        del s
    save(HERE/'prepared.json',meta)
    show(meta['full']);show(meta['omit'])

def fit(arm):
    import psutil
    from sklearn.metrics import adjusted_rand_score
    g=0. if arm=='fgw' else (.1 if arm.endswith('10') else .05)
    prior=arm.rstrip('015')
    if prior=='omit':
        parent=read(HERE/('full'+arm[-2:])/'validated.json')
        assert parent['S9_match'] and parent['gamma']==g
    meta=read(HERE/'prepared.json')
    assert meta['raw_sha256']==raw_hashes and mask==meta['mask']
    genes=read(HERE/'genes.json')
    def section(k,n):
        fields={col:np.load(HERE/(k+'_'+col+'.npy'),mmap_mode='r',allow_pickle=False) for col in ('expr','coords','region_labels')}
        assert fields['expr'].shape==(n,33538)
        return dict(fields,n_spots=n,n_genes=len(genes),gene_names=genes)
    a,b=section('A',4221),section('B',4381)
    s=np.zeros((4221,4381)) if not g else np.load(HERE/(prior+'.npy'),mmap_mode='r',allow_pickle=False)
    ref=refs[g]
    expected=ref['input_identity'].copy()
    expected.update(gene_names_A=genes,gene_names_B=genes,params=dict(expected['params'],lr_gene_list=mask))
    if prior=='omit':
        assert meta['full']['matrix_hash']==expected['lr']
        expected['lr']=meta['omit']['matrix_hash']
        assert expected['lr']=='26dcaa6cdb93df6641440c378b5812c426175b8b23ec02c8abd850052bd8707d'
    key=hashlib.sha256(json.dumps(expected,sort_keys=True).encode()).hexdigest()
    assert (key==ref['key'])==(prior!='omit')
    show([arm,key,'available GB',psutil.virtual_memory().available/1e9])
    w=bind(HERE/arm)
    P,_=solve_locked(w,a,b,s,expected,alpha=.5,beta=.3,gamma=g,max_iter=200,lr_gene_list=mask,verbose=False)
    assert key==w.calls[-1]['key']
    rec=read(w.E/(key+'.json'));d=rec['diagnostics']
    assert rec['accepted'] and 'exact_checkpoint_reuse' not in rec and rec['input_identity']==expected
    assert d['outer_converged'] and all(e['converged'] for e in d['inner_history'])
    assert P.shape==(4221,4381) and np.isfinite(P).all() and P.min()>=0
    err=[float(np.max(np.abs(P.sum(i)-1/n))) for i,n in ((1,4221),(0,4381))]
    assert max(err)<=1.e-8 and max(err[0]*4221,err[1]*4381)<=1.e-5
    ya,yb=a['region_labels'],b['region_labels']
    votes=np.column_stack([P[:,yb==i].sum(1) for i in range(7)])
    pred=votes.argmax(1)
    entropy=0.
    for start in range(0,len(P),128):
        Q=P[start:start+128];Q=Q/Q.sum(1,keepdims=True)
        entropy-=float(np.sum(Q*np.log(np.maximum(Q,1e-300))))/len(P)
    metrics=dict(soft_acc=float((pred==ya).mean()),soft_ari=float(adjusted_rand_score(ya,pred)),same_mass=float(votes[np.arange(len(P)),ya].sum()/P.sum()),entropy=entropy)
    assert max(abs(rec['metrics'][k]-v) for k,v in metrics.items())<1e-11
    delta={k:v-ref['metrics'][k] for k,v in rec['metrics'].items()}
    if prior!='omit':assert max(map(abs,delta.values()))<1.e-7,delta
    np.save(HERE/arm/'prediction.npy',pred,allow_pickle=False)
    result=dict(arm=arm,gamma=g,prior=prior,key=key,metrics=rec['metrics'],correct=int(sum(pred==ya)),S9_match=prior!='omit',minus_S9=delta,marginal_errors=err,updates=len(d['inner_history']),plan_hash=arrayhash(P))
    if prior=='omit':
        other=np.load(HERE/('full'+arm[-2:])/'prediction.npy',allow_pickle=False)
        result.update(changed=int(sum(pred!=other)),gained=int(sum((pred==ya)&(other!=ya))),lost=int(sum((pred!=ya)&(other==ya))))
        result['minus_full']={k:v-parent['metrics'][k] for k,v in rec['metrics'].items()}
        assert result['gained']-result['lost']==result['correct']-parent['correct']
    save(HERE/arm/'validated.json',result)
    show(result)

if args.arm=='prepare':prepare()
else:fit(args.arm)

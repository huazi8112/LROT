"""Measure the two pinned STAligner CPU fits on the saved PCA/graph inputs."""
from pathlib import Path
import argparse,ast,hashlib,importlib,importlib.metadata,inspect,json,os,sys,threading,time
HERE = Path(__file__).resolve().parent
R = HERE.parents[1]
PIN=R/'provenance/f3_staligner'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,data):
    q=p.with_suffix('.tmp');q.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8');q.replace(p)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def input_data(case):
    import numpy as np
    from scipy.spatial.distance import cdist
    from sklearn.metrics import adjusted_rand_score
    if case=='simulation':
        inp=PIN;record=read(inp/'input_identity.json')
        expected_input=record['training_input_sha256']
        assert sha(inp/'ordered_inputs.npz')==record['ordered_input_npz_sha256']
        with np.load(inp/'ordered_inputs.npz',allow_pickle=False) as z:la,lb=z['A_region_labels'],z['B_region_labels']
        archived=np.load(inp/'embedding_a.npy',allow_pickle=False)
    else:
        inp=R/'provenance/dlpfc_comparators/151507-151508'
        expected_input=read(inp/'preparation.json')['actual_training_input_sha256']
        with np.load(inp/'ordered_labels.npz',allow_pickle=False) as z:la,lb=z['A_labels'],z['B_labels']
        archived=np.load(inp/'embedding.npy',allow_pickle=False)
    assert sha(inp/'actual_training_input.npz')==expected_input
    with np.load(inp/'actual_training_input.npz',allow_pickle=False) as z:
        x, names, batch, edges = [z[k] for k in ('X','obs_names','batch','edgeList')]
    assert x.shape==(2000,50) and edges.shape==(2,24000)
    ar=lb[cdist(archived[:1000],archived[1000:]).argmin(1)]
    expected_accuracy=float((ar==la).mean());expected_ari=float(adjusted_rand_score(la,ar))
    assert expected_accuracy==(.930 if case=='simulation' else .586)
    return x, names, batch, edges, la, lb, archived, ar, expected_input, expected_accuracy, expected_ari


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=['simulation','tissue'])
    p.add_argument('--source-dir', type=Path, help='Parent of the locally available STAligner source directory')
    p.add_argument('--out', type=Path, help='New output directory outside the package')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--check-inputs', action='store_true', help='Verify bundled graph/PCA and archived embedding scores; no STAligner installation needed')
    mode.add_argument('--measure', action='store_true', help='Perform a fresh 1000-step CPU fit after preflight')
    args=p.parse_args()
    if not __debug__: p.error('Run without Python optimization so all hash and numerical checks are enabled')
    for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[var]='1'
    inputs = input_data(args.case)
    if args.check_inputs:
        print(json.dumps(dict(case=args.case,input_sha256=inputs[-3],archived_accuracy=inputs[-2],
                              archived_ARI=inputs[-1],training_executed=False)))
        return
    if not args.source_dir or not args.out: p.error('Supply --source-dir and --out for package preflight or training')
    if os.environ.get('PYTHONHASHSEED')!='0': p.error('Start Python with PYTHONHASHSEED=0')
    source_parent=args.source_dir.resolve()
    out=args.out.resolve()
    if out==R or R in out.parents: p.error('--out must be outside the package')
    out.mkdir(parents=True,exist_ok=False)
    for name in ['MPLCONFIGDIR','NUMBA_CACHE_DIR','TORCH_HOME','TORCH_EXTENSIONS_DIR','XDG_CACHE_HOME','TMP','TEMP']:
        path=out/'cache'/name;path.mkdir(parents=True,exist_ok=True);os.environ[name]=str(path)
    os.environ.update(MPLBACKEND='Agg',CUDA_VISIBLE_DEVICES='',PYTHONDONTWRITEBYTECODE='1')
    version=read(PIN/'environment.json')
    source=source_parent/'STAligner'
    for n,h in version['installed_source_sha256'].items():assert sha(source/n)==h,n
    versions={p:importlib.metadata.version(p) for p in version['packages'] if p!='STAligner'}
    assert all(version['packages'][p]==v for p,v in versions.items())
    sys.path.insert(0,str(source_parent))
    import numpy as np,pandas as pd,anndata as an,torch,psutil
    from scipy import sparse
    from scipy.spatial.distance import cdist
    from sklearn.metrics import adjusted_rand_score
    from threadpoolctl import threadpool_limits
    import STAligner as sta
    module=importlib.import_module('STAligner.train_STAligner')
    assert Path(module.__file__).resolve().parent==source.resolve()
    mnn=importlib.import_module('STAligner.mnn_utils')
    assert not getattr(mnn,'_has_hnswlib',False) and not getattr(mnn,'_has_annoy',False)
    threadpool_limits(1)
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.use_deterministic_algorithms(True,warn_only=False)
    torch.backends.cudnn.deterministic=True;torch.backends.cudnn.benchmark=False;torch.backends.mkldnn.deterministic=True
    x, names, batch, edges, la, lb, archived, ar, expected_input, expected_accuracy, expected_ari = inputs
    ad=an.AnnData(X=sparse.csr_matrix(x))
    ad.obs_names=names.tolist()
    ad.obs['batch_name']=pd.Categorical(batch)
    ad.uns['edgeList']=edges
    # Apply the same local dict_keys compatibility conversion as the archived
    # DLPFC driver. Observe the existing optimizer.step to count completed steps.
    driver=R/'experiments/train_dlpfc_staligner.py'
    comp=next(q for q in ast.parse(driver.read_text(encoding='utf-8')).body if isinstance(q,ast.ClassDef) and q.name=='Instrument')
    env={'ast':ast};exec(compile(ast.Module(body=[comp],type_ignores=[]),str(driver),'exec'),env)
    tree=env['Instrument']().visit(ast.parse(inspect.getsource(sta.train_STAligner)));ast.fix_missing_locations(tree)
    steps=[];losses=[]
    def capture(epoch,loss,model):
        steps.append(int(epoch));losses.append(float(loss.detach().cpu()))
        if len(steps)%250==0:print('EPOCH',args.case,len(steps),flush=True)
    ns=dict(module.__dict__);ns.update(_capture=capture,tqdm=lambda i:i);exec(compile(tree,'<verified train with step observation>','exec'),ns)
    report=dict(case=args.case,preflight=True,training_executed=False,input_shape=list(ad.shape),edge_shape=list(ad.uns['edgeList'].shape),
                input_sha256=expected_input,reference_accuracy=expected_accuracy,reference_ARI=expected_ari,
                source_hashes=version['installed_source_sha256'],packages=versions,torch_threads=torch.get_num_threads(),
                interop=torch.get_num_interop_threads(),strict_deterministic=True,run_directory=out.name)
    write(out/'preflight.json',report)
    if not args.measure:
        print('VERIFIED',args.case,expected_accuracy,expected_ari,flush=True);return
    proc=psutil.Process();initial=proc.memory_info();samples=[int(initial.rss)];event=threading.Event()
    def poll():
        while not event.wait(.01):samples.append(int(proc.memory_info().rss))
    observer=threading.Thread(target=poll);observer.start()
    start=time.perf_counter()
    try:ns['train_STAligner'](ad,n_epochs=1000,lr=.001,verbose=False,device='cpu',random_seed=666,knn_neigh=50)
    finally:
        seconds=time.perf_counter()-start;finish=proc.memory_info();samples.append(int(finish.rss));event.set();observer.join()
    assert steps==list(range(1000)) and np.isfinite(losses).all()
    emb=ad.obsm['STAligner'];np.save(out/'embedding.npy',emb);write(out/'training_loss.json',losses)
    pred=lb[cdist(emb[:1000],emb[1000:]).argmin(1)];acc=float((pred==la).mean());ari=float(adjusted_rand_score(la,pred))
    report.update(training_executed=True,accuracy=acc,ARI=ari,training_steps=1000,pretrain=500,joint=500,
        predicted_labels_equal_archived=bool(np.array_equal(pred,ar)),embedding_equal_archived=bool(np.array_equal(emb,archived)),embedding_sha256=sha(out/'embedding.npy'),
        wall_seconds=seconds,baseline_rss_bytes=int(initial.rss),sampled_solve_peak_rss_bytes=max(samples),
        os_lifetime_peak_working_set_bytes=getattr(finish,'peak_wset',None),poll_interval_seconds=.01,observations=len(samples),
        scope='Training-function call on already prepared, hash-verified PCA/graph input through returned embedding; excludes import, PCA/graph preparation, model file writing and label scoring. CPU, prescribed one thread; observation of optimizer steps and loss included.')
    write(out/'measurement.json',report)
    assert report['predicted_labels_equal_archived'] and acc==expected_accuracy and abs(ari-expected_ari)<1e-12
    print('ACCEPTED',args.case,'seconds',seconds,'peak MiB',max(samples)/2**20,'embedding equality',report['embedding_equal_archived'],flush=True)

if __name__=='__main__':main()

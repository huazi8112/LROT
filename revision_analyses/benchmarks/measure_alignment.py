"""Measure one CPU transport alignment on the archived simulation or a prepared DLPFC pair."""
import argparse
import gc
import hashlib
import importlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import sys
import threading
import time
import types

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SIM = ROOT / 'provenance/f3_staligner'
COMPARATORS = ROOT / 'provenance/comparator_audit'
HELPERS = {
    'PASTE': 'd2d97e3e1e230035ee20bee0eac8e13ac0a1b52ff3460b7a5bfbfd94b373e9a8',
    'PASTE2': 'edd18cab09a55ba2a28c11951f4652ed9e547aa1785d4c8ddbbce6f8decfc532',
}
FIT_COORDS = {
    '151507-151508':'42a8e5917d455de8408523ccb1433e4b937d8ccc9d294efd16aad560829e3745',
    '151508-151509':'6f2d4281fa6445009e32adc8cee101e4fdd406a25d6dd6a2bdc654c00c86cd96',
}
SIM_ACCURACY = {'FGW':0.711,'LROT':0.712,'PASTE':0.199,'PASTE2':0.673}


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def check(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def simulation():
    import numpy as np
    file = SIM / 'ordered_inputs.npz'
    expected = read(SIM/'input_identity.json')['ordered_input_npz_sha256']
    check(digest(file)==expected, 'Simulation ordered-input hash mismatch')
    with np.load(file, allow_pickle=False) as z:
        sections = [dict(coords=z[s+'_coords'], expr=z[s+'_expr'], region_labels=z[s+'_region_labels'],
                         gene_names=z[s+'_genes'].tolist(), n_spots=1000, n_genes=150) for s in ('A','B')]
    return sections, {'ordered_input_npz_sha256':expected}


def cortex(pair, folder):
    import numpy as np
    sys.path.insert(0, str(ROOT/'experiments'))
    from dlpfc_input_loader import arrayhash
    expected = read(ROOT/'provenance/dlpfc_comparators'/pair/'input_identity.json')
    sections = []
    for s in ('A','B'):
        with np.load(folder/(s+'.npz'), allow_pickle=False) as z:
            d = {k:z[k] for k in ('coords','expr','labels','genes','barcodes')}
        source = expected[s]
        pins = {'expr':source['arrays']['expr'], 'labels':source['arrays']['region_labels'],
                'barcodes':source['barcodes_sha256'], 'genes':source['gene_names_sha256'],
                'coords':source['arrays']['coords'] if s=='A' else FIT_COORDS[pair]}
        for name, value in pins.items():
            check(arrayhash(d[name])==value, f'DLPFC ordered {s} {name} hash mismatch')
        sections.append(dict(coords=d['coords'], expr=d['expr'], region_labels=d['labels'],
                             gene_names=d['genes'].tolist(), n_spots=len(d['labels'])))
    return sections, {'pair':pair,'target_fit_coordinates_sha256':FIT_COORDS[pair]}


def observe(function, *args, **kwargs):
    import psutil
    gc.collect()
    process = psutil.Process()
    done = threading.Event()
    samples = [process.memory_info().rss]

    def poll():
        while not done.wait(.01):
            samples.append(process.memory_info().rss)

    worker = threading.Thread(target=poll)
    worker.start()
    start = time.perf_counter()
    try:
        result = function(*args, **kwargs)
    finally:
        seconds = time.perf_counter()-start
        end = process.memory_info()
        samples.append(end.rss)
        done.set()
        worker.join()
    return result, dict(wall_seconds=seconds, baseline_rss_bytes=samples[0],
                        sampled_peak_rss_bytes=max(samples), observations=len(samples), poll_seconds=.01,
                        os_lifetime_peak_bytes=getattr(end, 'peak_wset', None))


def shared(method, a, b, out, check_only=False):
    import numpy as np
    sys.path.insert(0, str(ROOT))
    from paper_protocol.binding import bind, solve_locked
    wrapper = bind(out/'solver')
    gamma = .1 if method=='LROT' else 0.
    start = time.perf_counter()
    if gamma:
        strength, _ = wrapper.core.compute_lr_strength_matrix(a,b,wrapper.core.LR_DB)
    else:
        strength = np.zeros((a['n_spots'],b['n_spots']))
    prior_seconds = time.perf_counter()-start if gamma else None
    original = wrapper.actual
    calls = []

    def timed(*args, **kwargs):
        result, record = observe(original,*args,**kwargs)
        calls.append(record)
        return result

    wrapper.actual = timed
    identity = read(HERE/'identities'/f'seed42_{method}.json')
    if check_only:
        def skip_solver(*args, **kwargs):
            return None, []
        wrapper.solver = skip_solver
    plan, history = solve_locked(wrapper,a,b,strength,identity,alpha=.5,beta=.3,gamma=gamma,max_iter=200,verbose=False)
    if check_only:
        check(not calls, 'Protocol preflight unexpectedly executed the numerical solver')
        return None, dict(locked_solver_identity_verified=True,fit_executed=False,method=method)
    last = read(wrapper.E/(wrapper.calls[-1]['key']+'.json'))
    diagnostics = last['diagnostics']
    check(len(calls)==1 and last['accepted'] and diagnostics['success'], 'Expected one accepted bound solver call')
    check(len(history)==diagnostics['outer_iterations']==len(diagnostics['inner_history']), 'Iteration count mismatch')
    return plan, dict(**calls[0], prior_preparation_seconds=prior_seconds, iterations=len(history),
                      iteration_unit='outer update', inner_iterations=[h['iterations'] for h in diagnostics['inner_history']],
                      stop_reason=diagnostics['stop_reason'], solver_fingerprint=wrapper.fingerprint)


def external(method, source_parent, a, b, simulated):
    import numpy as np
    from anndata import AnnData
    source = source_parent/method/(method+'.py')
    helper = source.with_name('helper.py')
    pins = read(COMPARATORS/'environment.json')['implementations']
    key = 'paste_math/PASTE.py' if method=='PASTE' else 'paste2/PASTE2.py'
    check(digest(source)==pins[key] and digest(helper)==HELPERS[method], 'Comparator source or helper hash mismatch')
    sys.path.insert(0, str(source_parent))
    if method=='PASTE2':
        # The archived KL-only recipe defers an unused GLM-PCA import.
        marker = 'from .glmpca import glmpca'
        code = helper.read_text(encoding='utf8')
        check(code.count(marker)==1, 'Unexpected optional GLM-PCA import')
        module = types.ModuleType('PASTE2.helper')
        module.__package__ = 'PASTE2'
        module.__file__ = str(helper)
        sys.modules[module.__name__] = module
        code = code.replace(marker,'def glmpca(*args,**kwargs):\n    raise RuntimeError("GLM-PCA requested in a KL alignment")')
        exec(compile(code,str(helper),'exec'),module.__dict__)
    module = importlib.import_module(method+'.'+method)
    check(Path(module.__file__).resolve()==source, 'Unexpected comparator import')
    def annotated(section, side):
        x = AnnData(section['expr'] if simulated else section['expr'].astype(np.float64))
        x.var_names = section['gene_names']
        if simulated:
            x.obs_names = [f'{side}_{i:04d}' for i in range(len(x))]
        x.obsm['spatial'] = section['coords']
        return x
    aa, bb = annotated(a,'A'), annotated(b,'B')
    pa, pb = np.ones(len(aa))/len(aa), np.ones(len(bb))/len(bb)
    arguments = dict(alpha=.1,dissimilarity='kl',verbose=False)
    if simulated or method=='PASTE2':
        arguments.update(a_distribution=pa,b_distribution=pb)
    if method=='PASTE':
        function = module.pairwise_align
        arguments['numItermax'] = 200
        if simulated:
            arguments.update(norm=False,gpu_verbose=False)
    else:
        function = module.partial_pairwise_align
        arguments['s'] = float(min(pa.sum(),pb.sum())) if simulated else 1.
        if simulated:
            arguments['norm'] = True
    callback = 'my_fused_gromov_wasserstein' if method=='PASTE' else 'partial_fused_gromov_wasserstein'
    original = getattr(module, callback)
    log_lengths = []
    def capture(*args, **kwargs):
        result = original(*args, **kwargs)
        log_lengths.append(len(result[1]['loss']))
        return result
    # Historical tissue timing did not instrument the package loss history.
    if simulated:
        setattr(module, callback, capture)
    try:
        plan, record = observe(function, aa, bb, **arguments)
    finally:
        if simulated:
            setattr(module, callback, original)
    if simulated:
        check(len(log_lengths)==1 and log_lengths[0]>0, 'Missing native loss history')
        record.update(iterations=log_lengths[0]-(1 if method=='PASTE' else 0),
                      iteration_unit='conditional-gradient step')
    else:
        record.update(iterations=None,iteration_unit='not collected in this timing call')
    return plan, dict(**record,solver_source_sha256=pins[key],helper_sha256=HELPERS[method])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=['simulation', *FIT_COORDS])
    p.add_argument('--method',choices=list(SIM_ACCURACY))
    p.add_argument('--inputs',type=Path,help='Prepared DLPFC directory containing A.npz and B.npz')
    p.add_argument('--source-dir',type=Path,help='Parent of the hash-matched PASTE/ or PASTE2/ source tree')
    p.add_argument('--out',type=Path,help='New output directory outside the package')
    action = p.add_mutually_exclusive_group()
    action.add_argument('--measure',action='store_true',help='Start one fresh numerical alignment')
    action.add_argument('--check-protocol',action='store_true',help='Verify a seed-42 shared-solver input and prior against the locked record, without fitting')
    args = p.parse_args()
    simulated = args.case=='simulation'
    if not simulated and not args.inputs:
        p.error('DLPFC cases require --inputs')
    for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[name] = '2'
    sections, identity = simulation() if simulated else cortex(args.case,args.inputs)
    if args.check_protocol and (not simulated or args.method not in ('FGW','LROT')):
        p.error('--check-protocol requires simulation and --method FGW or LROT')
    if not args.measure and not args.check_protocol:
        print(json.dumps({'inputs_verified':True,'fit_executed':False,**identity},indent=2))
        return
    if not args.method or not args.out:
        p.error('The requested operation requires --method and --out')
    if not simulated and args.method in ('FGW','LROT'):
        p.error('Use revision_analyses/prior/refit_dlpfc.py for shared-solver tissue fits')
    if args.method in HELPERS and not args.source_dir:
        p.error('PASTE and PASTE2 require --source-dir')
    out = args.out.resolve()
    if out==ROOT or ROOT in out.parents:
        p.error('--out must be outside the package')
    out.mkdir(parents=True,exist_ok=False)
    os.environ.update(MPLBACKEND='Agg',MPLCONFIGDIR=str(out/'matplotlib'),
                      NUMBA_CACHE_DIR=str(out/'numba'),CUDA_VISIBLE_DEVICES='')
    if args.check_protocol:
        _, record = shared(args.method,*sections,out,check_only=True)
        print(json.dumps(record))
        return
    import numpy as np
    from sklearn.metrics import adjusted_rand_score
    from threadpoolctl import threadpool_limits
    a,b = sections
    method = args.method
    with threadpool_limits(limits=2):
        if method in HELPERS:
            plan, record = external(method,args.source_dir.resolve(),a,b,simulated)
        else:
            plan, record = shared(method,a,b,out)
    labels = np.unique(b['region_labels'])
    predictions = labels[(plan @ np.stack([b['region_labels']==c for c in labels],axis=1)).argmax(1)]
    acc = float(np.mean(a['region_labels']==predictions))
    residual = float(max(abs(plan.sum(1)-1/len(plan)).max(),abs(plan.sum(0)-1/plan.shape[1]).max()))
    if simulated:
        reference = SIM_ACCURACY[method]
    else:
        historical = [r['accuracy'] for r in read(COMPARATORS/'experiments.json')
                      if r['dataset']==args.case and r['method']==method and r['parameters'].get('alpha')==.1
                      and r['parameters'].get('dissimilarity')=='kl' and r['record'].startswith('run_dlpfc_baselines/')]
        check(bool(historical) and len(set(historical))==1,'Ambiguous archived DLPFC accuracy')
        reference = historical[0]
    packages = ('numpy','scipy','scikit-learn','psutil','threadpoolctl') + (('anndata','POT') if method in HELPERS else ())
    passed = bool(np.isfinite(plan).all() and plan.min()>=-1e-12 and residual<=(1e-8 if simulated else 1e-7)
                  and abs(acc-reference)<1e-12)
    if simulated:
        passed = passed and record['iterations']=={'FGW':9,'LROT':9,'PASTE':20,'PASTE2':5}[method]
    record.update(case=args.case,method=method,numerical_threads=2,input_identity=identity,
                  training_epochs=0,accuracy=acc,reference_accuracy=reference,ARI=float(adjusted_rand_score(a['region_labels'],predictions)),
                  max_absolute_marginal_error=residual,accepted=passed,system=platform.platform(),
                  python=platform.python_version(),packages={k:importlib.metadata.version(k) for k in packages},
                  timing_scope='Bound numerical solver or native package alignment on prepared arrays; excludes scoring and file I/O.')
    (out/'measurement.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n',encoding='utf8')
    check(passed,'Fresh alignment failed the reference checks; see measurement.json')
    print(json.dumps({k:record[k] for k in ('method','accuracy','iterations','wall_seconds','sampled_peak_rss_bytes','accepted')}))


if __name__=='__main__':
    main()

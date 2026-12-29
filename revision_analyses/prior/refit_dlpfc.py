"""Four paired DLPFC leave-one-entry-out fits, with fresh-process resource observations."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import threading
import time

if not __debug__:
    raise RuntimeError("This refit requires assertion checks. Disable Python optimization (-O or -OO).")

for key in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='2'
os.environ.update(MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1')
import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(R))
from paper_protocol.binding import bind
from revision_analyses.prior.priors import human_functions, load_priors

PAIRS=['151507-151508','151508-151509','151669-151670','151670-151671']
ARMS=['full','omit','fgw']
TARGET=('NTNG1','NTRK2')
# Full-prior and FGW reference values at the precision reported in the study.
REF={
  '151507-151508':{'full':(.555,.344,4.9524,.3742),'fgw':(.570,.416,6.0119,.3766)},
  '151508-151509':{'full':(.455,.152,5.0401,.3476),'fgw':(.475,.191,6.0230,.3478)},
  '151669-151670':{'full':(.690,.400,5.4152,.5628),'fgw':(.672,.345,6.2253,.5575)},
  '151670-151671':{'full':(.756,.541,5.5751,.4980),'fgw':(.763,.543,6.3551,.5009)}}

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def save(p,v):
    t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8');t.replace(p)

def verify_inputs(data_root):
    entries = [row for row in read(R/'data/input_files.json')['files'] if row['dataset']=='dlpfc']
    checked = []
    for entry in entries:
        path = data_root / entry['path']
        if not path.is_file():
            raise FileNotFoundError(f"Missing DLPFC input: {entry['path']} under --data-root")
        checksum = digest(path)
        if checksum != entry['sha256'] or path.stat().st_size != entry['size_bytes']:
            raise ValueError(f"DLPFC input differs from the recorded study input: {entry['path']}")
        checked.append(dict(name=path.name, sha256=checksum, bytes=entry['size_bytes'],
                            reference_basis=entry['identity_basis']))
    if len(checked) != 13:
        raise ValueError("Expected 13 DLPFC inputs in the package data manifest")
    return checked


def prepare(out, data_root, checked):
    # Import only installed local numerical packages. Mutable runtime caches
    # are placed inside this new experiment directory.
    os.environ.update(MPLCONFIGDIR=str(out/'mpl'),NUMBA_CACHE_DIR=str(out/'numba'))
    sys.path.insert(0,str(R/'experiments'))
    from dlpfc_input_loader import load_dlpfc_input,arrayhash
    save(out/'raw_input_check.json', {'verified_files':checked})
    score, transform = human_functions()
    db, reduced, mask = load_priors('human')
    for pair in PAIRS:
        folder=out/pair;folder.mkdir()
        sa,sb=pair.split('-')
        a,ida=load_dlpfc_input(data_root,sa,42);b,idb=load_dlpfc_input(data_root,sb,99)
        # The accepted arrays use explicit 64-bit integer labels. np.int_ on
        # the locally installed Windows NumPy 1.x is 32-bit; the label values
        # and order are identical, and canonicalization reproduces their hashes.
        for sec,identity in [(a,ida),(b,idb)]:
            sec['region_labels']=sec['region_labels'].astype(np.int64,copy=False)
            identity['arrays']['region_labels']=arrayhash(sec['region_labels'])
        manifest={'A':ida,'B':idb,'human_gene_exclusion_mask':mask}
        source_identity=R/'provenance/dlpfc_comparators'/pair/'input_identity.json'
        if source_identity.exists():
            record=read(source_identity)
            for side,identity in [('A',ida),('B',idb)]:
                for k in ('sample','seed','spots','eligible_spots','raw_files','arrays','gene_names_sha256','barcodes_sha256'):
                    assert identity[k]==record[side][k],(pair,side,k)
        b['coords']=transform(b['coords'],rotation_deg=2.0,translation=0.5)
        for side,sec in [('A',a),('B',b)]:
            np.savez_compressed(folder/(side+'.npz'),expr=sec['expr'],coords=sec['coords'],labels=sec['region_labels'],
                                genes=np.array(sec['gene_names'],dtype=str),barcodes=np.array(sec['barcodes'],dtype=str))
            manifest[side]['fit_coordinates_sha256']=arrayhash(sec['coords'])
        variants={'full':db,'omit':reduced}
        rankings={}
        for k,d in variants.items():
            strength,top=score(a,b,d)
            np.save(folder/(k+'_strength.npy'),strength,allow_pickle=False)
            manifest[k+'_strength_sha256']=arrayhash(strength)
            rankings[k]=top
        manifest['prefit_top_ten']=rankings
        scores=[]
        for (l,r),wgt in db.items():
            if l in a['gene_names'] and r in b['gene_names']:
                sc=wgt*float(a['expr'][:,a['gene_names'].index(l)].sum(dtype=np.float64))*float(b['expr'][:,b['gene_names'].index(r)].sum(dtype=np.float64))
                scores.append((l,r,sc))
        term=next(v for l,r,v in scores if (l,r)==TARGET)
        manifest['removed_raw_contribution_fraction']=term/sum(v for _,_,v in scores)
        manifest['removed_raw_contribution']=term
        save(folder/'input.json',manifest)
        print('PREPARED',pair,flush=True)

def child(out,pair,arm):
    import psutil
    from threadpoolctl import threadpool_info
    f=out/pair;target=f/arm
    w=bind(target)
    inp=read(f/'input.json')
    def get(side):
        with np.load(f/(side+'.npz'),allow_pickle=False) as z:
            x=dict(expr=z['expr'],gene_names=z['genes'].tolist(),coords=z['coords'],region_labels=z['labels'],n_spots=len(z['labels']))
        assert w.arrayhash(x['expr'])==inp[side]['arrays']['expr']
        assert w.arrayhash(x['coords'])==inp[side]['fit_coordinates_sha256']
        return x
    a,b=get('A'),get('B')
    if arm=='fgw':strength=np.zeros((1000,1000))
    else:
        strength=np.load(f/(arm+'_strength.npy'),allow_pickle=False)
        assert w.arrayhash(strength)==inp[arm+'_strength_sha256']
    proc=psutil.Process();actual=w.actual; resource_calls=[]
    def timed(*args,**kwargs):
        event=threading.Event();initial=proc.memory_info();samples=[int(initial.rss)]
        def poll():
            while not event.wait(.01):samples.append(int(proc.memory_info().rss))
        observer=threading.Thread(target=poll);observer.start()
        started=time.perf_counter()
        try:return actual(*args,**kwargs)
        finally:
            dt=time.perf_counter()-started;finish=proc.memory_info();samples.append(int(finish.rss))
            event.set();observer.join()
            resource_calls.append(dict(wall_seconds=dt,baseline_rss_bytes=int(initial.rss),sampled_solve_peak_rss_bytes=max(samples),
                os_lifetime_peak_working_set_bytes=getattr(finish, 'peak_wset', None),poll_interval_seconds=.01,observations=len(samples)))
    w.actual=timed
    plan,_=w.solver(a,b,strength,alpha=.5,beta=.3,gamma=0.0 if arm=='fgw' else .1,max_iter=200,
                    lr_gene_list=inp['human_gene_exclusion_mask'],verbose=False)
    key=w.calls[-1]['key'];rec=read(w.E/(key+'.json'));d=rec['diagnostics'];v=rec['metrics']
    assert rec['accepted'] and all(x['converged'] for x in d['inner_history'])
    measured=(v['soft_acc'],v['soft_ari'],v['entropy'],v['same_mass'])
    if arm in REF[pair]:
        ref=REF[pair][arm]
        assert all(abs(x-y)<0.5*10**(-n)+1e-9 for x,y,n in zip(measured,ref,(3,3,4,4))),(pair,arm,measured,ref)
    q=plan/plan.sum(axis=1,keepdims=True)
    preds=(q@np.eye(7)[b['region_labels']]).argmax(1)
    np.save(target/'layer_predictions.npy',preds,allow_pickle=False)
    info=dict(pair=pair,arm=arm,metrics=v,plan_array_sha256=w.arrayhash(plan),original_values_verified=(arm in REF[pair]),
              all_inner_accepted=True,outer_iterations=d['outer_iterations'],final_relative_plan_change=d['final_relative_plan_change'],
              max_abs_residual=max(d['row_max_abs'],d['col_max_abs']),max_relative_residual=max(d['row_max_relative'],d['col_max_relative']),
              solver_fingerprint=w.fingerprint,checkpoint=(w.E/(key+'.npz')).relative_to(out).as_posix(),resource_calls=resource_calls,
              threads=threadpool_info(),system=platform.platform(),python=sys.version,input_reference=(f/'input.json').relative_to(out).as_posix())
    save(target/'result.json',info)
    print('ACCEPTED',pair,arm,v,flush=True)

def aggregate(out):
    rows=[];comparison=[]
    for pair in PAIRS:
        f=out/pair;i=read(f/'input.json');group={}
        for arm in ['full','omit','fgw']:
            v=read(f/arm/'result.json');rows.append(v);group[arm]=v
        full,omit=group['full'],group['omit']
        with np.load(out/full['checkpoint']) as z:p=z['P']
        with np.load(out/omit['checkpoint']) as z:q=z['P']
        comparison.append(dict(pair=pair,full=full['metrics'],omit=omit['metrics'],matched_fgw=group['fgw']['metrics'],
                 delta_omit_minus_full={k:omit['metrics'][k]-v for k,v in full['metrics'].items()},
                 layer_predictions_changed=int(np.sum(np.load(f/'full/layer_predictions.npy')!=np.load(f/'omit/layer_predictions.npy'))),
                 plan_total_variation=float(abs(p-q).sum()/2),prefit_top_ten=i['prefit_top_ten'],
                 removed_raw_contribution_fraction=i['removed_raw_contribution_fraction']))
    save(out/'dlpfc_refits.json',dict(status='all_12_accepted',run=out.name,comparisons=comparison,observations=rows,
          measured_scope='wall clock and 10-ms sampled process RSS within the bound numerical solver call; OS process-lifetime peak given when available; one fresh process per arm, 2 numerical threads, one observation, excluding input loading, LR-score calculation and scoring.'))

def main():
    if len(sys.argv)==5 and sys.argv[1]=='--child':
        return child(Path(sys.argv[2]), sys.argv[3], sys.argv[4])
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, required=True,
                        help='Parent of dlpfc_data/ with the 13 recorded external study inputs')
    parser.add_argument('--out', type=Path, help='New output directory outside the package')
    parser.add_argument('--check-inputs', action='store_true',
                        help='Check File S1 and the raw input hashes without loading sections or fitting')
    args = parser.parse_args()
    if not args.check_inputs and args.out is None:
        parser.error('--out is required for fitting')
    data_root = args.data_root.resolve()
    checked = verify_inputs(data_root)
    load_priors('human')
    if args.check_inputs:
        print('Verified 13 DLPFC input files and both human prior worksheets.')
        return
    out = args.out.resolve()
    if out == R or R in out.parents:
        parser.error('--out must be a new directory outside the package')
    out.mkdir(parents=True, exist_ok=False)
    prepare(out, data_root, checked)
    for idx, pair in enumerate(PAIRS):
        order = [ARMS[(j+idx)%len(ARMS)] for j in range(len(ARMS))]
        for arm in order:
            print('RUNNING', pair, arm, flush=True)
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'--child',
                            str(out),pair,arm], check=True)
    aggregate(out)


if __name__=='__main__':
    main()

"""Matched leave-one-pair-out study on the archived, 1,000-spot mouse perturbation."""
import os
import datetime
import sys
import json
import hashlib
import argparse
from pathlib import Path

if not __debug__:
    raise RuntimeError("This refit requires assertion checks. Disable Python optimization (-O or -OO).")

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "2"
os.environ['MPLBACKEND'] = 'Agg'
import numpy as np

R = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(R))
from paper_protocol.binding import bind
from revision_analyses.prior.priors import load_priors


def save(path, value):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2,allow_nan=False), encoding='utf-8')
    tmp.replace(path)


def load_bound_mouse(w):
    """Return A, B, full LR matrix, parameters, validation record and historical P.

    w is an already bound paper_protocol wrapper; this function performs no fit.
    The six data-array identities and the full LR-matrix identity must match the
    recorded accepted mouse protocol before the caller receives any inputs.
    """
    archive = R/'lrot_output/arrays/lrot_data_real_visium.npz'
    record = json.loads((R/'provenance/mouse_perturbation/validation.json').read_text(encoding='utf-8'))
    reference = next(x for x in record['solver_evidence'] if x['gamma']==0.1)
    assert reference['accepted']
    assert w.fingerprint == reference['solver_fingerprint']
    h=w.arrayhash
    with np.load(archive,allow_pickle=False) as z:
        def section(prefix):
            genes=z[prefix+'_gene_names'].tolist()
            return dict(expr=z[prefix+'_expr'].astype(np.float32),gene_names=genes,
                        coords=z[prefix+'_coords'],region_labels=z[prefix+'_region_labels'],
                        n_spots=len(z[prefix+'_coords']),n_genes=len(genes))
        a,b=section('A'),section('B')
        saved_plan=z['P']
    for label,x in [('A',a),('B',b)]:
        for field in ('coords','expr','region_labels'):
            assert h(x[field])==reference['input_arrays'][label][field], (label,field)
    assert a['gene_names']==b['gene_names']
    strength,unused=w.core.compute_lr_strength_matrix(a,b,w.core.LR_DB)
    assert h(strength)==reference['lr_array_sha256']
    pms={k:v for k,v in reference['effective_parameters'].items() if k in ('alpha','beta','gamma','reg_ot','reg_gw','max_iter','lr_step','lr_gene_list')}
    return a,b,strength,pms,record,saved_plan


def main():
    archive=R/'lrot_output/arrays/lrot_data_real_visium.npz'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True, help='New output directory outside the package')
    parser.add_argument('--check-inputs', action='store_true',
                        help='Check archived arrays, full LR strength, priors and mask, without fitting')
    args = parser.parse_args()
    out = args.out.resolve()
    if out == R or R in out.parents:
        parser.error('--out must be a new directory outside the package')
    w=bind(out)
    h=w.arrayhash
    a,b,strength,pms,record,saved_plan=load_bound_mouse(w)
    reference=next(x for x in record['solver_evidence'] if x['gamma']==0.1)
    full, reduced, mask = load_priors('mouse')
    if list(full.items()) != list(w.core.LR_DB.items()) or sorted(w.core.ALL_LR_GENES) != mask:
        raise ValueError("File S1 differs from the numerical snapshot's full mouse prior or expression mask")
    if args.check_inputs:
        save(out/'input_check.json', dict(solver_fingerprint=w.fingerprint,
             arrays=reference['input_arrays'], full_strength_sha256=h(strength),
             full_pairs=len(full), reduced_pairs=len(reduced), expression_mask=mask))
        print('Verified archived mouse inputs, strength matrix, full and reduced priors and matched mask.')
        return
    rows=[]
    for (lig,rec),weight in full.items():
        if lig in a['gene_names'] and rec in b['gene_names']:
            lig_total=float(a['expr'][:,a['gene_names'].index(lig)].sum(dtype=np.float64))
            rec_total=float(b['expr'][:,b['gene_names'].index(rec)].sum(dtype=np.float64))
            rows.append(dict(ligand=lig,receptor=rec,weight=float(weight),raw_pre_fit_sum=float(weight)*lig_total*rec_total))
    rows.sort(key=lambda row:row['raw_pre_fit_sum'],reverse=True)
    raw_total=sum(x['raw_pre_fit_sum'] for x in rows)
    for i,x in enumerate(rows):x.update(original_rank=i+1,raw_pre_fit_fraction=x['raw_pre_fit_sum']/raw_total)
    assert pms['lr_gene_list'] is None   # original 109-symbol mask is derived from core.ALL_LR_GENES
    result={'status':'in_progress','solver_fingerprint':w.fingerprint,'input_sha256':reference['input_arrays'],
            'archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),
            'full_strength_sha256':reference['lr_array_sha256'],'source_validation_metrics':record['metrics'],
            'original_gene_exclusion_mask':w.core.ALL_LR_GENES,'source_rankings':rows,
            'common_parameters':reference['effective_parameters'],'run_directory':out.name,'fits':{}}
    result['saved_plan_sha256']=h(saved_plan)
    def metrics(P):
        q=P/P.sum(axis=1,keepdims=True)
        return dict(row_entropy_nats=float(-(q*np.log(np.maximum(q,1e-300))).sum(axis=1).mean()),
                    expression_transport_cost=float(w.core.compute_ot_cost(P,a['expr'],b['expr'])),
                    diagonal_mass=float(np.trace(P)),mean_max_row=float(q.max(axis=1).mean()))
    result['saved_full_plan_metrics']=metrics(saved_plan)
    result['saved_full_plan_matches_published_display']=(
        round(result['saved_full_plan_metrics']['row_entropy_nats'],4)==round(record['metrics']['LROT']['entropy'],4)
        and round(result['saved_full_plan_metrics']['expression_transport_cost'],5)==round(record['metrics']['LROT']['cost'],5))
    # Archived expression is hash-bound, but the plan bundled in the same file
    # can be historical. The control below is fitted anew and verified against
    # the independently certified result; this archived plan is not the control.
    # The leave-one-out arm uses the SAME full expression mask. The bound core
    # recomputes the raw sum and all LR normalizations separately for each arm.
    save(out/'study.json',result)
    for name,db in [('omit_Ntng1_Ntrk2',reduced),('full',full)]:
        strength,top=w.core.compute_lr_strength_matrix(a,b,db)
        print('FIT',name,'at',datetime.datetime.now().isoformat(),flush=True)
        P,_=w.solver(a,b,strength,**pms)
        keyrec=w.calls[-1]['key']
        evidence=json.loads((w.E/(keyrec+'.json')).read_text(encoding='utf-8'))
        d=evidence['diagnostics']
        assert evidence['accepted'] and d['outer_converged'] and d['final_relative_plan_change']<1e-5
        assert all(x['converged'] for x in d['inner_history'])
        m=metrics(P)
        if name=='full':
            for field,ref_field,factor in [('row_entropy_nats','entropy',4),('expression_transport_cost','cost',5)]:
                assert round(m[field],factor)==round(record['metrics']['LROT'][ref_field],factor), (field,m[field],record['metrics']['LROT'][ref_field])
        result['fits'][name]=dict(metrics=m,top_pairs=top,plan_sha256=h(P),strength_sha256=h(strength),evidence_key=keyrec,
             final_relative_plan_change=d['final_relative_plan_change'],outer_iterations=d['outer_iterations'],
             row_max_relative=d['row_max_relative'],col_max_relative=d['col_max_relative'],
             row_max_abs=d['row_max_abs'],col_max_abs=d['col_max_abs'],all_inner_accepted=True,
             against_saved_full=dict(plan_L1=float(abs(P-saved_plan).sum()),row_argmax_changes=int(
                  (P.argmax(1)!=saved_plan.argmax(1)).sum())))
        if name=='omit_Ntng1_Ntrk2':reduced_plan=P.copy()
        if name=='full':
            result['direct_recomputed_plan_comparison']={'row_argmax_changes':int((P.argmax(1)!=reduced_plan.argmax(1)).sum()),
                      'total_variation':float(np.abs(P-reduced_plan).sum()/2),'max_entry_difference':float(np.abs(P-reduced_plan).max())}
        save(out/'study.json',result)
    result['status']='both_accepted'
    save(out/'study.json',result)
    print('ACCEPTED',out,flush=True)

if __name__=='__main__':main()

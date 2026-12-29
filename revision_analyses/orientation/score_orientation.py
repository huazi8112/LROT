"""Score accepted couplings against eight square symmetries and four regional majority votes."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FILE_S2 = ROOT / "supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv"
SECTOR_MIDPOINTS = np.array([[-1.,-1.],[1.,-1.],[1.,1.],[-1.,1.]])
CENTER = np.array([10.,10.])
SHIFT = np.array([0.5,0.3])
T = 0.15
ROT = np.array([[np.cos(T), -np.sin(T)], [np.sin(T),np.cos(T)]])
QUARTER = np.array([[0,-1],[1,0]], dtype=int)
REFLECT_X = np.array([[1,0],[0,-1]], dtype=int)
GEOMETRIES = {}
for axis, name in enumerate(['identity','rot_ccw_90','rot_180','rot_ccw_270']):
    GEOMETRIES[name]=np.linalg.matrix_power(QUARTER,axis)
for axis,name in enumerate(['reflect_x','reflect_y_eq_x','reflect_y','reflect_y_eq_minus_x']):
    GEOMETRIES[name]=np.linalg.matrix_power(QUARTER,axis) @ REFLECT_X

def hash_array(x):
    x=np.ascontiguousarray(x)
    h=hashlib.sha256()
    h.update(str(x.shape).encode())
    h.update(str(x.dtype).encode())
    h.update(x.tobytes())
    return h.hexdigest()

def quadrant(x):
    angles=np.arctan2(x[:,1], x[:,0])
    return np.clip(np.floor((angles+np.pi)/(np.pi/2)).astype(int),0,3)

def labelled_section(seed):
    # The first draw of the registered MT19937 is the positional jitter. The
    # independent reconstruction must match both recorded coordinate/label hashes.
    grid=np.linspace(0.,20.,32)
    xx,yy=np.meshgrid(grid,grid)
    coords=np.column_stack([xx.ravel(),yy.ravel()])[:1000]+np.random.RandomState(seed).randn(1000,2)*0.3
    return coords,quadrant(coords-CENTER)

def compute(P,X,Y,source_labels,target_labels):
    p=np.asarray(P,dtype=float)
    if not np.isfinite(p).all() or p.min() < 0:
        raise ValueError('Invalid plan')
    r=p.sum(axis=1)
    c=p.sum(axis=0)
    mass=r.sum()
    assert np.all(r>0) and np.all(c>0)
    crossterm=X.T @ (p @ Y)
    const=r @ np.einsum('ij,ij->i',X,X)+c @ np.einsum('ij,ij->i',Y,Y)
    losses={}
    permutations={}
    votes=np.argmax((p/r[:,None]) @ np.eye(4)[target_labels],axis=1)
    cm=np.zeros((4,4),dtype=int)
    np.add.at(cm,(source_labels,votes),1)
    assert (cm.sum(axis=1)>0).all()
    fractions=cm/cm.sum(axis=1,keepdims=True)
    support={}
    for name,transform in GEOMETRIES.items():
        # Row-vector convention maps x to x @ transform.T. The contraction is
        # sum_ij Pij times (transform Xi) dot Yj.
        losses[name]=float((const-2*np.sum(transform.T*crossterm))/mass)
        perm=quadrant(SECTOR_MIDPOINTS @ transform.T)
        assert len(set(perm))==4
        permutations[name]=perm.tolist()
        share=fractions[np.arange(4),perm]
        support[name]=dict(quadrant_shares=share.tolist(),majority=bool(np.all(share>0.5)),
                           unique_plurality=bool(all(cm[i,j]>np.max(np.delete(cm[i],j)) for i,j in enumerate(perm))))
    ordered=sorted(losses,key=losses.get)
    best,runner=ordered[:2]
    gap=losses[runner]-losses[best]
    tie=gap <= 1e-10*max(1.,abs(losses[best]),abs(losses[runner]))
    def classify(rule):
        if tie or not support[best][rule]:return 'unresolved'
        if best=='identity':return 'identity'
        return 'reflection' if best.startswith('reflect') else 'rotation'
    geometric_perm=permutations[best]
    corrected=float(cm[np.arange(4),geometric_perm].sum()/cm.sum())
    return dict(accuracy=float(np.trace(cm)/cm.sum()),accuracy_after_geometric_region_permutation=None if tie else corrected,region_vote_counts=cm.tolist(),geometric_winner='tie' if tie else best,
                geometric_runner=runner,geometric_gap_sq_grid_units=gap,geometric_loss_sq_grid_units=losses,
                permutation_by_transform=permutations,sector_support=support,
                classification=classify('majority'),classification_unique_plurality=classify('unique_plurality'))

def selftest():
    X=np.array([[-1.2,-2.],[1.1,-2.3],[2.2,1.7],[-1.5,1.9]])
    for name,R in GEOMETRIES.items():
        Y=X @ R.T
        out=compute(np.eye(4)/4,X,Y,quadrant(X),quadrant(Y))
        assert out['geometric_winner']==name
        assert abs(out['geometric_loss_sq_grid_units'][name])<1e-12
        assert out['classification']!= 'unresolved'
        # Brute pairwise distance check includes all 16 Cartesian pairs.
        P=np.array([[4.,2,0,1],[1,3,0,1],[2,1,7,2],[0,1,1,7]])
        test=compute(P,X,Y,quadrant(X),quadrant(Y))
        for forname,rr in GEOMETRIES.items():
            sq=((X @ rr.T)[:,None,:]-Y[None,:,:])**2
            expected=np.sum(P*sq.sum(axis=2))/P.sum()
            assert abs(expected-test['geometric_loss_sq_grid_units'][forname])<1e-12
    s=SECTOR_MIDPOINTS.copy()
    uninformative=compute(np.ones((4,4))/16,s,s,quadrant(s),quadrant(s))
    assert uninformative['geometric_winner']=='tie' and uninformative['classification']=='unresolved'
    # Overall label accuracy can exceed 0.5 without coherent sector majorities.
    repeated=np.repeat(s,5,axis=0)
    labels=np.repeat(np.arange(4),5)
    target=labels.copy()
    target[:5]=[0,0,1,2,3]
    plan=np.full((20,20),1e-10,dtype=float)
    plan[np.arange(20),target*5+np.arange(20)%5]+=1
    mixed=compute(plan,repeated,repeated,labels,labels)
    assert mixed['accuracy']==0.85 and mixed['geometric_winner']=='identity'
    assert mixed['classification']=='unresolved' and mixed['classification_unique_plurality']=='identity'

def collect(base, table, replicates):
    items = []
    with table.open(encoding="utf-8-sig", newline="") as handle:
        archive = list(csv.DictReader(handle))
    expected = [(i + 1, 1000 + i, 2000 + i) for i in range(30)]
    if [(int(r["replicate"]), int(r["seed_A"]), int(r["seed_B"])) for r in archive] != expected:
        raise ValueError("File S2 does not contain the 30 registered pairs in order")
    # Current reconstructions store the pair files directly under base. Historical
    # worker manifests stored plan paths relative to their common parent.
    records = sorted([*base.glob("pair_*.json"), *base.glob("*/pair_*.json")])
    for jf in records:
        pair = json.loads(jf.read_text(encoding="utf-8"))
        rep = pair["replicate"]
        if rep not in replicates:
            continue
        if set(pair["results"]) != {"fgw", "lrot"}:
            raise ValueError(f"Incomplete pair: {jf.name}")
        sa,sb=pair['seeds']
        reference=archive[rep-1]
        assert [int(reference['seed_A']),int(reference['seed_B'])]==[sa,sb]
        xa,la=labelled_section(sa); xb,lb=labelled_section(sb)
        ctr=xb.mean(0)
        obs=(xb-ctr) @ ROT.T+ctr+SHIFT
        # Inverse computed from observed coordinates/known initial shift only.
        obs_center=obs.mean(0)
        undo=(obs-obs_center) @ ROT+obs_center-SHIFT
        assert np.max(abs(undo-xb))<1e-12 and np.array_equal(quadrant(undo-CENTER),lb)
        for method,r in pair['results'].items():
            assert r['accepted'] and r['matches_reference']
            path = (base / Path(r["accepted_plan"].replace(chr(92), "/"))).resolve()
            if base not in path.parents:
                raise ValueError("Plan path outside the selected input directory")
            metadata=json.loads(path.with_suffix('.json').read_text(encoding='utf-8'))
            ident=metadata['input_identity']
            if not metadata["accepted"] or metadata["key"] != r["key"] or path.stem != r["key"]:
                raise ValueError("Plan key or acceptance record disagrees with the pair manifest")
            if hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()!=r["key"]:
                raise ValueError("Invalid input identity")
            if ident["params"]["gamma"] != (0 if method=="fgw" else 0.1):
                raise ValueError("Method disagrees with the recorded guidance weight")
            for sign,coords,labs in [('A',xa,la),('B',obs,lb)]:
                if ident[sign]['coords']!=hash_array(coords):
                    raise ValueError('Coordinate identity mismatch')
                # Windows int dtype may vary by NumPy version. Generated labels
                # must match the solved array identity, including the dtype.
                valid={hash_array(labs.astype('int32')),hash_array(labs.astype('int64'))}
                assert ident[sign]['region_labels'] in valid
            with np.load(path) as z:
                result=compute(z['P'],xa-CENTER,undo-CENTER,la,lb)
            assert abs(result['accuracy']-float(reference[method+'_accuracy']))<1e-15
            diag=metadata['diagnostics']
            assert diag['success'] and diag['outer_converged'] and diag['finite'] and diag['nonnegative']
            max_abs=max(diag['row_max_abs'],diag['col_max_abs'])
            max_rel=max(diag['row_max_relative'],diag['col_max_relative'])
            assert max_abs<=1e-8 and max_rel<=1e-5
            pair2_check=None
            if rep==2:
                ref=ROOT / 'figures/supplement/inputs'/f'S23_1001_2001_{method.upper()}.json'
                reference_detail=json.loads(ref.read_text(encoding='utf-8'))
                metric_deltas={metric:abs(metadata['metrics'][metric]-reference_detail['metrics'][metric]) for metric in ('entropy','same_mass','soft_ari','soft_acc')}
                assert max(metric_deltas.values())<1e-9 and diag['outer_iterations']==reference_detail['diagnostics']['outer_iterations']
                pair2_check=dict(absolute_metric_differences=metric_deltas,reference_outer_iterations=reference_detail['diagnostics']['outer_iterations'])
            items.append(dict(replicate=rep,source_seed=sa,target_seed=sb,method=method,accepted_plan_key=r['key'],
                              input_identity_sha256=r['key'],outer_iterations=diag['outer_iterations'],max_absolute_marginal_residual=max_abs,
                              max_relative_marginal_residual=max_rel,pair2_additional_saved_comparison=pair2_check,**result))
    keys=[(x['replicate'],x['method']) for x in items]
    expected_keys = {(n, arm) for n in replicates for arm in ("fgw", "lrot")}
    if len(set(keys)) != len(keys) or set(keys) != expected_keys:
        raise ValueError("Expected one accepted record for each requested replicate and method")
    return sorted(items,key=lambda x:(x['replicate'],x['method']))

def summarize(items):
    out={}
    for method in ('fgw','lrot'):
        rows=[x for x in items if x['method']==method]
        out[method]={f:dict(Counter(r[f] for r in rows)) for f in ['classification','classification_unique_plurality','geometric_winner']}
        out[method]['n']=len(rows)
        out[method]['distinct_supported_transforms']=dict(Counter(r['geometric_winner'] for r in rows if r['classification']!='unresolved'))
        corrected=[r['accuracy_after_geometric_region_permutation'] for r in rows if r['classification']!='unresolved']
        if corrected:
            out[method]['descriptive_supported_region_accuracy_after_coordinate_chosen_permutation']={'n':len(corrected),'mean':float(np.mean(corrected)),'range':[min(corrected),max(corrected)]}
    pairs={}
    for r in items:pairs.setdefault(r['replicate'],{})[r['method']]=r
    out['paired_classification_transitions_FGW_to_LROT']=dict(Counter(f"{p['fgw']['classification']}->{p['lrot']['classification']}" for p in pairs.values() if len(p)==2))
    return out

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plans", type=Path, help="Directory populated by reconstruct.py")
    parser.add_argument("--output", type=Path, help="New directory outside the release")
    parser.add_argument("--file-s2", type=Path, default=FILE_S2)
    parser.add_argument("--replicate", action="append", type=int, choices=range(1,31),
                        help="Score specific paired replicates. Default: all 30.")
    parser.add_argument("--self-test", action="store_true", help="Check eight synthetic symmetries, ties, and mixed sectors")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The scorer uses assertions to verify input and solver identities; run without -O")
    selftest()
    if args.self_test:
        if args.plans or args.output or args.replicate:
            parser.error("Use --self-test on its own")
        print("Passed all orientation fixtures.")
        return
    if args.plans is None or not args.plans.is_dir() or args.output is None:
        parser.error("Provide an existing --plans directory and a new --output directory")
    base = args.plans.resolve()
    out = args.output.resolve()
    if out == ROOT or ROOT in out.parents or out.exists():
        parser.error("--output must name a new directory outside the release")
    reps = set(args.replicate or range(1,31))
    items = collect(base, args.file_s2, reps)
    summary = summarize(items)
    summary["replicates"] = sorted(reps)
    summary["complete_registered_series"] = len(reps) == 30
    out.mkdir(parents=True)
    for filename, data in [("orientation_fits.json", items), ("orientation_summary.json", summary)]:
        (out/filename).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n", encoding="utf-8")
    columns = ["replicate","source_seed","target_seed","method","accuracy","geometric_winner","geometric_runner",
               "geometric_gap_sq_grid_units","classification","classification_unique_plurality",
               "accuracy_after_geometric_region_permutation"]
    shares = [f"source_sector_{i}_fraction_voting_for_winner" for i in range(4)]
    with (out/"orientation_by_plan.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns+shares)
        writer.writeheader()
        for row in items:
            winner = row["geometric_winner"]
            support = row["sector_support"][winner]["quadrant_shares"] if winner!="tie" else [None]*4
            writer.writerow({**{key:row[key] for key in columns}, **dict(zip(shares,support))})
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()

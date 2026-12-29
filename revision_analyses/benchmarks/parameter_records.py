"""Reconstruct File S4 from bundled run records and check the curated File S3 index."""
import argparse
import csv
from collections import Counter
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PARAMETERS = ('alpha', 'beta', 'gamma', 'reg_ot', 'reg_gw', 'max_iter', 'inner_max_iter',
              'tol', 'marginal_abs_tol', 'marginal_rel_tol')
HEADER = ['Method','Source file relative to package','Driver, case or record','Instance key or data set',
          *PARAMETERS,'effective_lambda','Qualification','Source record SHA-256']
SHARED = 'LROT/soft FGW/linear OT'

def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def build(root):
    rows = {}
    def collect(path, case, instance, parameters, method, scope, source_hash):
        key = (path.relative_to(root).as_posix(), case, instance)
        if key in rows:
            return
        if method == SHARED:
            values = [parameters.get(p,'NR') for p in PARAMETERS]
            effective = round(parameters['reg_ot'] + parameters['beta'] * parameters['reg_gw'], 8)
        else:
            values = [parameters.get('alpha','NR'),'NA','NA','NA','NA',
                      parameters.get('numItermax','NR'),'NA',parameters.get('tol','NR'),'NA','NA']
            effective = 'NA'
        rows[key] = [method,*key,*values,effective,scope,source_hash]
    for path in sorted((root/'figures/supplement/inputs').glob('*.json')):
        data = read(path)
        if not isinstance(data,dict):
            continue
        for record in data.get('provenance',[]):
            if not isinstance(record,dict) or 'final_parameters' not in record or 'input_identity' not in record:
                continue
            collect(path, record.get('driver','')+' '+record.get('stage',''), record['key'],
                    record['final_parameters'], SHARED,
                    'Final parameters; nominal inner interface limit. Stored repetitions or overlapping source files are not independent runs.',
                    record.get('sha256','NR'))
        if path.name.startswith('S23_1001'):
            collect(path, data['key'], data['key'], data['parameters'], SHARED,
                    'Earlier scaling-only implementation, identified by code hashes; see original diagnostic stages.',
                    hashlib.sha256(path.read_bytes()).hexdigest())
        if path.name.startswith('S21_verified'):
            for record in data['rows']:
                collect(path, 'realistic seed 42 γ scan', record['record_key'], record['final_parameters'], SHARED,
                        'Final parameters, with accepted outer count in source record.',record['source_record_sha256'])
    path = root/'provenance/comparator_audit/experiments.json'
    for record in read(path):
        collect(path, record['record'], record['dataset'], record['parameters'], record['method'],
                'Package-specific options. Other options including dissimilarity or transported mass remain in linked record.',
                record['record_sha256'])
    return [list(map(str,row)) for row in rows.values()]

def family_index(repo):
    """Render the curated Table S21 family settings and resolve bundled driver paths."""
    basic=('0.5','0.3','0, 0.1','0.01 / 0.01','200','Certified revalidation (see Supporting Note S24)','LROT and paired soft-FGW arms')
    families={}
    for n in ['batch_effect_scan','cancer_erbb2_ablation_truecoord','cancer_pathway_ablation_scan_truecoord','dlpfc_layer_ratio','lr_gene_set_fairness','lrot_control_experiment','preproc_sensitivity','run_cancer_calibration_truecoord','run_dlpfc_3d','spatial_distortion_scan','structural_batch_scan']:
        families[n]=basic
    def arm(name, alpha, beta, gamma, reg, cap, note, stop='Certified revalidation (see Supporting Note S24)'):
        families[name]=(alpha,beta,gamma,reg,cap,stop,note)
    arm('supp_s17_checks_control','0.5','0.3','0, 0.1, 0.2','0.01 / 0.01','120 controlled, 200 realistic','Spatial-program presence/removal')
    arm('supp_s17_checks_eps','0.5','0.3','0, 0.1','0.005 / 0.005, 0.01 / 0.01, 0.02 / 0.02','200','Both temperature coefficients scaled together')
    arm('supp_s17_checks_sweep','0.1, 0.3, 0.5, 0.7, 0.9','0.1, 0.3, 0.6','0, 0.1','0.01 / 0.01','120 controlled, 200 realistic','Matched grid; separate from Figure S5')
    arm('go_enrichment','NA','NA','NA','NA','NA','Annotation-based enrichment; no transport solve','NA')
    arm('historical_gamma_audit','NR','NR','NR','NR','NR','Table S21 lists this driver; original driver not bundled. Selected F2F fixed-length diagnostics have a distinct source record.','NR')
    arm('lr_cellchat_comparison','0.5','0.3','0.1, 0.2','0.01 / 0.01','150','Manual prior versus CellChat variants')
    arm('lr_parameter_sensitivity','0.2, 0.35, 0.5, 0.65, 0.8','0.1, 0.3, 0.5','0, 0.1','0.01 / 0.01','150','Figure S5; nominal regularizers fixed while effective λ changes with β')
    arm('lr_weight_sensitivity','0.5 or 0','0.3','0.1 or 1','0.01 / 0.01','200','α=0 at γ=1 in this resource stress test')
    arm('lrot_3d_multi_seed','0.5','0.3','0, 0.1','0.01 / 0.01','150','Sequential simulated alignments')
    arm('lrot_3d_reconstruction','0.5','0.3','0.1','0.01 / 0.01','150 adjacent; 100 additional pairs','Separate call sites in driver')
    arm('lrot_lr_sensitivity','0.5 or 0','0.3','0.1 or 1','0.01 / 0.01','200','α=0 at γ=1; full/shuffled/adhesion-only resources')
    arm('lrot_real_data','0.5','0.3','0, 0.05, 0.1, 0.2, 0.5, 1','0.01 / 0.01','200','Realistic seed-42 γ-only scan (Supporting Table S5 and Figure S21); α remains 0.5 at γ=1 here')
    arm('lrot_scaling','0.5 or 1','0.3 or 0','0 or 0.1','0.01 / 0.01','200','α=1, β=γ=0 for expression-only OT; FGW/LROT use α=.5, β=.3')
    arm('pathway_activity_dlpfc','0.5','0.3','0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5','0.01 / 0.01','200','Two Br5292 pairs; 42/99 in each')
    arm('pathway_activity_gamma_sweep','0.5','0.3','0, 0.01, 0.05, 0.1, 0.2, 0.5','0.01 / 0.01','200','20 realistic seeds; Table 1 contrasts 0.2 with 0')
    arm('robustness_cost_diagnosis','0.5','0.3','0.1','0.01 / 0.01','200','Selected records for cost diagnostics')
    arm('robustness_failure_scan','0.3, 0.5, 0.7, 0.9','0.3','0, 0.1','0.01 / 0.01','200','Selected fixed-weight and strong-stress grid')
    arm('run_dlpfc_baselines','0.5','0.3','0, 0.1','0.01 / 0.01','200','LROT/soft FGW. External arms have package-specific entries in Supporting File S4; selected neural protocol in Note S25.')
    arm('run_dlpfc_full_scale','0.5','0.3','0, 0.05, 0.1','0.01 / 0.01','200','Full-scale Br5292')
    arm('run_paste2_multiseed','0.5','0.3','0, 0.1','0.01 / 0.01','200','FGW/LROT comparison arms. PASTE2 α=.1, KL, complete overlap: separate arm in run-level records.')
    for n,a,note in [('run_official_paste2','0.1, 0.3, 0.5, 0.7, 0.9','KL and Euclidean; complete-overlap selected seed-42 grid'),('run_paste2_multiseed_euclid','0.1','PASTE2, Euclidean, complete overlap, seeds 1–20'),('external_convergence_audit','Method-specific; see run-level rows','Selected CG audit incl. PASTE at caps 200 and 1000; parameters are method specific')]:
        arm(n,a,'NA','NA','NA','See per-record numItermax if retained',note,'Conditional-gradient/package stopping; per-call numerical tolerances NR where absent')
    arm('serial_runtime_audit','Method-specific','Method-specific','Method-specific','See matched arms','NR for each timed call','Three serial uncached calls/method, real timer boundaries unresolved. See Supporting Table S23 and retained package records.','OT and CG rules depend on the method; no complete matched per-call diagnostic series')
    for n in ['staligner_default_epochs','staligner_full_protocol','synthetic_staligner_reconstruction']:
        arm(n,'NA','NA','NA','NA','NR in this driver inventory','Earlier driver listed in Table S21; do not assign a fresh run schedule to a historical driver. Selected current simulations/DLPFC have 500+500 epochs.','Fixed neural schedule; no Sinkhorn or outer FGW criterion')
    # Table S21 opens with the three supporting checks, then lists the main drivers alphabetically.
    names=sorted(families, key=lambda name: (not name.startswith('supp_s17_'), name))
    extras=[
     ('Controlled 30-pair series','0.5','0.3','0, 0.1','0.01 / 0.01','120 initial','Stage-specific; see Note S24','Selected seed pairs stored in File S2; full per-pair diagnostic files not all packaged','experiments/supp/synthetic_seed_robustness.py; figures/current_release/inputs/F3.json'),
     ('Main-alignment cohort, four DLPFC pairs','0.5','0.3','0, 0.02, 0.05, 0.1, 0.15, 0.2','0.01 / 0.01','200 initial; Note S24 cap-extension rule','See Note S24','42/99 per pair. Figure S18; see Table S18','Supporting Table S18; experiments/run_dlpfc_visium.py; experiments/supp/_supp_s18_dlpfc_donor2.py'),
     ('DLPFC temperature controls','0.5','0.3','0, 0.05, 0.1','0.01 × scale for both','200','See Table S19; certified revalidation','Retain scale-specific λ','experiments/_dlpfc_fair_controls.py; Table S19'),
     ('DLPFC score/ranking cohort','0.5','0.3','0, 0.1','0.01 / 0.01','200 initial','See Note S24','42/99 first pair and 99/99 second pair per donor; main Table 3','provenance/dlpfc_ranking/validation.json; Note S24'),
     ('Measured mouse expression, generated geometry','0.5','0.3','0, 0.1','0.01 / 0.01','200','See Note S24','Archived expression; separate generated-geometry experiment','experiments/run_real_visium.py; provenance/mouse_perturbation/validation.json'),
     ('Prospective breast F7 comparison','0.5','0.3','0, 0.1','0.01 / 0.01','200 initial','Certified revalidation; both accepted after nine outer steps','Selected prospective run','experiments/prospective_f7_solve_locked.py; provenance/f7_prospective/result_manifest.json'),
     ('STAligner selected DLPFC and realistic seed 42','NA','NA','NA','NA','500 pretraining + 500 joint','Fixed 1,000 epochs','Seed 666; learning rate .001; PCA50/KNN6/MNN50; 1 CPU thread','provenance/f3_staligner/execution_protocol.json; provenance/dlpfc_comparators/protocol.json'),
    ]
    summary=[]
    for name in names:
        stem='_supp_s17_checks' if name.startswith('supp_s17') else name
        paths=[p for p in (repo/'experiments').rglob('*.py') if p.stem==stem]
        src=paths[0].relative_to(repo).as_posix() if paths else 'Supporting Table S21 / Note S25; detailed individual historical driver not included'
        if name in ['external_convergence_audit','run_official_paste2','run_paste2_multiseed','run_paste2_multiseed_euclid']:src+='; provenance/comparator_audit/experiments.json'
        summary.append([name,*families[name],src])
    return [list(row) for row in summary + extras]


def read_csv(path):
    with path.open(encoding='utf-8-sig',newline='') as handle:
        return list(csv.reader(handle))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, help='Optional new CSV containing the reconstructed S4 rows')
    p.add_argument('--family-output',type=Path,help='Optional new CSV containing the curated S3 family index')
    args=p.parse_args()
    rows=build(ROOT)
    official = ROOT/'supplementary_files'
    if [HEADER,*rows] != read_csv(official/'Supplementary_File_S4_parameter_records.csv'):
        raise ValueError('Regenerated S4 records differ from the supplied file')
    index=read_csv(official/'Supplementary_File_S3_parameter_index.csv')
    reconstructed_index=family_index(ROOT)
    if reconstructed_index!=index[1:] or len(index[0])!=9:
        raise ValueError('Rebuilt S3 family index differs from the supplied file')
    if args.family_output:
        with args.family_output.open('x',encoding='utf-8-sig',newline='') as f:
            writer=csv.writer(f);writer.writerows([index[0],*reconstructed_index])
    if args.output:
        with args.output.open('x',encoding='utf-8-sig',newline='') as f:
            writer=csv.writer(f);writer.writerow(HEADER);writer.writerows(rows)
    summary = {'reconstructed_S4_records':len(rows),'S4_matches_all_fields':True,
               'S3_curated_index_rows':len(reconstructed_index),'S3_rows_match_all_fields':True,'methods':dict(Counter(row[0] for row in rows)),
               'external_records_without_stopping_tolerance':sum(r[0]!=SHARED and r[11]=='NR' for r in rows),
               'PASTE2_records_without_iteration_cap':sum(r[0]=='PASTE2' and r[9]=='NR' for r in rows)}
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()


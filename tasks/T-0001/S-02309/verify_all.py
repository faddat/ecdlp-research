#!/usr/bin/env python3
# T-0104 combined verifier: materializes the gzipped experiment data and runs the
# three per-part verifiers; prints one combined ECDLP_RESULT_JSON line.
import base64, gzip, json, os, runpy
FILES = {'results1649_compact.json': 'results1649_compact.json.b64',
         'results1768_compact.json': 'results1768_compact.json.b64'}
for tgt, srcb in FILES.items():
    if not os.path.exists(tgt):
        open(tgt, 'wb').write(gzip.decompress(base64.b64decode(open(srcb).read())))
heads = []
for mod in ('verify1691', 'verify1649', 'verify1768'):
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        runpy.run_path(mod + '.py', run_name='__main__')
    lines = [l for l in buf.getvalue().splitlines() if l.startswith('ECDLP_RESULT_JSON:')]
    if lines:
        heads.append(json.loads(lines[-1].split(':', 1)[1]))
    else:
        heads.append(json.loads(buf.getvalue().strip().splitlines()[-1]))
summary = {
    'part1_hex_decomposition': {
        'admissible_r_le_2000': heads[0]['part1']['admissible_count'],
        'violations': heads[0]['part1']['violations'],
        'worst_ratio': heads[0]['part1']['worst_ratio'],
        'ratio_64bit': heads[0]['part2'][-1]['ratio_hex_over_square'],
        'verdict_bound_holds': heads[0]['part1_verdict']},
    'part2_cycle_rate_law': {
        'k_verified': heads[1]['k_verified'],
        'curves_certified': heads[1]['curves_certified'],
        'A_eff': {c: round(d['A_eff'], 4) for c, d in heads[1]['cells'].items()},
        'ratio_J64': heads[1]['ratios']['J64']['ratio'],
        'ratio_J64_ci': heads[1]['ratios']['J64']['ci'],
        'ratio_J256': heads[1]['ratios']['J256']['ratio'],
        'ratio_J256_ci': heads[1]['ratios']['J256']['ci'],
        'contains3_J64': heads[1]['ratios']['J64']['contains_3'],
        'contains3_J256': heads[1]['ratios']['J256']['contains_3']},
    'part3_matched_mean_refutation': {
        'k_verified': heads[2]['k_verified'],
        'events_per_add': heads[2]['verdict']['events_per_add'],
        'adds_sqrtr_mean': {c: round(d['adds_sqrtr_mean'], 4) for c, d in heads[2]['cells'].items()},
        'ratio_D_over_G_measured': heads[2]['verdict']['ratio_D_over_G_measured'],
        'ratio_D_over_G_predicted': heads[2]['verdict']['ratio_D_over_G_predicted'],
        'cap_events_total': heads[2]['expected_headline']['cap_events_total']},
}
print('ECDLP_RESULT_JSON:' + json.dumps(summary))
json.dump(summary, open('summary0104.json', 'w'), indent=1)

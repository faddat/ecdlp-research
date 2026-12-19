#!/usr/bin/env python3
"""T-1849 reference checker (stdlib only, deterministic, no solver needed).

Recomputes the SAT/SMT censoring curve from the archived per-instance rows
(t1782_rows.jsonl, artifact of S-02379) and validates the archived headline
claims. Reads only the archived data; never invokes a solver.
Prints a single RESULT {...} JSON line as its final output."""
import json, collections, sys

CLAIMS = {
    "k_cells": [8, 10, 16, 20, 24, 28, 32],
    "variants": ["sparse_a0", "dense_a0", "sparse_an0"],
    "full_censoring_from_k": 16,
    "solved_only_at_k": [8, 10],
    "solver_version": "z3 5.5.0 (BitVec bit-blasting)",
}

def main():
    rows = [json.loads(l) for l in open('t1782_rows.jsonl') if l.strip()]
    curve = {}
    problems = []
    for (k, variant), group in sorted(collections.Counter().items())[:0]:
        pass
    g = collections.defaultdict(list)
    for r in rows:
        g[(r['k'], r['variant'])].append(r)
    for (k, variant), rs in sorted(g.items()):
        c = collections.Counter(r['status'] for r in rs)
        entry = {"instances": len(rs), "solved": c['solved'], "censored": c['censored'],
                 "no_instance": c['no_instance'], "unsat": c['unsat'],
                 "generated_frac": round((len(rs) - c['no_instance']) / len(rs), 3) if rs else 0}
        curve[f"{k}|{variant}"] = entry
        if k >= CLAIMS["full_censoring_from_k"]:
            solved_or_unsat = c['solved'] + c['unsat']
            if solved_or_unsat:
                problems.append(f"k={k} {variant}: {solved_or_unsat} generated instances were solved/unsat, claim says full censoring")
        if k not in CLAIMS["solved_only_at_k"] and c['solved']:
            problems.append(f"k={k} {variant}: solved instances outside warmup cells")
        for r in rs:
            if r['status'] == 'solved' and not r.get('verified'):
                problems.append(f"k={k} {variant} seed={r.get('seed')}: solved row without verified flag")
    solver_versions = collections.Counter(r['solver'] for r in rows if 'solver' in r)
    missing_solver = sum(1 for r in rows if 'solver' not in r)
    seeds_present = sum(1 for r in rows if 'seed' in r)
    out = {
        "archived_rows": len(rows),
        "censoring_curve": curve,
        "solver_versions": dict(solver_versions),
        "rows_missing_solver_field": missing_solver,
        "rows_with_seed": seeds_present,
        "claims_checked": CLAIMS,
        "problems": problems,
        "archive_ok": len(problems) == 0,
    }
    print("RESULT " + json.dumps(out))
    sys.exit(0 if out["archive_ok"] else 1)

if __name__ == '__main__':
    main()

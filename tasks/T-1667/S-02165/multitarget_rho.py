"""T-1667: Collision accounting and memory growth for shared-table multi-target rho.

Correct shared-function construction: step offsets M_i = [alpha_i]P + [beta_i]Q_0
(fixed anchor target 0), identical for ALL walks, so walks merge across targets.
Walk state: R = [a]P + [b]Q_0 + Q_j (invariant unit coefficient on target j).
DP collision between states (a,b,j) and (a2,b2,j2) yields the linear relation
  (a - a2) + (b - b2) * n_0 + delta(j, j2) * n_j - delta(j2, j) * n_j2 == 0.
Classification:
  within-target  : j == j2  -> equation in n_0 alone -> solves n_0 if b != b2.
  cross-target   : j != j2  -> equation among n_0, n_j, n_j2; productive only
                   when combined with already-known logs (difference propagation
                   via union-find on known nodes); otherwise stored as an edge
                   and counted as wasted (deferred).
Reports cross-target fraction, wasted rate, table entries/bytes vs m, cache crossings.
"""
import json, random, statistics, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ecdlp_j0 import Curve, gen_instance, rho_generic

def multitarget_rho(E, P, Qs, r, rng, theta_bits, n0):
    p = E.p
    m = len(Qs)
    L = 32
    A = [rng.randrange(r) for _ in range(L)]
    B = [rng.randrange(r) for _ in range(L)]
    offs = [E.add(E.mul(A[i], P), E.mul(B[i], Qs[0])) for i in range(L)]
    mask = (1 << theta_bits) - 1
    table = {}          # DP point -> (a, b, j)
    known = {0: n0}     # anchor: n_0 from phase 1 (plain single-target rho)
    edges = []          # (j, j2, D) meaning n_j - n_j2 = D (with sign per derivation)
    adds = 0
    coll_within = 0; coll_cross = 0; productive = 0; wasted = 0
    walk_starts = 0
    sqrt_r = int(r ** 0.5) + 1
    limit = 60 * sqrt_r * m
    def try_absorb():
        """propagate known logs through stored edges (multi-round)."""
        changed = True
        while changed:
            changed = False
            for (j, j2, D) in edges:
                if j in known and j2 not in known:
                    known[j2] = (known[j] - D) % r
                    changed = True
                elif j2 in known and j not in known:
                    known[j] = (known[j2] + D) % r
                    changed = True
    while len(known) < m and adds < limit:
        j0 = rng.randrange(m)
        a = rng.randrange(r); b = rng.randrange(r)
        R = E.add(E.mul(a, P), E.add(E.mul(b, Qs[0]), Qs[j0]))
        adds += 1
        walk_starts += 1
        it = 0
        while it < 6 * sqrt_r + 2000 and len(known) < m:
            if (R[0] % (mask + 1)) == 0:
                if R in table:
                    a2, b2, j2 = table[R]
                    if j2 == j0:
                        coll_within += 1
                        if (b - b2) % r != 0 and 0 in known:
                            # relation: (a-a2) + (b-b2) n_0 = 0; n_0 known -> consistency check
                            n0c = (a2 - a) * pow((b - b2) % r, r - 2, r) % r
                            if n0c != known[0]:
                                wasted += 1  # inconsistent (fruitless) collision
                            else:
                                wasted += 1  # redundant: repeats known info
                    else:
                        coll_cross += 1
                        # relation: n_j0 - n_j2 = (a2 - a) + (b2 - b) n_0  (mod r)
                        n0v = known.get(0)
                        Drel = ((a2 - a) + (b2 - b) * (n0v if n0v is not None else 0)) % r
                        if n0v is not None:
                            if j0 in known and j2 not in known:
                                known[j2] = (known[j0] - Drel) % r
                                productive += 1
                            elif j2 in known and j0 not in known:
                                known[j0] = (known[j2] + Drel) % r
                                productive += 1
                            elif j0 not in known and j2 not in known:
                                edges.append((j0, j2, Drel))
                                wasted += 1
                            else:
                                wasted += 1  # redundant (consistency check possible)
                        else:
                            edges.append((j0, j2, Drel))
                            wasted += 1
                        try_absorb()
                else:
                    table[R] = (a, b, j0)
                # every DP visit ends this walk segment (standard DP-rho restart):
                # prevents merged walks from re-hitting stored DPs and flooding
                # the collision counter with self-rehits
                break
            idx = R[0] % L
            R = E.add(R, offs[idx]); a = (a + A[idx]) % r; b = (b + B[idx]) % r
            adds += 1
            it += 1
    return dict(adds=adds, walk_starts=walk_starts,
                coll_within=coll_within, coll_cross=coll_cross,
                productive=productive, wasted=wasted, edges_stored=len(edges),
                table_entries=len(table),
                known_count=len(known),
                ns={j: known.get(j) for j in range(m)})

def entry_bytes(k, m):
    return (4 * k + max(1, (m - 1).bit_length())) // 8 + 2

def run(k, ms=(1, 2, 4, 8, 16, 32, 64), seeds=2, seed0=777):
    rng = random.Random(seed0)
    inst = gen_instance(k, rng)
    p, b, r = inst["p"], inst["b"], inst["r"]
    E = Curve(p, b)
    P = tuple(inst["P"])
    out = {"k": k, "p": p, "c": inst["c"], "b": b, "r": r, "runs": []}
    for m in ms:
        theta_bits = max(2, r.bit_length() // 2 - 3 - max(0, (m - 1).bit_length()))
        for s in range(seeds):
            rg = random.Random(seed0 * 31 + 17 * m + s)
            ns = [rg.randrange(1, r) for _ in range(m)]
            Qs = [E.mul(n, P) for n in ns]
            # phase 1: solve anchor target 0 with plain single-target rho
            n0, adds1, _w = rho_generic(E, P, Qs[0], r, random.Random(seed0 + m * 100 + s), theta_bits)
            assert E.mul(n0, P) == Qs[0]
            # phase 2: shared-table multi-target walks anchored at known n_0
            res = multitarget_rho(E, P, Qs, r, rg, theta_bits, n0)
            res["adds_phase1"] = adds1
            res["adds"] += adds1
            ok = all(res["ns"][j] is not None and E.mul(res["ns"][j], P) == Qs[j] for j in range(m))
            eb = entry_bytes(k, m)
            coll = res["coll_within"] + res["coll_cross"]
            out["runs"].append({
                "m": m, "seed": s, "ok": ok,
                "adds": res["adds"], "adds_per_target": res["adds"] / m,
                "collisions": coll,
                "coll_within": res["coll_within"], "coll_cross": res["coll_cross"],
                "cross_fraction": (res["coll_cross"] / coll) if coll else None,
                "wasted_rate": (res["wasted"] / coll) if coll else None,
                "productive": res["productive"],
                "table_entries": res["table_entries"],
                "bytes_per_entry": eb,
                "table_bytes": res["table_entries"] * eb,
                "edges_stored": res["edges_stored"],
            })
        rr = [x for x in out["runs"] if x["m"] == m]
        def med(key, sub=None):
            vals = [x[key] for x in rr if (sub is None or x[sub] is not None)]
            vals = [v for v in vals if v is not None]
            return statistics.median(vals) if vals else None
        out.setdefault("summary", [])
        sm = {
            "m": m, "trials": len(rr), "solved_all": sum(x["ok"] for x in rr),
            "adds_med": med("adds"), "adds_per_target_med": med("adds_per_target"),
            "collisions_med": med("collisions"),
            "cross_fraction_med": med("cross_fraction"),
            "wasted_rate_med": med("wasted_rate"),
            "table_entries_med": med("table_entries"),
            "bytes_per_entry": entry_bytes(k, m),
            "table_bytes_med": med("table_bytes"),
            "exceeds_L2_1MB": med("table_bytes") > 1e6,
            "exceeds_L3_45MB": med("table_bytes") > 45e6,
        }
        out["summary"].append(sm)
        print("SUMMARY " + json.dumps(sm), file=sys.stderr, flush=True)
    return out

if __name__ == "__main__":
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    ms = tuple(int(x) for x in sys.argv[2].split(",")) if len(sys.argv) > 2 else (1, 2, 4, 8, 16, 32, 64)
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    print(json.dumps(run(k, ms=ms, seeds=seeds)))

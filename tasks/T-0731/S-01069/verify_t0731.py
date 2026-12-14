"""Reproducer for T-0731: re-run one small cell (36-bit curve, D = 0.25 sqrt(N), 12 targets)
and check that every recovered scalar verifies.  Self-contained: the curve is generated from a
fixed seed by g6.make_cfg.  Last stdout line is the expected JSON object."""
import json, math
import g6_hit

def main():
    cfg, N = g6_hit.cfg_for(36)
    sn = math.isqrt(N)
    cap = g6_hit.single_walk_capacity(cfg)
    cell = g6_hit.cell((36, 0.25, 12, 424242, cap + 32))
    out = {"ok": True, "verified_all": cell["verified"] == cell["hits"],
           "hit_rate": cell["hit_rate"], "D": cell["D"], "capacity_over_sqrtN": round(cap / sn, 3)}
    print(json.dumps(out))

if __name__ == "__main__":
    main()

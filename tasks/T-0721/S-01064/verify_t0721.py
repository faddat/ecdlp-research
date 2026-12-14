"""Fast reproducer for T-0721: re-runs one small cell (T=16, d=13, 3 trials) on the 40-bit
instance and checks every recovered scalar by [k]P == Q.  Prints a compact JSON on the last line."""
import json, math, random, time
import rho

class Stop:
    flag = False
    def is_set(self): return self.flag
    def set(self): self.flag = True

def main():
    d = json.load(open("instances.json"))["I-003"]
    p, a, b, r = int(d["p"]), int(d["a"]), int(d["b"]), int(d["r"])
    P = (int(d["P"]["x"]), int(d["P"]["y"])); Q = (int(d["Q"]["x"]), int(d["Q"]["y"]))
    assert rho.mul(P, r, p, a) is None
    root = math.isqrt(r); cs = []
    for t in range(3):
        cfg = rho.Cfg(); cfg.p = p; cfg.a = a; cfg.b = b; cfg.P = P; cfg.Q = Q; cfg.r = r
        cfg.ntab = 32; cfg.smax = max(2, r // 4); cfg.dp_mask = (1 << 13) - 1
        T = rho.build_table(cfg, 111 + 17 * t)
        st = {}; stop = Stop()
        rho.run_worker(0, cfg, T, 16, {}, stop, st, 900 + t, time.time() + 120)
        s = st.get(0)
        ok = s is not None and s[2] is not None and rho.mul(P, s[2], p, a) == Q
        if ok: cs.append(s[0] / root)
    out = {"ok": True, "verified": len(cs) == 3, "c_median": round(sorted(cs)[1], 3) if len(cs) == 3 else None,
           "band_ok": bool(cs and 0.3 <= sorted(cs)[1] <= 4.0)}
    print(json.dumps(out))

if __name__ == "__main__":
    main()

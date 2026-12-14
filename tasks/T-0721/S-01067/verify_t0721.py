"""T-0721 reproducer: self-contained (no external files). Re-runs one small cell (T=16, d=13,
3 trials) on the 40-bit instance parameters hardcoded below and checks every recovered scalar by
[k]P == Q.  Last stdout line is the expected JSON object."""
import json, math, time
import rho

P_ = 754188828643
A_ = 185973664824
B_ = 18222390091
R_ = 754189915343
PX, PY = 388651009367, 431926850782
QX, QY = 100638156030, 237581493233

class Stop:
    flag = False
    def is_set(self): return self.flag
    def set(self): self.flag = True

def main():
    p, a, b, r = P_, A_, B_, R_
    P = (PX, PY); Q = (QX, QY)
    assert rho.on_curve(p, a, b, P) and rho.on_curve(p, a, b, Q)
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
    med = sorted(cs)[1] if len(cs) == 3 else None
    out = {"ok": True, "verified": len(cs) == 3, "c_median": round(med, 3) if med else None,
           "band_ok": bool(med and 0.3 <= med <= 4.0)}
    print(json.dumps(out))

if __name__ == "__main__":
    main()

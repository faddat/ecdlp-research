import math, json
LN2 = math.log(2)
def omega(rho): return math.pi ** (rho / 2) / math.gamma(rho / 2 + 1)
def h_typ(rho, r, reg):
    """lower bound for mean min canonical height h_x of a lift (rank rho, relation lattice of index r in Z^rho, Gram det = reg):
    mean q over the Voronoi cell (volume V = r*sqrt(reg)) >= rho/(rho+2) * (V/omega_rho)^(2/rho)   (ball minimises the second moment)"""
    V = r * math.sqrt(reg)
    return rho / (rho + 2) * (V / omega(rho)) ** (2 / rho)
def bits_x(h): return h / LN2          # bit length of numerator of x for h_x = ln max(|a|,|d|); equals 2.885 * hhat_Silverman since hhat_Silverman = h_x/2
def mulcost(b, model): return b * b if model == "school" else b * max(1.0, math.log2(b)) * max(1.0, math.log2(max(2.0, math.log2(b))))
G_OPS = 20      # field multiplications per EC addition including the inversion, a fixed convention
def lift_cost(rho, r, reg, model):
    b = bits_x(h_typ(rho, r, reg)); k_bits = math.log2(r) / rho
    # double-and-add on rational points: heights quadruple per doubling, so cost is dominated by the last steps (geometric, ratio 1/16 for schoolbook)
    return G_OPS * mulcost(1.5 * b, model) * (1.0 / (1 - 1/16) if model == "school" else 2.0) * max(1.0, k_bits) / max(1.0, k_bits) , b
def rho_cost(r, model):
    n = math.log2(r)
    return 0.512 * math.sqrt(r) * G_OPS * mulcost(n, model)
def table(reg):
    out = []
    for bits in (24, 28, 32, 36, 40, 44):
        r = 2 ** bits
        for rho in range(1, 9):
            row = {"bits": bits, "rank": rho}
            for model in ("school", "quasi"):
                c, b = lift_cost(rho, r, reg, model)
                B = rho + 2      # factor base: rank+2 points
                row[model + "_ratio"] = B * c / rho_cost(r, model)
            row["coord_bits"] = bits_x(h_typ(rho, r, reg))
            out.append(row)
    return out

MEAS = [[836, 52.59], [948, 68.94], [908, 57.95], [1549, 161.33], [846, 155.68], [1688, 161.57], [3404, 216.93], [1131, 78.16], [2053, 2117.19], [11336, 907.61], [4776, 318.04], [60240, 4496.86], [55229, 14310.03], [167179, 10368.28], [136480, 10104.07], [987558, 87581.34], [652327, 69962.57]]   # (|H|, mean min h_x over random cosets) from T-1052 (rank 2, 389a1): measured values
if __name__ == "__main__":
    ok = True
    # (1) the rank-2 lower bound formula against the measured means (sampling noise allowance 10 percent)
    for H, m in MEAS:
        ok &= m >= 0.9 * h_typ(2, H, 0.1524)
    # (2) the table
    tab = table(0.1524); tab1 = table(1.0)
    first_school = {}; first_quasi = {}
    for bits in (24, 28, 32, 36, 40, 44):
        rows = [x for x in tab if x["bits"] == bits]
        first_school[bits] = min((x["rank"] for x in rows if x["school_ratio"] < 1), default=None)
        first_quasi[bits] = min((x["rank"] for x in rows if x["quasi_ratio"] < 1), default=None)
    # (3) exponent claims: coordinate bits scale like r^(2/rank)
    for rho in range(1, 9):
        b1 = bits_x(h_typ(rho, 2.0 ** 40, 1.0)); b2 = bits_x(h_typ(rho, 2.0 ** 44, 1.0))
        ok &= abs(math.log2(b2 / b1) - 4 * 2.0 / rho) < 1e-9
    print("ECDLP_RESULT_JSON: " + json.dumps({"ok": bool(ok), "first_rank_below_rho_school": first_school, "first_rank_below_rho_quasi": first_quasi, "rank8_coord_bits_44": round(tab[-1]["coord_bits"], 0)}))

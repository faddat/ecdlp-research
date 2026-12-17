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
if __name__ == "__main__":
    res = {}
    for reg in (0.1524, 1.0):
        res[str(reg)] = table(reg)
    json.dump(res, open("cost_table.json", "w"), indent=1)
    for reg in ("0.1524", "1.0"):
        print("reg", reg)
        for bits in (24, 32, 44):
            print(bits, [(r["rank"], int(r["coord_bits"]), "%.2g" % r["school_ratio"], "%.2g" % r["quasi_ratio"]) for r in res[reg] if r["bits"] == bits])

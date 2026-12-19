import json
def R(J): return 3*(1-1/(2*J))**2
out = {"R_J64": R(64), "R_J256": R(256), "in_ci_J64": 2.9508 <= R(64) <= 2.9636, "in_ci_J256": 2.9841 <= R(256) <= 3.0037}
print(json.dumps(out))
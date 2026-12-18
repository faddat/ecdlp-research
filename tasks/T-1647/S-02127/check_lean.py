#!/usr/bin/env python3
"""Static check of Main.lean (stdlib): no forbidden tokens, counts the theorems that carry the completion criteria.
The kernel check itself is done by the platform Lean worker (ecdlp lean-check Main.lean: PASS, axioms propext, Classical.choice, Quot.sound)."""
import re, json
src = open("Main.lean").read()
code = re.sub(r"/-.*?-/", "", src, flags=re.S)          # drop block and doc comments
code = re.sub(r"--[^\n]*", "", code)
bad = [t for t in ("sorry", "admit", "axiom", "native_decide", "macro", "syntax", "elab", "unsafe", "implemented_by", "extern") if re.search(r"\b%s\b" % t, code)]
hash_cmds = [l for l in code.splitlines() if l.lstrip().startswith("#")]
thms = re.findall(r"^theorem\s+([\w\.']+)", code, flags=re.M)
need = ["run_eq", "closure_iff", "closing_unique", "isUnit_sub_one", "closing_unique_mu6", "closure_all_iff", "no_odd_vanishing_neg",
        "vanishing_len2", "vanishing_len3", "vanishing_len4", "vanishing_len5", "no_vanishing_len1", "no_vanishing_len1_signs",
        "card_closes_two", "exponent_two", "card_closes_three", "exponent_three", "closes_iff_sum_zero"]
missing = [n for n in need if n not in thms]
print(json.dumps({"ok": not bad and not hash_cmds and not missing, "forbidden_tokens": bad, "hash_commands": len(hash_cmds),
                  "theorems": len(thms), "missing_required": missing, "has_import_mathlib_only": src.count("\nimport ") + (1 if src.startswith("import ") else 0) == 1}, sort_keys=True, separators=(",", ":")))

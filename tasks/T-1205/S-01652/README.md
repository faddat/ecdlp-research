# T-1205 artifacts

* `REPORT.md` — full calibration report with tables, comparison to R25.1, limitations.
* `results.json` — 12 cells, 1200 (secret, group-step) records, seeds, memory fields and
  the W=2^24 jump-mean sensitivity table.
* `verify.py` — stdlib-only independent verifier. Run `python3 verify.py`; it reads
  `results.json`, reruns the deterministic secret stream, recomputes [n]P for all 1200
  records, and performs fresh live 24-bit solves for k2, k4 and gr.
* `kang2.c` — k2 (basic kangaroo) and k4 (four-kangaroo) C kernels.
* `kang_gr.c` — negation-map GR sampling kernel (window optimizer in C).
* `i005_params.h` — I-005 curve constants for the C kernels.

Build (macOS clang or any C11 compiler):
  clang -O3 -o kang2 kang2.c -lm
  clang -O3 -o kang_gr kang_gr.c -lm

Run examples:
  ./kang2 k2 1048576 100 101
  ./kang2 k4 1048576 100 102
  ./kang_gr 1048576 100 103
  ./kang2 k2 16777216 100 501 2      # jump-mean scale 2x

The programs print one JSON line per cell: summary plus the 100 [secret, steps] records.
`results.json` was produced from those outputs and augmented with bootstrap statistics.
The full 1200-solve matrix took about two minutes on the tested machine.

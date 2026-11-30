# Known bugs to fix

Open problems found along the way, to fix once the current testing is done. Not linked
from the docs.

## Fixed

### 1. The decider queries are described as d(1 ± 10^l); they are d(1 ± 2^l)

**Fixed 2026-11-29** in every place below (decide.md rewritten; the README of
cpp_compare; summarize.rb, whose eps path no published run used; bkn_sample.jl;
paper_experiments.md). No result changes.

Found 2026-11-28 (ideas.md #390), again 2026-11-29 while making the held-out queries.

The query files `<set>_query_decider_<k>_<l>_<plus|minus>.txt` of Bringmann, Künnemann
and Nusser ask whether d_F ≤ d·(1 + 2^l) (plus) or d·(1 − 2^l) (minus), d the distance of
the pair: their paper (§6, "Benchmark") and their generator
(`raw/frechet/src/create_benchmark_decider.cpp`: `delta_star*(1. ± pow(2,l))`) say so, and
all 390,000 plus/minus pairs of the files fit 2^l to 1.6·10^−13. So l = −10 is 0.1% from
the distance, not 10^−10. Our text says 10^l in:

- `docs/src/decide.md:126` (public)
- `examples/benchmarks/cpp_compare/README.md:12` (public)
- `examples/benchmarks/cpp_compare/summarize.rb:7` and `:16` (comments) and **`:81`
  (code)**: `10.0**offset(files[k]) <= EPS` decides which disagreements an `eps` run
  allows, so with `eps > 0` it allows them in far fewer files than meant (l = −3 is
  2^−3 = 0.125 from the distance, read as 0.001). Only runs with `eps > 0` are affected.
- `examples/benchmarks/paper/bkn_sample.jl:18` (comment)
- `docs/private/paper_experiments.md:61`

Also say what k is: σ is drawn from ranks 2^k … 2^(k+1)−1 of the curves sorted by
Fréchet distance to π (k = 1 the nearest, hardest).

### 2. 1fe8ace slowed the decider on OV by 2.5× (box search splits far more)

**Fixed 2026-11-29**: SWEEP_CELLS = 64 (in the port too, LEAF = 64). A/B on random
query files of every set (3 alternating rounds, Ryzen): OV 1.8 times faster (Julia 260 →
145 ms, port 217 → 119 ms), the others within -4% to +11%; all answers unchanged (the
port: all 897,000 BKN queries, and the held-out and Conradi ones). Every timing was then
redone on the three machines; the frozen results are kept in
`archive/fd_cpp_results/1fe8ace_before_ov_fix/` (local, not tracked).

Found 2026-11-29, after the held-out tests (the code was frozen at 1fe8ace for them), on
the OV set of the benchmark of Conradi, van der Hoog and Rotenberg. 1fe8ace is much
faster than 63da42c everywhere else, and 2.5× slower on OV:

| Set (decider queries, Julia, Ryzen 7 5700G) | 63da42c | 1fe8ace | BKN (-O3) |
|:--|--:|--:|--:|
| OV (440 queries) | 104 ms | 260 ms | 233 ms |
| geolife (Conradi, 800) | 36.4 ms | 9.2 ms | 9.4 ms |
| pigeons | 71.7 ms | 14.4 ms | 23.3 ms |
| athens | 58.9 ms | 23.4 ms | 22.8 ms |
| drifter | 37.5 ms | 5.4 ms | 12.2 ms |
| porto (held out, 56,000) | 231 ms | 111 ms | 157 ms |

The bisection follows: the 100 OV pairs of the distance table take 1.70 s at 1fe8ace
against 0.61 s (the table in decide.md, measured before 1fe8ace); about 65 ms per pair
against 22 ms.

The counters on the OV queries (`xp_on`): 63da42c visits 310,740 boxes (80,001 split,
198,458 leaves swept, 3.61 M cells); 1fe8ace 2,443,904 boxes (1,221,795 split, 857,429
leaves swept, 2.90 M cells, 10.6 M free intervals). About 4 children per split before,
2 after (halving), and leaves of at most SWEEP_CELLS = 6 cells instead of DECIDE_BLOCK =
8. Larger leaves help only in part (SWEEP_CELLS = 8, 16, 32: 241, 204, 174 ms; geolife
unchanged at 9.0 ms); no single ablation switch brings the box count back down. The C++
port has the same structure (216 ms on OV against BKN's 233 ms).

Fixing it changes the code that the held-out tests froze: the published numbers are
those of 1fe8ace, and a fix would need the tests rerun (and said so).

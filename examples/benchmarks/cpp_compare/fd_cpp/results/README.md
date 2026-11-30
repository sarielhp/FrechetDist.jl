# Raw results of the decider comparison

The decider of Bringmann, Künnemann and Nusser (BKN, `FrechetLight::lessThanWithFilters`)
against `frechet_c_decide_exact` of FrechetDist, ported to C++ (`../fd_decider.cpp`) and
built into one program with theirs (`../fd_bench.cpp`, `../build.rb`), and against the
Julia package itself. The directories below hold the runs on three machines (the sha256
sums of the sources at the end); the tables and figures of the documentation are
computed from these files by `../summarize.rb`.

| Directory | Machine | Compiler | Julia |
|:--|:--|:--|:--|
| `ryzen7_5700g` | AMD Ryzen 7 5700G (x86-64, Zen 3), Linux | g++ 16.2 | 1.13.4 |
| `snapdragon_x1e78100` | Qualcomm Snapdragon X Elite X1E78100 (ARM64), Linux under WSL2 | g++ 16.2 | 1.13.4 |
| `core_ultra7_265` | Intel Core Ultra 7 265 (x86-64), Linux, pinned to a performance core | g++ 13.3 | 1.13.4 |

Every timing is on one thread, a whole pass over the queries of a file (each query with
its own copies of its curves), one untimed pass, then 30 timed passes, the minimum per
file, summed over the files (`../bench.rb`; `../pass.jl` for Julia). Rounds alternate
which code runs first. The builds: `o3` is `-O3 -march=native -fno-math-errno -flto`,
`o2` is `-O2 -fno-math-errno -flto` (the optimization level of their CMake build); both
codes get the same flags.

## The query sets

- **sample**: BKN's own decider queries (*Walking the Dog Fast in Practice*, SoCG 2019),
  every tenth file of `../../sample40.txt`: 4 files of 1000 queries per dataset
  (sigspatial, characters, geolife). The answers of the port equal BKN's on all their
  897,000 queries (`ryzen7_5700g/answers_full_*.err`).
- **porto**, **mopsi**: curves made by
  `../queries/convert.rb` (16,384 Porto taxi trips; 6,730 Mopsi routes in kilometers),
  pairs drawn by BKN's own generator (`create_benchmark_decider`, unchanged; k = 1..14 for
  Porto, 1..12 for Mopsi, 1000 pairs each), the Fréchet distance d* of each pair from its
  output, and the queries made by `../queries/make_queries.rb`: the distance d*(1 + δ) or
  d*(1 − δ) by a fair coin with a fixed seed, δ = 2^-10, 2^-14, 2^-18, 2^-22, so the
  answer of every query is known (`truth.txt`). 56,000 Porto queries and 47,992 Mopsi
  queries (pairs at distance 0 dropped).
- **conradi**: the curve pairs of the benchmark of Conradi, van der Hoog and Rotenberg
  (*On computing the (exact) Fréchet distance with a frog*, SoCG 2026; 200 pairs of
  each of its eight sets, 110 of OV, as `../../../frog/run.rb` reads them), with d* from BKN's
  `calcDistance` (within 1.6e-8 of the exact values) and the queries made the same way:
  6,040 queries.

`../queries/pairs/` holds the pairs and their d*; `../queries/queries.sha256` the sha256
sum of every query file (check with `sha256sum -c` in the directory of the queries).

## The files (per machine)

| File | Lines |
|:--|:--|
| `sample.txt`, `porto.txt`, `mopsi.txt`, `conradi.txt` | `<round> <set> <o3\|o2> <bkn\|fd> <ms> ms <n> queries <yes> yes` (10 rounds; Mopsi 6 on the Snapdragon and the Core Ultra) |
| `their_porto.txt`, `their_mopsi.txt` | `their <round> <set> <bkn\|fd> <ms> ms (...)`: BKN's own timing protocol (`deciderComparisonExp`, the mean of 5 runs per file), `o3` |
| `delta_porto.txt`, `delta_mopsi.txt` | `delta <round> <set> <e> <bkn\|fd> <ms> ms ...`: the files of one δ = 2^-e, `o3` |
| `jsample.txt`, `jporto.txt`, `jmopsi.txt`, `jconradi.txt` | `julia <round> <set> <ms> ms <n> queries <yes> yes [<k> differ from truth]`: FrechetDist in Julia (3 rounds; `jporto` and `jmopsi` 2 on the Snapdragon and the Core Ultra; round 3 of `jconradi` was run after the others, on 2026-11-30) |
| `ans_<set>.txt`, `ans_<set>.err` | the answers of the port per file (`<file> <0/1 per query>`), and the count of those that differ from BKN's; all agree with `truth.txt` |
| `ans_all.txt` | (Ryzen) the same counts for every set in one file: none differ |
| `load.txt` | (Ryzen, Core Ultra) `/proc/loadavg` at the start of each step |

Ryzen only: `answers_full_*.err` (the answers of the port on all 897,000 queries of
BKN: none differ), `their_full.txt` (BKN's protocol on all their query files, the
geolife files in four groups by k) and `sample40_once.txt` (one round on all 40 files
per dataset of `../../sample40.txt`). The Core Ultra ran a background load of 5 to 7
(other jobs at `nice 19`) throughout (`load.txt`), except round 3 of `jconradi`, at low
load. `ryzen7_5700g/bkn_inside_check.txt`: BKN's code in `fd_bench` against its
standalone build, within 1% (measured with the port of commit 1fe8ace; BKN's code and
`fd_bench.cpp` are the same since).

## The sources of these runs

```
598f93d695469468a00f82037c49780331bb9b15e02766328f5075bded204c6a  fd_decider.h
5532fb461dd334d47d3988f240a3f4302ffe1a887b864bc50a316df8cf2e4fd2  fd_bench.cpp
7219cc0afeaef95f957345e227b2ec0af9d699004b44259b14963f6dda41d614  fd_decider.cpp
3e5af09cca5d76fe635e6de58d369372f89be5d432df8ec21848b3d10d193785  src/frechet_decide_blocks.jl
```

Only comments of `src/frechet_decide_blocks.jl` changed after these runs.

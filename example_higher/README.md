# Fréchet distance between curves in higher dimensions

These examples compute Fréchet distances between real curves in high dimensions:
human motion in ℝ^46, freeway traffic in ℝ^963, hydraulic sensor data in ℝ^6000, and
video in ℝ^19200 (see [below](#real-data-in-higher-dimensions-compared-with-fred)).
The motion examples use the [CMU Graphics Lab Motion Capture Database](http://mocap.cs.cmu.edu/).
Each trial is a skeleton recorded at 120 Hz. Every frame becomes one vertex of a polygonal
curve, and its coordinates are the skeleton's joint angles in degrees.

## Running

From the repository root:

```sh
ruby example_higher/download.rb              # 41 trials of 5 subjects, about 9 MB, into example_higher/data/
julia example_higher/compare_two.jl          # one walk vs. one run, under five distances
julia example_higher/compare_two.jl 09_01 16_35 4   # any two trials, every 4th frame
julia example_higher/distance_matrix.jl      # all 820 pairs (about 40 s), nearest neighbours
julia example_higher/distance_matrix.jl 4 1.05      # every 4th frame, 1.05-approximation
```

The scripts start with `using QuickEnv # local`, which activates this directory's
`Project.toml`; FrechetDist resolves to the working tree. Both `data/` and `output/`
are ignored by git.

## Files

| File | Contents |
|---|---|
| `trials.txt` | The trials used, each with an activity class (walk, run, jump) taken from the database's description |
| `download.rb` | Fetches each subject's skeleton (`.asf`) and each trial's motion (`.amc`); files already present are kept |
| `mocap.jl` | Reads `.amc` files into `PntSeq{46,Float64}` curves |
| `compare_two.jl` | Exact and approximate Fréchet, VE-retractable Fréchet, discrete Fréchet and DTW between two trials, and the order the first four must satisfy |
| `distance_matrix.jl` | All-pairs exact Fréchet distances, nearest neighbours, mean distance between activities, and `output/distances.csv` |
| `prepare_pems.rb`, `prepare_kth.rb` | Download the traffic and video data and write curves to `data/curves/` (see [below](#real-data-in-higher-dimensions-compared-with-fred)) |
| `curves.jl`, `fred_curves.py` | All-pairs Fréchet distances of a prepared set, with this package and with Fred |
| `check_frechet.jl` | Independent check of those distances (Alt–Godau decision procedure, written from scratch) |
| `download_hydraulic.rb`, `hydraulic.jl`, `fred_hydraulic.py` | The hydraulic curves in ℝ^6000 (see [below](#comparison-with-a-published-experiment-curves-in-ℝ⁶⁰⁰⁰)) |
| `point_types.jl` | Static against vector points, per dimension: speed of the point kernels and compile time (see [below](#static-or-vector-points)) |
| `prepare_kth_all.rb`, `kth_classify.jl` | The whole KTH action database as curves (2391 clips, frames at 40 × 30 pixels), and action classification by the nearest neighbour under the Fréchet distance (on coordinates, or in the Hilbert space of a kernel), DTW, the discrete Fréchet distance and order-free baselines (see [below](#action-recognition-on-kth-and-hilbert-spaces)) |
| `hilbert_timing.jl` | The Fréchet distance of all pairs of a prepared set, on coordinates and in a Hilbert space of the same points: times and agreement |
| `mcnemar.rb` | McNemar's exact test between two classifiers, from the per-query files `kth_classify.jl` writes |
| `hilbert_accuracy.jl` | Random curves on coordinates and in a Hilbert space of the same points: how far the bisection and the exact distance agree |

## The curves

- **The root bone is dropped.** Its values are the position in the lab and the heading, so they depend on where the subject stood and which way it faced, not on the motion.
- **The hands, fingers and thumbs are dropped.** The database tracks them poorly, and their angles flip by 150 to 180 degrees between frames.
- **Frames with missing data are dropped.** These are frames where a bone reads exactly `0 0 0`; at most 7 frames per trial are affected.

The remaining 46 angles change by at most about 47 degrees between consecutive frames.

The Fréchet distance takes a maximum, so a single bad frame can decide it. That is why the
data is cleaned at all.

## What to expect

With exact distances (all 820 pairs in 38 s), the nearest other trial has the same
activity for 40 of the 41 trials. Excluding trials of the same subject, the nearest
trial matches for 35 of 41. The misses are all jumps matched with walks: only two
subjects contribute jumps, and a jump trial is mostly standing and stepping.

Keeping every 4th frame with a 1.05-approximation (`distance_matrix.jl 4 1.05`) takes
6.4 s instead of 38 s, and gives nearly the same results (40/41 and 36/41).
`ruby examples/benchmarks/reproduce.rb mocap` runs both.

## Comparison with a published experiment: curves in ℝ⁶⁰⁰⁰

Meintrup, Munteanu and Rohde, [*Random Projections and Sampling Algorithms for Clustering
of High-Dimensional Polygonal Curves*](https://arxiv.org/abs/1907.06969) (NeurIPS 2019,
Section 5), compute continuous Fréchet distances between six curves taken from the
[UCI hydraulic test rig data](https://archive.ics.uci.edu/dataset/447/condition+monitoring+of+hydraulic+systems).
Curve k is pressure sensor PSk. It has one vertex per machine cycle, 2205 in all, and
each vertex holds that cycle's 6000 samples. They report "roughly three hours" for
their sequential Alt–Godau implementation. Random projection and a CUDA version
together bring this to about 30 s "on average", on a cluster with Nvidia K40 GPUs. The
paper does not say whether these times are per distance or for all 15, and its code
link (dennisrohde.work/rp4frechet-code) no longer responds, so the comparison is
approximate.

```sh
ruby example_higher/download_hydraulic.rb               # 77 MB zip, PS1..PS6 extracted (450 MB)
python example_higher/fred_hydraulic.py [CYCLES[,CYCLES...] [DIMS]]  # Fred (Rohde's library), optional
julia example_higher/hydraulic.jl [CYCLES[,CYCLES...] [DIMS]]        # this package; lists Fred's results if present
```

Both scripts use only the first CYCLES vertices of each curve (a list of sizes,
default `50,100`) and the first DIMS coordinates (default 6000). A short run therefore
checks agreement and measures how the time scales. `hydraulic.jl` compiles once for all
sizes. It estimates the time for the full curves from the growth between the last two
sizes, and lists the pairs where a distance differs from Fred's by more than 10⁻⁸
relative. Both run to about 10⁻⁹ relative: Fred to 10⁻⁷ percent, `frechet_c_compute`
with tolerance 10⁻⁹ (`FRECHET_TOL`; the package default is 10⁻⁵).
Running with `2205 6000` uses the paper's curves; the hardware and implementations
differ.

[Fred](https://pypi.org/project/Fred-Frechet/) needs a C++ compiler; it has no wheel
for recent Pythons. Install it into the project cache:

```sh
python3 -m venv ~/.cache/FrechetDist/fred-venv
~/.cache/FrechetDist/fred-venv/bin/pip install Fred-Frechet
~/.cache/FrechetDist/fred-venv/bin/python example_higher/fred_hydraulic.py 50
```

- **Fred's tolerance:** Fred computes the continuous Fréchet distance by binary search, to within `continuous_frechet_error` percent (default 1%). The script sets this to 10⁻⁷ percent and uses one thread.
- **Easy truncations:** on the curves truncated to 50, 100 and 200 vertices, 14 of the 15 distances at each size needed no search in Fred: its quick lower and upper bounds already met. The other pair took 24 decisions.
- **Compile time:** the script uses `Vector` points (`GPntSeq{AnyDim}`), so the code is compiled once for every dimension (see [Static or vector points](#static-or-vector-points)). The times the script reports exclude it.

### Results (all 6000 coordinates, one thread)

| Vertices per curve | This package | Fred | Largest relative difference |
|---|---|---|---|
| 50   | 0.4 s   | 1.5 s  | 6.8·10⁻¹⁰ |
| 100  | 0.8 s   | 6.2 s  | 8.2·10⁻¹⁰ |
| 200  | 1.4 s   | 25.8 s | 8.6·10⁻¹⁰ |
| 2205 | 226.7 s | –      | – |

Times are for all 15 pairs, excluding compilation (`ruby
examples/benchmarks/reproduce.rb hydraulic` reruns them, about 5 minutes).

- **The full curves:** this package takes 227 s for all 15 distances, 0.7 to 49 s
  each. Fred is not run on them: its time grows from 1.5 s to 25.8 s between 50 and
  200 vertices. The paper reports "roughly three hours" for its sequential
  implementation.
- **Agreement:** at 200 vertices, `frechet_c_compute` and the exact distance
  (`exact_curves.jl hydraulic 200`) agree to 1.5·10⁻¹⁴, and Fred is within 8.6·10⁻¹⁰.

## Real data in higher dimensions, compared with Fred

Two more real datasets, chosen for high dimension and natural curves:

- **Freeway traffic, ℝ^963** ([UCI PEMS-SF](https://archive.ics.uci.edu/dataset/204/pems+sf),
  CC BY 4.0, 109 MB): occupancy rates of 963 San Francisco Bay Area freeway sensors
  every 10 minutes. Each of the 440 days (2008–2009) is a curve of 144 vertices.
  Labels are weekdays.
- **Video, ℝ^19200** ([KTH human actions](https://www.csc.kth.se/cvap/actions/),
  Schuldt, Laptev and Caputo, ICPR 2004): grayscale 160×120 video at 25 fps; every
  frame is a vertex, its pixels scaled to [0, 1]. A curve is the first repetition of an
  action in a video (64 to 150 frames), outdoors (condition d1), for 25 persons walking
  and boxing (`prepare_kth.rb ACTION...` takes other actions; 150–240 MB each).

```sh
ruby example_higher/prepare_pems.rb                     # download, write data/curves/pems/
ruby example_higher/prepare_kth.rb [ACTION ...]         # download, write data/curves/kth/ (needs ffmpeg)
julia example_higher/curves.jl SET [FIRST [LAST]]       # all pairs of curves FIRST..LAST (default 1..14)
python example_higher/fred_curves.py SET [FIRST [LAST]] # the same with Fred; curves.jl then compares
julia example_higher/check_frechet.jl SET FIRST LAST    # independent check of both
```

`check_frechet.jl` is the textbook Alt–Godau decision procedure, written from scratch
and sharing no code with FrechetDist, with a binary search over it to the last bit.
It is slow (O(nmd) per decision, about 60 per pair) but simple enough to trust.

Results (one thread; both at about 10⁻⁹ relative tolerance; times for all pairs,
excluding compilation; `ruby examples/benchmarks/reproduce.rb fred` reruns them):

| Set | Pairs | Vertices | D | This package | Fred | Speed-up | Ours: worst error | Fred: pairs wrong (worst) |
|---|---|---|---|---|---|---|---|---|
| PEMS days 1–10 | 45 | 144     | 963   | 8.3 s | 52.1 s  | 6.3× | 2.5·10⁻¹⁰ | 4 (1.3%) |
| KTH curves 1–5 | 10 | 64–150  | 19200 | 6.8 s | 102.7 s | 15×  | 8.8·10⁻¹⁰ | 1 (1.3%) |

- **Errors:** "worst error" is against the exact distance; `check_frechet.jl` confirms
  both and Fred's errors. Every wrong answer of Fred's is too low, so it is not the
  distance of any matching; ours is never below the true distance by more than
  rounding (it is the leash of a matching it returns).
- **Tolerance:** at the package's default tolerance (10⁻⁵) the PEMS run takes 3.2 s
  instead of 8.3 s, and its worst error is 8.3·10⁻⁶.
- **Nearest neighbours:** in the KTH set 4 of the 5 curves' nearest curve shows the
  same action. In PEMS 4 of the 10 days have the same weekday as their nearest day; the
  10 days hold each weekday at most twice.

## Action recognition on KTH, and Hilbert spaces

The whole [KTH human actions](https://www.csc.kth.se/cvap/actions/) database as
curves, for nearest-neighbour action classification under distances between clips,
among them the continuous Fréchet distance in the feature space of a Gaussian kernel on
frames (an infinite-dimensional space, through BasicCompGeometry's `HilbertSpace`).
The method, the full results and their analysis are in the manual page
[Curves in Hilbert spaces](https://sarielhp.github.io/FrechetDist.jl/dev/hilbert/).

```sh
ruby example_higher/prepare_kth_all.rb      # all 2391 clips at 40 x 30 pixels: data/curves/kth_40x30/ (needs ffmpeg)
julia -t 1 example_higher/kth_classify.jl split=val feature=diff methods=mean,dtw_sum,dfrechet,frechet_h
julia -t 1 example_higher/kth_classify.jl split=test feature=diff metric=gauss:4 methods=frechet_h
julia -t 1 example_higher/hilbert_timing.jl kth_40x30 40 exact   # coordinates against the Hilbert space
julia -t 1 example_higher/hilbert_accuracy.jl
```

`kth_classify.jl` takes `key=value` options (see its header): `split` (val or test, by
person, as Schuldt, Laptev and Caputo), `feature` (raw, centered or diff frames),
`methods`, `metric` (euclid, or gauss:C with s² = C times the median squared frame
distance), `qstep` (queries at a lower frame rate) and `every` (a subset of the
queries). It prints the accuracy per method and condition and a confusion matrix, and
writes the prediction of every query to `output/`.

Test accuracy on every 15th test clip (58 clips of 9 persons against 1528 clips of 16,
each distance with the feature and kernel chosen on validation; `ruby
examples/benchmarks/reproduce.rb kth`, about 9 minutes):

| Distance | Accuracy |
|---|---|
| mean difference frame (order-free) | 0.759 |
| Fréchet, Gaussian kernel (C = 4), difference frames | 0.655 |
| Fréchet, difference frames | 0.638 |
| DTW (sum), centered frames | 0.569 |
| discrete Fréchet, difference frames | 0.534 |

On 58 queries none of these differences is significant except the kernel Fréchet
distance against the discrete one (p = 0.039, McNemar); on validation, the continuous
Fréchet distance beats the discrete one on difference frames (0.712 against 0.538,
p = 0.012). The analysis is in the manual page.

Computed in a `HilbertSpace` of the frames, the Fréchet distance makes the same
predictions as on coordinates in less than half the time (7.8 s against 18.9 s for 52
validation queries), and `hilbert_timing.jl` finds it 4.7 to 14 times faster on pairs
of clips in ℝ^1200 and ℝ^19200 (bisection and exact distance; one thread).

## Static or vector points

Points are static vectors (`SVector{D}`, BasicCompGeometry's `Point{D}`). Their
length is part of the type, so the compiler unrolls the loops over the coordinates,
and points live on the stack or inline in arrays. That is ideal in the plane. In high
dimensions it backfires: the code is compiled again for every D, and both the compile
time and the unrolled code grow with D. A `Vector{Float64}` point has its length
known only at run time. Its code is compiled once for all dimensions and runs a
plain vectorized loop, but every point it creates is a heap allocation.
BasicCompGeometry's `GPntSeq{AnyDim,T,Vector{T}}` holds such points, and every
FrechetDist algorithm takes either kind (`src/fp_geometry_vec.jl` has the loop kernels).

`point_types.jl` measures where the crossover lies, for the three kernels the Fréchet
code spends its time in. `dist` is the distance between two points. `dps` is the
distance from a point to a segment, the main work of the free-space computations.
`comb` creates a point on a segment (a convex combination) and takes its distance to
a third point. For static points the script times FrechetDist's `fp_` functions; for
vector points, loop versions with the same arithmetic in the same order, the
point-to-segment distance in one pass. Each kernel runs on all pairs of two random
walks of 100 vertices, in a fresh process per point type and dimension.

```sh
julia example_higher/point_types.jl            # D = 2 ... 2048, about 1.5 minutes
julia example_higher/point_types.jl 64,128,256 # chosen dimensions
```

Nanoseconds per call (AMD Ryzen 7 5700G, Julia 1.13.4, one thread; `ruby
examples/benchmarks/reproduce.rb points`):

| D | `dist` static | vector | `dps` static | vector | `comb` static | vector | compile static | vector |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2.0 | 2.1 | 3.8 | 9.1 | 2.0 | 17.9 | 0.13 s | 0.19 s |
| 8 | 2.1 | 2.4 | 8.5 | 15.5 | 2.3 | 21.9 | 0.14 s | 0.19 s |
| 16 | 2.2 | 3.4 | 16.1 | 23.7 | 3.6 | 26.3 | 0.18 s | 0.19 s |
| 32 | 3.8 | 5.3 | 39.0 | 36.7 | 6.2 | 32.6 | 0.19 s | 0.20 s |
| 64 | 8.5 | 9.2 | 81.3 | 63.7 | 11.4 | 45.2 | 0.24 s | 0.19 s |
| 128 | 41.8 | 16.1 | 194.9 | 114.7 | 72.9 | 90.4 | 0.34 s | 0.19 s |
| 256 | 68.7 | 29.9 | 426.7 | 213.9 | 136.4 | 219.8 | 0.57 s | 0.19 s |
| 512 | 127.6 | 62.5 | 955.2 | 427.2 | 292.6 | 372.9 | 1.22 s | 0.20 s |
| 1024 | 265.9 | 129.3 | 2501.4 | 846.1 | 775.0 | 661.9 | 4.40 s | 0.19 s |
| 2048 | 700.8 | 237.7 | 7726.4 | 1704.2 | 1828.8 | 1364.1 | 13.20 s | 0.19 s |

The compile time is for these three kernels alone.

- **Up to D = 16, static points win.** The point-to-segment distance is 1.5 to 2.4
  times faster, and creating a point 7 to 11 times: an `SVector` costs nothing to
  create, a `Vector` is an allocation.
- **From D = 32 to 96 it is close.** The point-to-segment distance is about even at
  D = 32 and up to 1.45 times faster with vectors at D = 96, while creating points is
  still faster with static ones (1.7 to 5.3 times). Which wins depends on the mix of the two.
- **From D = 128 on, vectors win.** Distances are 2 to 3 times faster, and the
  point-to-segment distance 1.7 to 4.5 times. Creating points stays faster with static
  ones up to D = 512, and with vectors from D = 1024. Compile time also starts to
  matter: from D = 512 the static kernels alone need more than a second.
- **The results agree.** Both point types gave identical sums for every kernel and
  dimension, except a last-bit difference for `dps` at D = 4: the squared distances
  use `@fastmath`, which lets the compiler choose the order of the additions.

The allocation in `comb` can be avoided by writing new points into reused buffers.
That would move the crossover for creating points well below D = 1024.

## HDM05

The [HDM05](https://resources.mpi-inf.mpg.de/HDM05/) database stores data in the same
ASF/AMC format, but its site returned "403 Forbidden" when these examples were written.
`mocap.jl` should read its `.amc` files as well.

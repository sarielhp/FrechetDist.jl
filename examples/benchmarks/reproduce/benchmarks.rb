# frozen_string_literal: true

require 'time'
require_relative 'common'

# The run stage: the benchmarks, each a list of steps (commands). A step writes its output
# to <out>/<benchmark>/<step>.log and, when it succeeds, <step>.done; a step that is done
# is skipped (--force runs it again), so an interrupted run resumes where it stopped.
module Benchmarks
  include Common
  extend Common

  # A step: its command, extra environment, files to keep (example_higher/output/X =>
  # <step>.X... copied after the run), whether its CSV ("written to PATH" in its log) is kept.
  Step = Struct.new(:name, :cmd, :env, :keep, :csv, keyword_init: true)
  # A benchmark: what it reproduces, the setup parts it needs, its steps (a lambda of quick).
  Bench = Struct.new(:name, :desc, :minutes, :parts, :steps, keyword_init: true)

  CPP = File.join(BENCH, 'cpp_compare/run.rb')
  FROG_RUN = File.join(BENCH, 'frog/run.rb')
  SAMPLE = File.join(BENCH, 'cpp_compare/sample40.txt')

  module_function

  def step(name, *cmd, env: {}, keep: {}, csv: false) = Step.new(name: name, cmd: cmd, env: env, keep: keep, csv: csv)

  def julia(script, *args, threads: '1')
    ['julia', '-t', threads, '--startup-file=no', File.join(HIGHER, script), *args]
  end

  def fred(script, *args) = [FRED_PYTHON, File.join(HIGHER, script), *args]

  # The decider benchmark of Bringmann, Künnemann and Nusser (cpp_compare).
  def decider_steps(quick, out)
    sample = quick ? quick_sample(out) : SAMPLE
    env = { 'OUT' => File.join(out, 'sample'), 'SAMPLE' => sample, 'FD_MODE' => 'exact_lazy' }
    eager = env.merge('FD_MODE' => 'exact', 'TAG' => '_eager', 'PROGRAMS' => 'fd')
    [step('sample', 'ruby', CPP, '3', env: env), step('sample_eager', 'ruby', CPP, '3', env: eager)]
  end

  # The first 3 query files per dataset of the 40-file sample.
  def quick_sample(out)
    names = File.readlines(SAMPLE, chomp: true).group_by { |f| f[/\A[a-z]+/] }.values.flat_map { |fs| fs.first(3) }
    path = File.join(FileUtils.mkdir_p(out).first, 'quick_sample.txt')
    File.write(path, names.join("\n") << "\n")
    path
  end

  def decider_pid_steps(quick, out)
    env = { 'OUT' => File.join(out, 'sample'), 'SAMPLE' => quick ? quick_sample(out) : sample10(out) }
    [step('cpp', 'ruby', CPP, '3', env: env.merge('PROGRAMS' => 'cpp')),
     step('pid', 'ruby', CPP, '3', env: env.merge('FD_MODE' => 'pid', 'TAG' => '_pid', 'PROGRAMS' => 'fd'))]
  end

  # Every 4th file of the sample (10 per dataset): the decider of run_queries_test.jl is
  # about 100 times slower than the others.
  def sample10(out)
    path = File.join(FileUtils.mkdir_p(out).first, 'sample10.txt')
    File.write(path, File.readlines(SAMPLE).each_slice(4).map(&:first).join)
    path
  end

  # The frog benchmark (frog/run.rb): programs into <out>/.
  def frog_steps(progs, quick, out, pairs)
    count = quick ? '5' : pairs.to_s
    progs.map { |prog| step(prog, 'ruby', FROG_RUN, prog, out, count) }
  end

  def distance_steps(quick, out)
    progs = %w[bisect bisect14 bkn bkn14]
    progs << 'cgal' if File.exist?(File.join(BUILD, 'cgal_dist'))
    frog_steps(progs, quick, out, 100)
  end

  def exact_steps(quick, out) = frog_steps(%w[exact tables sweep dijkstra], quick, out, 50)

  # High-dimensional curves against Fred (docs/src/high_dimensional.md): Fred and
  # frechet_c_compute at 1e-9 and 1e-5, the exact distance on 1 thread and on all.
  def fred_steps(quick, _out)
    sets = quick ? [%w[pems 1 4], %w[kth 1 3]] : [%w[pems 1 10], %w[kth 1 5]]
    tol5 = { 'FRECHET_TOL' => '1e-5' }
    steps = sets.flat_map do |set, first, last|
      tag = "#{set}_#{first}-#{last}"
      [step("fred_#{set}", *fred('fred_curves.py', set, first, last)),
       step("fred_#{set}_tol5", *fred('fred_curves.py', set, first, last), env: tol5),
       step("ours_#{set}", *julia('curves.jl', set, first, last)),
       step("ours_#{set}_tol5", *julia('curves.jl', set, first, last), env: tol5),
       step("exact_#{set}_t1", *julia('exact_curves.jl', set, first, last), keep: { "#{tag}_exact.csv" => 't1' }),
       step("exact_#{set}_tn", *julia('exact_curves.jl', set, first, last, threads: 'auto'),
            keep: { "#{tag}_exact.csv" => 'tn' })]
    end
    return steps if quick

    steps + sets.map { |set, first, last| step("check_#{set}", *julia('check_frechet.jl', set, first, last)) }
  end

  # The hydraulic curves in R^6000 (Meintrup, Munteanu and Rohde).
  # Against Fred, the first 50 to 200 vertices of the curves (Fred's time grows fast with
  # the length); the exact distance checks both at 200 vertices. At full size (2205
  # vertices), frechet_c_compute alone.
  def hydraulic_steps(quick, _out)
    sizes, exact = quick ? %w[50 50] : %w[50,100,200 200]
    keep = ->(s) { { "hydraulic_#{exact}x6000_exact.csv" => s } }
    steps = [step('fred', *fred('fred_hydraulic.py', sizes)), step('ours', *julia('hydraulic.jl', sizes)),
             step('exact_t1', *julia('exact_curves.jl', 'hydraulic', exact), keep: keep.call('t1')),
             step('exact_tn', *julia('exact_curves.jl', 'hydraulic', exact, threads: 'auto'), keep: keep.call('tn'))]
    quick ? steps : steps << step('ours_full', *julia('hydraulic.jl', '2205'))
  end

  # Curves in a Hilbert space (docs/src/hilbert.md, Costs: pairs of clips).
  # hilbert_timing.jl with "exact" times the bisection and the exact distance.
  def hilbert_steps(quick, _out)
    small, large = quick ? %w[6 4] : %w[40 12]
    [step('timing_40x30', *julia('hilbert_timing.jl', 'kth_40x30', small, 'exact')),
     step('timing_kth', *julia('hilbert_timing.jl', 'kth', large, 'exact')),
     step('accuracy', *julia('hilbert_accuracy.jl'))]
  end

  # Action recognition on KTH (docs/src/hilbert.md): kth_classify.jl on every
  # KTH_EVERY-th query (52 validation and 58 test clips, against all the references),
  # about 10 minutes. The comparisons of the manual: the distances on the three features
  # (validation), the kernel width on diff, the test persons, a third of the frame rate,
  # and the kernel mean embedding (MMD).
  KTH_EVERY = 15 # odd: the clips of a person and action are its 4 conditions in a row
  KTH_RUNS = [
    %w[val_raw split=val feature=raw methods=mean,dtw_sum,dfrechet,frechet_h],
    %w[val_centered split=val feature=centered methods=mean,dtw_sum,dfrechet,frechet_h],
    %w[val_diff split=val feature=diff methods=mean,dtw_sum,dtw,dfrechet,frechet,frechet_h],
    %w[val_diff_gauss1 split=val feature=diff metric=gauss:1 methods=frechet_h],
    %w[val_diff_gauss4 split=val feature=diff metric=gauss:4 methods=frechet_h],
    %w[val_diff_gauss16 split=val feature=diff metric=gauss:16 methods=frechet_h],
    %w[val_diff_mmd split=val feature=diff metric=gauss:4 methods=mean],
    %w[val_centered_q3 split=val feature=centered qstep=3 methods=mean,dtw_sum,dfrechet,frechet_h],
    %w[test_centered split=test feature=centered methods=dtw_sum,frechet_h],
    %w[test_diff split=test feature=diff methods=mean,dtw_sum,dfrechet,frechet_h],
    %w[test_diff_gauss4 split=test feature=diff metric=gauss:4 methods=frechet_h]
  ].freeze

  # One process for all the runs (kth_classify.jl takes option groups separated by --);
  # the CSV of each run is kept as <run>.csv.
  def kth_steps(quick, _out)
    runs = quick ? KTH_RUNS.values_at(2, 9, 10) : KTH_RUNS
    every = "every=#{quick ? 5 * KTH_EVERY : KTH_EVERY}"
    args = runs.flat_map { |_, *opts| ['--', *opts, every] }.drop(1)
    [step('classify', *julia('kth_classify.jl', *args), csv: runs.map(&:first))]
  end

  # The motion-capture trials (example_higher/README.md, What to expect).
  def mocap_steps(quick, _out)
    approx = step('stride4_approx', *julia('distance_matrix.jl', '4', '1.05'))
    quick ? [approx] : [step('exact', *julia('distance_matrix.jl')), approx]
  end

  # The checks of frechet_c_compute_exact (docs/src/exact.md, Checks).
  def checks_steps(quick, _out)
    [step('exact_checks', 'julia', '-t', '1', '--startup-file=no', "--project=#{ROOT}",
          File.join(BENCH, 'exact_checks.jl'), *(%w[300 150 300] if quick))]
  end

  def points_steps(quick, _out) = [step('point_types', *julia('point_types.jl', *('2,3,128' if quick)))]

  BENCHMARKS = [
    Bench.new(name: 'decider', desc: 'decider benchmark of BKN: C++ against frechet_c_decide_exact', minutes: 3,
              parts: %i[julia_envs bkn bkn_data], steps: method(:decider_steps)),
    Bench.new(name: 'decider_pid', desc: 'the same, with the decider of run_queries_test.jl', minutes: 6,
              parts: %i[julia_envs bkn bkn_data], steps: method(:decider_pid_steps)),
    Bench.new(name: 'distance', desc: 'the distance on the frog benchmark: bisection, BKN, CGAL', minutes: 5,
              parts: %i[julia_envs bkn cgal frog suite geolife pigeons bench_data], steps: method(:distance_steps)),
    Bench.new(name: 'exact', desc: 'the exact distance on the frog benchmark: ours against frog', minutes: 7,
              parts: %i[julia_envs frog suite geolife pigeons bench_data], steps: method(:exact_steps)),
    Bench.new(name: 'fred', desc: 'high-dimensional curves (traffic, video) against Fred', minutes: 9,
              parts: %i[julia_envs higher_env fred pems kth], steps: method(:fred_steps)),
    Bench.new(name: 'hydraulic', desc: 'the hydraulic curves in R^6000 against Fred', minutes: 5,
              parts: %i[julia_envs higher_env fred hydraulic], steps: method(:hydraulic_steps)),
    Bench.new(name: 'hilbert', desc: 'Hilbert spaces against coordinates: time and accuracy', minutes: 4,
              parts: %i[julia_envs higher_env kth kth_all], steps: method(:hilbert_steps)),
    Bench.new(name: 'kth', desc: 'action classification on KTH, every 15th query (accuracy and times)', minutes: 9,
              parts: %i[julia_envs higher_env kth_all], steps: method(:kth_steps)),
    Bench.new(name: 'mocap', desc: 'motion-capture trials: nearest neighbours, exact and approximate', minutes: 1,
              parts: %i[julia_envs higher_env mocap], steps: method(:mocap_steps)),
    Bench.new(name: 'checks', desc: 'checks of the exact distance: its two methods, the narrow listing', minutes: 1,
              parts: %i[julia_envs], steps: method(:checks_steps)),
    Bench.new(name: 'points', desc: 'static against vector points across dimensions', minutes: 2,
              parts: %i[julia_envs higher_env], steps: method(:points_steps))
  ].freeze

  def find(name) = BENCHMARKS.find { |b| b.name == name } || abort("unknown benchmark #{name}; see --list")

  # Runs the steps of each benchmark in order. A failed step ends its benchmark (later
  # steps may need its output); the other benchmarks still run, and the stage fails at
  # the end.
  def run(benches, out, quick:, force:)
    source = snapshot(out)
    failed = benches.reject do |bench|
      dir = FileUtils.mkdir_p(File.join(out, bench.name)).first
      bench.steps.call(quick, dir).all? { |s| run_step(s, dir, force, source) }
    end
    abort "failed: #{failed.map(&:name).join(', ')} (see the logs above)" unless failed.empty?
  end

  # The package source measured (src/, Project.toml), copied to <out>/source/<digest>/
  # once; each step records the digest in its .done file.
  def snapshot(out)
    files = ['Project.toml', *Dir.glob('src/**/*', base: ROOT).select { |f| File.file?(File.join(ROOT, f)) }].sort
    sum = Digest::SHA256.hexdigest(files.map { |f| "#{digest(File.join(ROOT, f))}  #{f}\n" }.join)[0, 16]
    dir = File.join(out, 'source', sum)
    return sum if Dir.exist?(dir)

    files.each do |f|
      FileUtils.mkdir_p(File.dirname(File.join(dir, f)))
      FileUtils.cp(File.join(ROOT, f), File.join(dir, f))
    end
    sum
  end

  def run_step(step, dir, force, source)
    done = File.join(dir, "#{step.name}.done")
    return say("#{rel(dir)}/#{step.name}: done before (--force runs it again)") || true if File.exist?(done) && !force

    say "#{rel(dir)}/#{step.name}: #{step.cmd.map { |c| rel(c) }.join(' ')}"
    log = File.join(dir, "#{step.name}.log")
    t0 = Time.now
    ok = system(QUIET_ENV.merge(step.env), *step.cmd, chdir: ROOT, out: log, err: %i[child out])
    return warn("   FAILED; the end of #{rel(log)}:\n#{File.readlines(log).last(15).join}") || false unless ok

    keep_outputs(step, dir, log)
    File.write(done, "#{Time.now.iso8601} #{format('%.1f', Time.now - t0)} s source #{source}\n")
  end

  def keep_outputs(step, dir, log)
    step.keep.each do |file, suffix|
      FileUtils.cp(File.join(HIGHER, 'output', file), File.join(dir, file.sub('.csv', "_#{suffix}.csv")))
    end
    return unless step.csv

    names = step.csv == true ? [step.name] : step.csv
    File.read(log).scan(/written to (\S+\.csv)/).flatten.zip(names) do |csv, name|
      FileUtils.cp(csv, File.join(dir, "#{name}.csv"))
    end
  end
end

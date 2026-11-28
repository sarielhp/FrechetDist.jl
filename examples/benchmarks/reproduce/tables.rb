# frozen_string_literal: true

require 'csv'
require 'etc'
require_relative 'common'
require_relative 'benchmarks'

# The tables stage: <out>/tables.md from the outputs of the run stage, with the machine
# and the versions. A benchmark not run shows as missing; the tables follow those of the
# manual (docs/src/decide.md, exact.md, high_dimensional.md, hilbert.md, index.md).
module Tables
  include Common
  extend Common

  SETS = %w[sigspatial characters geolife].freeze
  WRONG = 1e-8 # relative error above which a distance counts as wrong

  module_function

  def write(out, quick)
    text = [header(out, quick), decider(out), frog(out), fred(out), hydraulic(out), hilbert(out), kth(out), checks(out),
            mocap(out), points].join("\n")
    path = File.join(out, 'tables.md')
    File.write(path, text)
    say "tables: #{rel(path)}"
  end

  def capture(*cmd, env: {})
    out, _status = Open3.capture2e(QUIET_ENV.merge(env), *cmd, chdir: ROOT)
    out.strip
  rescue SystemCallError
    'not found'
  end

  def md_table(head, rows)
    ["| #{head.join(' | ')} |", "|:--|#{'--:|' * (head.size - 1)}", *rows.map { |r| "| #{r.join(' | ')} |" }, '']
  end

  def code(text) = ['```', text, '```', '']

  def header(out, quick)
    cpu = File.read('/proc/cpuinfo')[/model name\s*:\s*(.*)/, 1] rescue 'unknown' # rubocop:disable Style/RescueModifier
    commit = capture('git', 'describe', '--always', '--dirty')
    commit = 'not a git checkout' if commit.include?('fatal')
    version = File.read(File.join(ROOT, 'Project.toml'))[/^version = "(.*)"/, 1]
    fred = capture(FRED_PYTHON, '-c', 'import importlib.metadata as m; print(m.version("Fred-Frechet"))')
    ["# Benchmark results#{' (quick mode: small subsets, not comparable to the manual)' if quick}", '',
     "- Date: #{Time.now.strftime('%Y-%m-%d %H:%M')}; FrechetDist #{version} (#{commit})",
     "- Machine: #{cpu}, #{Etc.nprocessors} hardware threads; `-t auto` uses all of them",
     "- #{capture('julia', '--version')}; #{capture('g++', '--version').lines.first&.strip}; " \
     "#{capture('python3', '--version')}; Fred #{fred}", *sources(out), '']
  end

  # The package sources the steps ran on (the digests in their .done files).
  def sources(out)
    sums = Dir.glob(File.join(out, '*/*.done')).filter_map { |f| File.read(f)[/source (\h+)/, 1] }.tally
    return [] if sums.empty?

    list = sums.map { |sum, n| "`#{sum}` (#{n} steps)" }.join(', ')
    ["- Source measured (src/ and Project.toml; copies in #{rel(File.join(out, 'source'))}/): #{list}"]
  end

  # --- The decider benchmark ---------------------------------------------------------

  # file => [queries, ms, loading ms] of a cpp_compare log.
  def read_log(path)
    File.foreach(path).filter_map do |line|
      f = line.split
      [File.basename(f[0]), [f[1].to_i, f[3].to_f, f[4].to_f]] if f.size >= 4 && f[0].end_with?('.txt')
    end.to_h
  end

  # Queries answered differently (the radius is printed with different digits).
  def disagreements(dir, set, tag)
    a = File.readlines(File.join(dir, "#{set}_cpp_answers.txt")).map(&:split)
    b = File.readlines(File.join(dir, "#{set}_fd#{tag}_answers.txt")).map(&:split)
    same = a.size == b.size && a.zip(b).all? { |x, y| x[0..1] == y[0..1] && x[2].to_f.to_r == y[2].to_f.to_r }
    same ? a.zip(b).count { |x, y| x[3] != y[3] }.to_s : 'different queries'
  end

  def logs_of(dir, set, tag)
    cpp_log = File.join(dir, "#{set}_cpp.log")
    fd_log = File.join(dir, "#{set}_fd#{tag}.log")
    return nil unless File.exist?(cpp_log) && File.exist?(fd_log)

    [read_log(cpp_log), read_log(fd_log)]
  end

  def secs(log, files, col = 1) = files.sum { |f| log[f][col] } / 1000

  def decider_rows(dir, tag)
    SETS.filter_map do |set|
      cpp, fd = logs_of(dir, set, tag) || next
      files = cpp.keys & fd.keys
      c = secs(cpp, files)
      d = secs(fd, files)
      [set, files.size, files.sum { |f| cpp[f][0] }, format('%.3f', c), format('%.3f', d), format('%.2f', d / c),
       files.count { |f| fd[f][1] < cpp[f][1] }, disagreements(dir, set, tag)]
    end
  end

  def decider_table(title, dir, tag)
    rows = decider_rows(dir, tag)
    return ["### #{title}", '', '(not run)', ''] if rows.empty?

    head = ['Dataset', 'query files', 'queries', 'C++ s', 'FrechetDist s', 'ratio', 'FrechetDist faster', 'disagreements']
    ["### #{title}", '', *md_table(head, rows)]
  end

  # The sample with the trees built when the curves are read (exact, untimed) and on
  # demand (exact_lazy, timed), and the files FrechetDist loses.
  def trees_table(dir)
    rows = SETS.filter_map do |set|
      cpp, lazy = logs_of(dir, set, '') || next
      _, eager = logs_of(dir, set, '_eager') || next
      files = cpp.keys & lazy.keys & eager.keys
      [set, format('%.3f', secs(cpp, files)), format('%.3f', secs(eager, files)), format('%.3f', secs(eager, files, 2)),
       format('%.3f', secs(lazy, files)), format('%.2f', secs(lazy, files) / secs(cpp, files))]
    end
    return [] if rows.empty?

    ['### The sample: trees built when the curves are read, or on demand', '',
     *md_table(['Dataset', 'C++ s', 'trees built when read (exact) s', 'loading, trees included (untimed) s',
                'trees built on demand (exact_lazy) s', 'on demand / C++'], rows),
     *losses(dir)]
  end

  def losses(dir)
    SETS.filter_map do |set|
      cpp, fd = logs_of(dir, set, '') || next
      lost = (cpp.keys & fd.keys).reject { |f| fd[f][1] < cpp[f][1] }
      next "- #{set}: FrechetDist faster on every file" if lost.empty?

      worst = lost.max_by { |f| fd[f][1] - cpp[f][1] }
      offsets = lost.map { |f| f[/_(-?\d+)_(plus|minus)\.txt\z/, 1] }.tally.sort.map { |l, n| "l=#{l}: #{n}" }
      format('- %<s>s: slower on %<n>d files (%<o>s); the largest loss %<f>s, %<a>.3f ms against %<b>.3f ms',
             s: set, n: lost.size, o: offsets.join(', '), f: worst, a: fd[worst][1], b: cpp[worst][1])
    end << ''
  end

  def decider(out)
    dir = File.join(out, 'decider')
    pid_dir = File.join(out, 'decider_pid', 'sample')
    breakdown = summary(File.join(dir, 'sample'), '')
    pid = summary(pid_dir, '_pid')
    ['## The decider benchmark of Bringmann, Künnemann and Nusser (docs/src/decide.md)', '',
     *decider_table('40 query files per dataset, trees built in the timed decisions (exact_lazy)',
                    File.join(dir, 'sample'), ''),
     *trees_table(File.join(dir, 'sample')),
     *decider_table('Every 4th file of the sample, the decider of run_queries_test.jl (pid)', pid_dir, '_pid'),
     *breakdown, *pid]
  end

  # The output of cpp_compare/summarize.rb: totals with the loading times, by query offset.
  def summary(dir, tag)
    return [] unless File.exist?(File.join(dir, "sigspatial_fd#{tag}.log"))

    text = capture('ruby', File.join(BENCH, 'cpp_compare/summarize.rb'), *(tag.empty? ? [] : [tag]), env: { 'OUT' => dir })
    ["#{rel(dir)} (FD#{tag}), with the loading times and by query offset:", '', *code(text)]
  end

  # --- The frog benchmark ------------------------------------------------------------

  def frog(out)
    text = capture('ruby', File.join(BENCH, 'frog/summarize.rb'), File.join(out, 'distance'), File.join(out, 'exact'))
    ['## The frog benchmark (docs/src/decide.md, docs/src/exact.md)', '', text, '']
  end

  # --- High dimensions against Fred ------------------------------------------------------

  # { [a, b] => [distance, seconds] } of a results CSV, or nil.
  def results(path)
    return nil unless File.exist?(path)

    CSV.read(path, headers: true).to_h { |r| [[r[0], r[1]], [r['distance'].to_f, r['seconds'].to_f]] }
  end

  def total(res) = res ? format('%.1f', res.values.sum { |_, s| s }) : '–'

  # Pairs more than WRONG relative from the exact distances, and the worst signed error.
  def errors(res, exact)
    return %w[– –] unless res && exact

    rel = (res.keys & exact.keys).map { |k| (res[k][0] - exact[k][0]) / exact[k][0] }
    worst = rel.max_by(&:abs) || 0.0
    ["#{rel.count { |e| e.abs > WRONG }} of #{rel.size}", format('%+.2g', worst)]
  end

  def speedup(fred, exact) = fred && exact ? format('%.0f×', fred.values.sum { |_, s| s } / exact.values.sum { |_, s| s }) : '–'

  # [label, Fred, ours, ours at 1e-5, Fred at 1e-5, exact 1 thread, exact all threads].
  def fred_sets(out)
    hout = File.join(HIGHER, 'output')
    tags = Dir.glob(File.join(out, 'fred', '*_exact_t1.csv')).map { |f| File.basename(f, '_exact_t1.csv') }.sort
    sets = tags.map do |tag|
      [tag, results("#{hout}/#{tag}_fred.csv"), results("#{hout}/#{tag}_julia.csv"),
       results("#{hout}/#{tag}_tol1e-5_julia.csv"), results("#{hout}/#{tag}_tol1e-5_fred.csv"),
       results("#{out}/fred/#{tag}_exact_t1.csv"), results("#{out}/fred/#{tag}_exact_tn.csv")]
    end
    Dir.glob(File.join(out, 'hydraulic', 'hydraulic_*_exact_t1.csv')).each do |f|
      h = File.basename(f, '_exact_t1.csv')
      size = h.delete_prefix('hydraulic_')
      sets << [h, results("#{hout}/hydraulic_fred_#{size}.csv"), results("#{hout}/hydraulic_julia_#{size}.csv"),
               results("#{hout}/hydraulic_julia_#{size}_tol1e-5.csv"), nil, results(f),
               results("#{out}/hydraulic/#{h}_exact_tn.csv")]
    end
    sets.reject { |s| s.drop(1).all?(&:nil?) }
  end

  def fred(out)
    sets = fred_sets(out)
    return ['## High-dimensional curves against Fred', '', '(not run)', ''] if sets.empty?

    timing = sets.map do |l, fr, us, us5, fr5, e1, en|
      [l, us&.size || e1&.size, total(fr), total(us), total(fr5), total(us5), total(e1), total(en),
       "#{speedup(fr, e1)} / #{speedup(fr, en)}"]
    end
    accuracy = sets.map do |l, fr, us, us5, fr5, e1, en|
      exact = e1 || en
      [l, *errors(fr, exact), *errors(us, exact), *errors(fr5, exact), *errors(us5, exact)]
    end
    checks = %w[pems kth].filter_map do |set|
      log = File.join(out, "fred/check_#{set}.log")
      ["Independent check (check_frechet.jl, #{set}):", '', *code(File.read(log).strip)] if File.exist?(log)
    end
    ['## High-dimensional curves against Fred (docs/src/high_dimensional.md)', '', 'Total seconds:', '',
     *md_table(['Set', 'pairs', 'Fred 1e-9', 'ours 1e-9', 'Fred 1e-5', 'ours 1e-5', 'exact, 1 thread',
                'exact, all threads', 'speed-up of exact over Fred 1e-9 (1 / all threads)'], timing),
     "Against the exact distances (wrong: more than #{WRONG} relative; worst: signed relative error):", '',
     *md_table(['Set', 'Fred 1e-9 wrong', 'worst', 'ours 1e-9 wrong', 'worst', 'Fred 1e-5 wrong', 'worst',
                'ours 1e-5 wrong', 'worst'], accuracy),
     'Seconds per pair, least / median / most:', '',
     *md_table(['Set', *PROGRAMS], sets.map { |l, *res| [l, *res.map { |r| spread(r) }] }),
     'The pairs off by more than the threshold (answer against the exact distance):', '',
     *wrong_pairs(sets), '', *checks.flatten]
  end

  PROGRAMS = ['Fred 1e-9', 'ours 1e-9', 'ours 1e-5', 'Fred 1e-5', 'exact, 1 thread', 'exact, all threads'].freeze

  def spread(res)
    return '–' unless res

    t = res.values.map(&:last).sort
    format('%<a>.3g / %<b>.3g / %<c>.3g', a: t.first, b: t[(t.size - 1) / 2], c: t.last)
  end

  def wrong_pairs(sets)
    lines = sets.flat_map do |l, *res|
      exact = res[4] || res[5]
      next [] unless exact

      res.first(4).zip(PROGRAMS).flat_map do |r, name|
        (r ? r.keys & exact.keys : []).filter_map do |k|
          d = r[k][0]
          e = exact[k][0]
          format('- %<l>s, %<p>s, %<k>s: %<d>.10g against %<e>.10g', l: l, p: name, k: k.join('–'), d: d, e: e) if ((d - e) / e).abs > WRONG
        end
      end
    end
    lines.empty? ? ['- none'] : lines
  end

  def hydraulic(out)
    hout = File.join(HIGHER, 'output')
    rows = [50, 100, 200, 400, 2205].filter_map do |n|
      us = results("#{hout}/hydraulic_julia_#{n}x6000.csv")
      fr = results("#{hout}/hydraulic_fred_#{n}x6000.csv")
      next unless us || fr

      diff = us && fr ? (us.keys & fr.keys).map { |k| ((us[k][0] - fr[k][0]) / us[k][0]).abs }.max : nil
      [n, total(us), total(fr), diff ? format('%.2g', diff) : '–']
    end
    return [] if rows.empty? || !Dir.exist?(File.join(out, 'hydraulic'))

    ['### The hydraulic curves, truncated (example_higher/README.md)', '',
     *md_table(['Vertices per curve', 'ours s', 'Fred s', 'largest relative difference'], rows),
     *fred_decisions(File.join(out, 'hydraulic'))]
  end

  # Per size, from the logs of fred_hydraulic.py: the pairs Fred answered without a search
  # (its bounds met), and the least and most decisions of the others.
  def fred_decisions(dir)
    lines = %w[fred].flat_map do |name|
      log = File.join(dir, "#{name}.log")
      next [] unless File.exist?(log)

      File.read(log).split(/^Fred: /).drop(1).map do |part|
        n = part[/\A(\d+) vertices/, 1]
        d = part.scan(/\((\d+) decisions\)/).flatten.map(&:to_i)
        searched = d.reject(&:zero?)
        "- #{n} vertices: #{d.size - searched.size} of #{d.size} pairs without a search" +
          (searched.empty? ? '' : ", the others #{searched.min} to #{searched.max} decisions")
      end
    end
    lines.empty? ? [] : ['Decisions of Fred (fred_hydraulic.py):', '', *lines, '']
  end

  # --- Hilbert spaces, KTH, point types -----------------------------------------------

  def logs(dir, title)
    files = Dir.glob(File.join(dir, '*.log'))
    return [] if files.empty?

    ["## #{title}", '', *files.flat_map { |f| ["`#{File.basename(f, '.log')}`:", '', *code(File.read(f).strip)] }]
  end

  def hilbert(out) = logs(File.join(out, 'hilbert'), 'Hilbert spaces against coordinates (docs/src/hilbert.md, Costs)')

  def kth_rows(dir)
    Dir.glob(File.join(dir, '*.csv')).flat_map do |path|
      rows = CSV.read(path, headers: true)
      methods = rows.headers.drop(3).reject { |h| h.end_with?('_s') }
      methods.map do |m|
        acc = rows.count { |r| r[m] == r['label'] }.fdiv(rows.size)
        [File.basename(path, '.csv'), m, rows.size, format('%.3f', acc), format('%.1f', rows.sum { |r| r["#{m}_s"].to_f })]
      end
    end
  end

  # McNemar's exact test on the pairs the manual compares (docs/src/hilbert.md).
  MCNEMAR = [
    %w[test_diff:frechet_h test_diff:mean], %w[test_diff:frechet_h test_centered:dtw_sum],
    %w[test_diff:frechet_h test_diff:dfrechet], %w[test_diff_gauss4:frechet_h test_diff:mean],
    %w[test_diff_gauss4:frechet_h test_centered:dtw_sum], %w[test_diff_gauss4:frechet_h test_diff:dfrechet],
    %w[test_diff_gauss4:frechet_h test_diff:frechet_h], %w[test_centered:frechet_h test_centered:dtw_sum],
    %w[val_diff:frechet_h val_diff:dfrechet], %w[val_raw:frechet_h val_raw:dfrechet],
    %w[val_centered:frechet_h val_centered:dfrechet], %w[val_centered_q3:frechet_h val_centered_q3:dfrechet],
    %w[val_diff_gauss4:frechet_h val_diff:frechet_h], %w[val_diff_gauss4:frechet_h val_diff:mean],
    %w[val_diff_mmd:mean val_diff:mean]
  ].freeze

  def mcnemar(dir)
    MCNEMAR.filter_map do |a, b|
      args = [a, b].map { |x| "#{File.join(dir, x.split(':').first)}.csv:#{x.split(':').last}" }
      next unless args.all? { |x| File.exist?(x.split(':').first) }

      "#{a} against #{b}: #{capture('ruby', File.join(HIGHER, 'mcnemar.rb'), *args)}"
    end
  end

  KTH_METHODS = %w[mean dtw_sum dtw dfrechet frechet frechet_h].freeze

  # { run => { method => accuracy } }.
  def accuracies(rows) = rows.group_by(&:first).transform_values { |rs| rs.to_h { |r| [r[1], r[3]] } }

  # Methods against features (validation, test, or queries at a third of the frame rate).
  def pivot(acc, title, runs)
    cols = runs.select { |_, run| acc[run] }
    return [] if cols.empty?

    rows = KTH_METHODS.filter_map do |m|
      vals = cols.map { |_, run| acc[run][m] || '–' }
      [m, *vals] unless vals.all?('–')
    end
    ["### #{title}", '', *md_table(['Method', *cols.map(&:first)], rows)]
  end

  # The Gaussian kernel: frechet_h against the width C, per feature (validation).
  def kernels(acc)
    runs = acc.keys.filter_map { |run| run.match(/\Aval_(\w+)_gauss([\d.]+)\z/) }
    rows = runs.group_by { |m| m[1] }.map do |feature, ms|
      [feature, ms.sort_by { |m| m[2].to_f }.map { |m| "C = #{m[2]}: #{acc[m[0]]['frechet_h']}" }.join(', ')]
    end
    rows.empty? ? [] : ['### The Gaussian kernel on validation (frechet_h)', '', *md_table(%w[Feature Accuracy], rows)]
  end

  def kth(out)
    dir = File.join(out, 'kth')
    rows = kth_rows(dir)
    return [] if rows.empty?

    acc = accuracies(rows)
    feats = %w[raw centered diff]
    mmd = [['val_diff_mmd', 'MMD (Gaussian kernel, C = 4)'], ['val_diff', 'mean frame']]
    ['## Action recognition on KTH (docs/src/hilbert.md)', '',
     *pivot(acc, 'Validation', feats.map { |f| [f, "val_#{f}"] }), *kernels(acc),
     *pivot(acc, 'Test', feats.map { |f| [f, "test_#{f}"] } << ['diff, kernel C = 4', 'test_diff_gauss4']),
     *pivot(acc, 'Validation, queries at a third of the frame rate', feats.first(2).map { |f| [f, "val_#{f}_q3"] }),
     *mmd.filter_map { |run, name| "- Validation, diff, order-free, #{name}: #{acc.dig(run, 'mean')}" if acc[run] },
     '', '### All runs', '',
     *md_table(%w[Run Method Queries Accuracy Seconds], rows), "McNemar's exact test:", '', *code(mcnemar(dir).join("\n"))]
  end

  # The logs of the checks of the exact distance and of the motion-capture trials.
  def checks(out) = logs(File.join(out, 'checks'), 'Checks of the exact distance (docs/src/exact.md, Checks)')
  def mocap(out) = logs(File.join(out, 'mocap'), 'Motion-capture trials (example_higher/README.md, What to expect)')

  def points
    path = File.join(HIGHER, 'output/point_types.csv')
    return [] unless File.exist?(path)

    by = CSV.read(path, headers: true).group_by { |r| [r['D'].to_i, r['kernel']] }
    rows = by.sort.map do |(d, kernel), rs|
      s = rs.find { |r| r['points'] == 'static' }
      v = rs.find { |r| r['points'] == 'vector' }
      ns = ->(r) { r ? r['ns_per_call'].to_f : Float::NAN }
      [d, kernel, format('%.1f', ns[s]), format('%.1f', ns[v]), format('%.2f', ns[v] / ns[s]),
       s ? format('%.2f', s['compile_s'].to_f) : '–']
    end
    ['## Static against vector points (docs/src/index.md, example_higher/README.md)', '',
     *md_table(['D', 'kernel', 'static ns', 'vector ns', 'vector / static', 'static compile s'], rows)]
  end
end

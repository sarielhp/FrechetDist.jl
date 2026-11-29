#!/usr/bin/env ruby
# frozen_string_literal: true

# Runs every example and script of examples/ and example_higher/ on small inputs, on a
# virtual X display (the harness runs itself under xvfb-run), so that no window opens
# on the desktop. Each case runs in a scratch directory holding copies of its small
# inputs. It passes when it exits with status 0, prints no ERROR, and writes nothing
# in the repository outside output/ and example_higher/output/. The files a case adds
# there are removed afterwards (--keep keeps them), and the result files it rewrites
# are restored.
#
#   ruby examples/run_all.rb [--long] [--keep] [--display] [--list] [NAME ...]
#
# NAME selects the cases whose names contain it. --long adds the slow cases (every
# characters query, the comparison with the C++ code). A case whose inputs are missing
# is skipped: data/ comes from examples/benchmarks/reproduce.rb setup, example_higher/data/
# from the download scripts there, raw/frechet from examples/benchmarks/cpp_compare.
# The scripts that download data are not run.

require 'English'
require 'fileutils'
require 'find'
require 'open3'
require 'optparse'
require 'rbconfig'
require_relative '../tools/tmp_space'

ROOT = File.expand_path('..', __dir__)
ProjectTmp.project = 'FrechetDist'
OUTPUT_DIRS = %w[output example_higher/output].freeze
# Not searched for stray writes: version control, archives, the C++ code and its data.
UNWATCHED = %w[.git archive raw].freeze
TIMEOUT = '3600'
# The virtual display only: without WAYLAND_DISPLAY, Qt and GTK use X11 (the xvfb display),
# and GR draws without a window.
HEADLESS = { 'WAYLAND_DISPLAY' => nil, 'QT_QPA_PLATFORM' => 'xcb', 'GDK_BACKEND' => 'x11', 'GKSwstype' => '100',
             'JULIA_NUM_THREADS' => '1' }.freeze
# The characters curves and queries of Bringmann, Künnemann and Nusser (examples/benchmarks/reproduce.rb setup).
CHARS = 'raw/frechet/test_data/benchmark/characters/data'
QUERY_FILE = 'raw/frechet/test_data/decider_benchmark_queries/characters_query_decider_10_-1_plus.txt'
KTH_TEST = 'example_higher/output/kth_feature_diff_methods_mean-dtw-dfrechet-frechet_h_set_kth_40x30_split_test.csv'

Case = Struct.new(:name, :cmd, :needs, :writes, :long, :env, keyword_init: true)

def repo(path) = File.join(ROOT, path)

def julia_example(script, *args)
  ['julia', '-t', '1', "--project=#{repo('examples')}", repo("examples/#{script}"), *args]
end

def julia_higher(script, *args) = ['julia', '-t', '1', repo("example_higher/#{script}"), *args]

def demo_cases
  ab = %w[in/a.txt in/b.txt]
  chars = ["#{CHARS}/1000.txt"]
  [['minimal_example', []], ['animate', []], ['approx', ab], ['compare_two_curves', ab], ['morphing', ab],
   ['profile', ab], ['show_polygon', ab], ['show_polygon_hierarchy', ['in/a.txt']],
   ['simplify_hausdorff', ['in/a.txt']], ['search_in_dir', ['in/pl/']]].map do |name, args|
    Case.new(name: "demos/#{name}", cmd: julia_example("demos/#{name}.jl", *args), needs: chars)
  end
end

def example_cases
  demo_cases + [
    Case.new(name: 'webpage/generate_examples', cmd: julia_example('webpage/generate_examples.jl'),
             needs: ['data/characters']),
    Case.new(name: 'benchmarks/direct_test', cmd: julia_example('benchmarks/direct_test.jl', 'in/a.txt', 'in/b.txt'),
             needs: [CHARS]),
    Case.new(name: 'benchmarks/csv2latex', cmd: julia_example('benchmarks/csv2latex.jl', 'in/table.csv', 'table.tex')),
    Case.new(name: 'benchmarks/exact_checks', cmd: julia_example('benchmarks/exact_checks.jl', '300', '150', '300')),
    Case.new(name: 'benchmarks/run_queries_test',
             cmd: julia_example('benchmarks/run_queries_test.jl', 'sfile', "#{repo(CHARS)}/", 'in/queries.txt'),
             needs: [QUERY_FILE]),
    Case.new(name: 'datasets/csv2plt', cmd: julia_example('datasets/csv2plt.jl', 'in/xy.csv')),
    Case.new(name: 'datasets/flight_csv2plt', cmd: julia_example('datasets/flight_csv2plt.jl', 'flight_', 'in/latlon.csv'))
  ]
end

def long_cases
  ruby = RbConfig.ruby
  cpp = { 'PROGRAMS' => 'cpp,fd', 'FD_MODE' => 'exact', 'TAG' => '_run_all' }
  [Case.new(name: 'benchmarks/run_test_queries', cmd: [ruby, repo('examples/benchmarks/run_test_queries.rb'), 'characters'],
            needs: [QUERY_FILE], long: true),
   Case.new(name: 'benchmarks/cpp_compare', long: true, env: cpp,
            cmd: [ruby, repo('examples/benchmarks/cpp_compare/run.rb'), '1', 'characters'],
            needs: ['raw/frechet/build_bench/decider_bench']),
   Case.new(name: 'benchmarks/cpp_compare_summary', long: true,
            cmd: [ruby, repo('examples/benchmarks/cpp_compare/summarize.rb'), '_run_all'],
            needs: ['output/cpp_compare/characters_cpp.log'])]
end

def higher_cases
  pems = 'example_higher/data/curves/pems'
  [Case.new(name: 'higher/hilbert_accuracy', cmd: julia_higher('hilbert_accuracy.jl')),
   Case.new(name: 'higher/curves', cmd: julia_higher('curves.jl', 'pems', '1', '3'), needs: [pems]),
   Case.new(name: 'higher/exact_curves', cmd: julia_higher('exact_curves.jl', 'pems', '1', '3'), needs: [pems]),
   Case.new(name: 'higher/check_frechet', cmd: julia_higher('check_frechet.jl', 'pems', '1', '14'),
            needs: [pems, 'example_higher/output/pems_1-14_fred.csv']),
   Case.new(name: 'higher/compare_two', cmd: julia_higher('compare_two.jl'), needs: ['example_higher/data/35_01.amc']),
   Case.new(name: 'higher/distance_matrix', cmd: julia_higher('distance_matrix.jl', '20'),
            needs: ['example_higher/data/35_01.amc'], writes: ['example_higher/output/distances.csv']),
   Case.new(name: 'higher/hydraulic', cmd: julia_higher('hydraulic.jl', '50', '500'),
            needs: ['example_higher/data/hydraulic'], writes: ['example_higher/output/hydraulic_julia_50x500.csv']),
   Case.new(name: 'higher/point_types', cmd: julia_higher('point_types.jl', '2,3'),
            writes: ['example_higher/output/point_types.csv']),
   Case.new(name: 'higher/hilbert_timing', cmd: julia_higher('hilbert_timing.jl', 'kth_40x30', '3'),
            needs: ['example_higher/data/curves/kth_40x30']),
   Case.new(name: 'higher/kth_classify',
            cmd: julia_higher('kth_classify.jl', 'every=100', 'methods=mean,frechet_h', 'feature=diff'),
            needs: ['example_higher/data/curves/kth_40x30']),
   Case.new(name: 'higher/mcnemar', cmd: [RbConfig.ruby, repo('example_higher/mcnemar.rb'),
                                          "#{repo(KTH_TEST)}:mean", "#{repo(KTH_TEST)}:frechet_h"], needs: [KTH_TEST])]
end

def all_cases = example_cases + higher_cases + long_cases

NOT_RUN = {
  'examples/benchmarks/reproduce.rb (and frog/, datasets/movebank_splice.jl, which it runs)' =>
    'downloads gigabytes and runs for about an hour; reproduce.rb --quick checks it (docs/src/reproduce.md)',
  'examples/webpage/deploy_gallery.rb' => 'publishes the gallery on GitHub Pages',
  'examples/benchmarks/paper/ (ablation.jl, per_query.rb and the scripts they run)' =>
    'experiments for a paper: minutes each, on the decider data of reproduce.rb',
  'example_higher/download.rb, download_hydraulic.rb, prepare_*.rb' => 'download data',
  'example_higher/fred_curves.py, fred_hydraulic.py' => 'need the Fred Python package'
}.freeze

# Small inputs, copied or written into the scratch directory.
def prepare_inputs(work)
  inputs = File.join(work, 'in')
  FileUtils.mkdir_p(File.join(inputs, 'pl'))
  { 'a' => '1000', 'b' => '1001' }.each do |name, id|
    source = repo("#{CHARS}/#{id}.txt")
    next unless File.exist?(source)

    FileUtils.cp(source, File.join(inputs, "#{name}.txt"))
    FileUtils.cp(source, File.join(inputs, 'pl', "#{name}.plt"))
  end
  File.write(File.join(inputs, 'xy.csv'), "x,y\n0,0\n1,2\n3,1\n4,4\n")
  File.write(File.join(inputs, 'latlon.csv'), "latitude,longitude\n40.1,-88.2\n40.2,-88.3\n40.3,-88.1\n")
  File.write(File.join(inputs, 'table.csv'), "Input,Exact\n1,0.5\n2,0.25\n")
  File.write(File.join(inputs, 'queries.txt'), "#{repo(QUERY_FILE)}\n")
  # generate_examples skips the examples whose directory exists: build example 02 only.
  (1..41).each { |k| FileUtils.mkdir_p(File.join(work, 'output/gallery', format('%02d', k))) unless k == 2 }
end

def output_files
  OUTPUT_DIRS.flat_map { |dir| Dir.glob(File.join(repo(dir), '**', '*')).select { |f| File.file?(f) } }
             .to_h { |f| [f, File.mtime(f)] }
end

# Files of the repository changed since `since`, outside the output directories.
def stray_writes(since)
  skip = (UNWATCHED + OUTPUT_DIRS).map { |dir| repo(dir) }
  found = []
  Find.find(ROOT) do |path|
    Find.prune if skip.include?(path)
    found << path if File.file?(path) && !path.end_with?('Manifest.toml') && File.mtime(path) > since
  end
  found
end

def backup(files, dir)
  files.select { |f| File.exist?(repo(f)) }.each do |f|
    FileUtils.mkdir_p(File.dirname(File.join(dir, f)))
    FileUtils.cp(repo(f), File.join(dir, f), preserve: true)
  end
end

def restore(files, dir)
  files.each do |f|
    saved = File.join(dir, f)
    File.exist?(saved) ? FileUtils.cp(saved, repo(f), preserve: true) : FileUtils.rm_f(repo(f))
  end
end

# Removes the output files the case added; returns the existing ones it changed.
def clean_outputs(before, writes, keep:)
  after = output_files
  added = after.keys - before.keys
  FileUtils.rm_f(added) unless keep
  changed = before.select { |f, mtime| after[f] && after[f] != mtime }.keys
  changed - writes.map { |f| repo(f) }
end

def problems(status, log, strays, changed)
  found = []
  found << "exit status #{status.exitstatus.inspect}" unless status.success?
  found << 'printed ERROR' if log.match?(/^\s*ERROR|ERROR:/)
  found << "wrote #{strays.map { |f| f.delete_prefix("#{ROOT}/") }.join(', ')}" unless strays.empty?
  found << "rewrote #{changed.map { |f| f.delete_prefix("#{ROOT}/") }.join(', ')}" unless changed.empty?
  found
end

def run_case(kase, work, keep:, env:)
  writes = kase.writes || []
  saved = File.join(work, 'saved', kase.name)
  backup(writes, saved)
  before = output_files
  start = Time.now
  sleep 1 # file times have a resolution of a second on some file systems
  log, status = Open3.capture2e(env.merge(kase.env || {}),
                                'timeout', TIMEOUT, *kase.cmd, chdir: work)
  strays = stray_writes(start)
  changed = clean_outputs(before, writes, keep: keep)
  restore(writes, saved)
  File.write(File.join(work, 'logs', "#{kase.name.tr('/', '_')}.txt"), log)
  [problems(status, log, strays, changed), Time.now - start]
end

def missing(kase) = (kase.needs || []).reject { |path| File.exist?(repo(path)) }

def report(name, verdict, seconds, note)
  time = seconds ? format('%.0f s', seconds) : ''
  puts format('%<name>-34s %<verdict>-5s %<time>7s  %<note>s', name: name, verdict: verdict, time: time, note: note)
end

def run_cases(cases, work, keep:, env:)
  cases.count do |kase|
    gone = missing(kase)
    next report(kase.name, 'skip', nil, "missing #{gone.join(', ')}") && false unless gone.empty?

    found, seconds = run_case(kase, work, keep: keep, env: env)
    report(kase.name, found.empty? ? 'ok' : 'FAIL', seconds, found.join('; '))
    !found.empty?
  end
end

HELP = <<~TEXT
  Usage: ruby examples/run_all.rb [options] [NAME ...]

  Runs the examples and scripts of examples/ and example_higher/ on small inputs, each
  in a scratch directory, and reports the ones that fail: a non-zero exit status, an
  ERROR in the output, or a file written in the repository outside output/ and
  example_higher/output/. The files the runs add there are removed afterwards, and the
  result files they rewrite are restored. NAME selects the cases whose names contain
  it (see --list). Logs go to a scratch directory, printed at the start.

  By default the cases run on a virtual X display (xvfb-run), without WAYLAND_DISPLAY
  and with GR in its headless mode, so that no window opens on the desktop; --display
  runs them on the current display instead (windows may open).

TEXT

options = { long: false, keep: false, list: false, display: false }
OptionParser.new do |o|
  o.banner = HELP
  o.on('--long', 'Also run the slow cases (every characters query, the C++ comparison).') { options[:long] = true }
  o.on('--keep', 'Keep the files the cases write to the output directories.') { options[:keep] = true }
  o.on('--display', 'Run on the current display, not a virtual one.') { options[:display] = true }
  o.on('--list', 'List the cases and the scripts that are not run; run nothing.') { options[:list] = true }
  o.on('-h', '--help', 'Show this help; run nothing.') do
    puts o
    exit
  end
end.parse!

cases = all_cases.select { |c| (options[:long] || !c.long) && (ARGV.empty? || ARGV.any? { |n| c.name.include?(n) }) }
if options[:list]
  cases.each { |c| puts "#{c.name}: #{c.cmd.map { |a| a.delete_prefix("#{ROOT}/") }.join(' ')}" }
  NOT_RUN.each { |script, why| puts "not run: #{script} (#{why})" }
  exit
end
if !options[:display] && !ENV['FD_RUN_ALL_XVFB']
  abort 'xvfb-run is required (package xvfb); or run with --display.' unless system('which xvfb-run', out: File::NULL)
  exec(HEADLESS.merge('FD_RUN_ALL_XVFB' => '1'), 'xvfb-run', '-a', RbConfig.ruby, __FILE__, *ARGV,
       *(options[:long] ? ['--long'] : []), *(options[:keep] ? ['--keep'] : []))
end
abort 'WAYLAND_DISPLAY is set: windows would open on the desktop.' if !options[:display] && ENV['WAYLAND_DISPLAY']

work = ProjectTmp.mktmpdir('run_all')
FileUtils.mkdir_p(File.join(work, 'logs'))
prepare_inputs(work)
puts "Display #{ENV.fetch('DISPLAY', '?')} (#{options[:display] ? 'current' : 'virtual'}); logs in #{work}/logs"
env = options[:display] ? { 'JULIA_NUM_THREADS' => '1' } : HEADLESS
failures = run_cases(cases, work, keep: options[:keep], env: env)
NOT_RUN.each { |script, why| report(script, 'skip', nil, why) }
puts failures.zero? ? 'All cases passed.' : "#{failures} case(s) failed."
exit(failures.zero? ? 0 : 1)

#!/usr/bin/env ruby
# frozen_string_literal: true

# The decider comparison of results/: the decider of Bringmann, Künnemann and Nusser (BKN)
# against the C++ port of frechet_c_decide_exact, in one program (fd_bench, built by
# build.rb), and FrechetDist in Julia (pass.jl). Every timing is a whole pass over the
# query files, 30 runs, the minimum per file, summed; rounds alternate which code runs
# first, and each round waits for a load average below 1 (WAIT_IDLE=0 skips the wait).
# PIN=<cpu> runs every timed program on that CPU (taskset), e.g. a performance core.
#
#   ruby examples/benchmarks/cpp_compare/fd_cpp/bench.rb <step> [args]
#
#   answers                every answer: the sample against BKN's, Porto, Mopsi and
#                          Conradi queries against the known ones (truth.txt)
#   sample <rounds>        the 4,000-query sample per set (every 10th file of sample40.txt)
#   porto <rounds>         Porto taxi trips, -O3 and -O2
#   mopsi <rounds>         Mopsi routes, -O3 and -O2
#   conradi <rounds>       the queries of the benchmark of Conradi, van der Hoog and Rotenberg
#   their <set>            BKN's own protocol (deciderComparisonExp) on porto or mopsi, 2 rounds
#   delta <set> <rounds>   porto or mopsi by delta = 2^-e
#   julia <set> <rounds>   FrechetDist in Julia: sample, porto, mopsi or conradi (answers checked)
#
# Data (see README.md): raw/frechet (BKN's data), raw/frog/bench_data (made by
# examples/benchmarks/frog/prep.rb), and in FD_DATA (default output/cpp_compare/fd_data) the
# curves of queries/convert.rb in porto/ and mopsi/ and the queries of queries/make_queries.rb
# in porto_q/, mopsi_q/ and conradi_q/. The binaries are in BIN (default
# output/cpp_compare/fd_cpp).

require 'open3'

ROOT = File.expand_path('../../../..', __dir__)
BIN = ENV.fetch('BIN', File.join(ROOT, 'output/cpp_compare/fd_cpp'))
DATA = ENV.fetch('FD_DATA', File.join(ROOT, 'output/cpp_compare/fd_data'))
BENCH = File.join(ROOT, 'raw/frechet/test_data/benchmark')
QUERIES = File.join(ROOT, 'raw/frechet/test_data/decider_benchmark_queries')
SAMPLE = File.join(ROOT, 'examples/benchmarks/cpp_compare/sample40.txt')
SAMPLE_SETS = %w[sigspatial characters geolife].freeze
CONRADI_SETS = %w[geolife pigeons athens ov chicago drifter unid berlin].freeze
CURVES = {
  'sigspatial' => "#{BENCH}/sigspatial/", 'characters' => "#{BENCH}/characters/data/",
  'geolife' => "#{BENCH}/Geolife Trajectories 1.3/data/", 'porto' => "#{DATA}/porto/",
  'mopsi' => "#{DATA}/mopsi/", 'conradi' => "#{ROOT}/raw/frog/bench_data/"
}.freeze
ENV['OMP_NUM_THREADS'] = '1'

def run(*cmd)
  cmd = ['taskset', '-c', ENV['PIN'], *cmd] if ENV['PIN']
  out = IO.popen(cmd, chdir: ROOT, err: %i[child out], &:read)
  out.lines.last.to_s.chomp
end

def wait_idle
  return if ENV['WAIT_IDLE'] == '0'

  sleep 20 until File.read('/proc/loadavg').to_f < 1.0
end

def order(round) = round.odd? ? %w[bkn fd] : %w[fd bkn]

def sample_files(set)
  File.readlines(SAMPLE, chomp: true).grep(/\A#{set}_/).each_slice(10).map { |s| File.join(QUERIES, s.first) }
end

def query_dir(set) = File.join(DATA, "#{set}_q")

# The query files of porto or mopsi, by k, then e.
def set_files(set, exponent = '*')
  Dir[File.join(query_dir(set), "#{set}_query_decider_*_-#{exponent}_mixed.txt")]
    .sort_by { |f| File.basename(f).split('_').values_at(3, 4).map(&:to_i) }
end

def conradi_files(set) = Dir[File.join(query_dir('conradi'), "#{set}_query_decider_*_mixed.txt")]

# The timed sets of a step argument (sample, porto, mopsi, conradi):
# [name, curve directory, query files, truth.txt or -].
def jobs(set)
  case set
  when 'sample' then SAMPLE_SETS.map { |s| [s, CURVES.fetch(s), sample_files(s), '-'] }
  when 'conradi'
    truth = File.join(query_dir('conradi'), 'truth.txt')
    CONRADI_SETS.map { |s| [s, CURVES['conradi'], conradi_files(s), truth] }
  else [[set, CURVES.fetch(set), set_files(set), File.join(query_dir(set), 'truth.txt')]]
  end
end

def fd_pass(opt, who, dir, files) = run(File.join(BIN, "fd_bench_#{opt}"), 'pass', who, dir, '30', *files)

def rounds(count, jobs)
  1.upto(Integer(count)) do |r|
    wait_idle
    jobs.each do |name, dir, files, _|
      %w[o3 o2].product(order(r)).each { |opt, who| puts "#{r} #{name} #{opt} #{who} #{fd_pass(opt, who, dir, files)}" }
    end
  end
end

def sample(count) = rounds(count, jobs('sample'))
def porto(count) = rounds(count, jobs('porto'))
def mopsi(count) = rounds(count, jobs('mopsi'))
def conradi(count) = rounds(count, jobs('conradi'))

def their(set)
  1.upto(2) do |r|
    order(r).each do |who|
      wait_idle
      out = run('timeout', '590', File.join(BIN, 'fd_bench_o3'), 'their', who, CURVES.fetch(set), *set_files(set))
      puts "their #{r} #{set} #{who} #{out}"
    end
  end
end

def delta(set, count)
  1.upto(Integer(count)) do |r|
    wait_idle
    [10, 14, 18, 22].product(order(r)).each do |e, who|
      puts "delta #{r} #{set} #{e} #{who} #{fd_pass('o3', who, CURVES.fetch(set), set_files(set, e))}"
    end
  end
end

# FrechetDist in Julia on the timed sets of sample, porto, mopsi or conradi.
def julia(set, count)
  1.upto(Integer(count)) do |r|
    wait_idle
    jobs(set).each do |name, dir, files, truth|
      out = run('timeout', '590', 'julia', '--project=.', '-t', '1', File.join(__dir__, 'pass.jl'), dir, truth, *files)
      puts "julia #{r} #{name} #{out}"
    end
  end
end

# Every answer of the port: the sample against BKN's (fd_bench compares them), the others
# against truth.txt ("<file> <bits>" lines).
def answers
  %w[sample porto mopsi conradi].flat_map { |s| jobs(s) }.each do |name, dir, files, truth|
    got, msg, = Open3.capture3(File.join(BIN, 'fd_bench_o3'), 'answers', dir, *files, chdir: ROOT)
    next puts "#{name}: #{msg.lines.last.to_s.chomp}" if truth == '-'

    known = File.readlines(truth).to_h(&:split)
    pairs = got.lines.map(&:split).flat_map { |f, bits| bits.chars.zip(known.fetch(f).chars) }
    puts "#{name}: #{pairs.count { |a, b| a != b }} of #{pairs.size} answers differ from the known ones"
  end
end

STEPS = %w[answers sample porto mopsi conradi their delta julia].freeze
step = ARGV.shift
abort File.read(__FILE__)[/^#   ruby.*?\n\n/m] unless STEPS.include?(step)
send(step, *ARGV)

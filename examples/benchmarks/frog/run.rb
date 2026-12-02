#!/usr/bin/env ruby
# frozen_string_literal: true

# Runs one program on the pairs of the frog benchmark (raw/frog/bench_data, made by
# prep.rb), one set after another, on one thread. Writes <out>/<set>.<program>.txt, one
# line per pair: "fileA fileB distance ... ms" (the time is the last column; the frog
# programs print the exact rational d^2 too, and "fileA fileB TIMEOUT" after 60 s).
#
#   ruby examples/benchmarks/frog/run.rb <program> <out_dir> [pairs per set] [set ...]
#
# Programs (built by examples/benchmarks/reproduce.rb setup into raw/build/):
#   bisect    frechet_c_compute_bisect, atol 1e-10 (BKN's stopping rule); min of 3 runs
#   bisect14  frechet_c_compute_bisect, rtol 1e-14; min of 3 runs
#   bkn       BKN's FrechetLight::calcDistance (max - min < 1e-10); min of 3 runs
#   bkn14     the same, stopping when max - min < 1e-14 min; min of 3 runs
#   cgal      CGAL's bounded_error_Frechet_distance, error 1e-10; min of 3 runs
#   exact     frechet_c_compute_exact; 1 run (after an untimed one)
#   tables    frechet_c_compute_exact with method = :tables; 1 run
#   sweep     the exact code of Conradi et al., sweep line; 1 run, 60 s timeout per pair
#   dijkstra  the same, Dijkstra search; 1 run, 60 s timeout per pair
require 'fileutils'
require 'open3'

ROOT = File.expand_path('../../..', __dir__)
DATA = File.join(ROOT, 'raw/frog/bench_data')
BUILD = File.join(ROOT, 'raw/build')
SETS = %w[geolife pigeons athens ov chicago drifter unid berlin].freeze
# Integer scale of the frog code per set: exact for pigeons, athens, ov, drifter, unid.
SCALE = { 'geolife' => 100_000, 'pigeons' => 1_000_000, 'athens' => 100_000, 'ov' => 100_000,
          'chicago' => 100_000, 'drifter' => 1_000_000, 'unid' => 10_000_000, 'berlin' => 100_000 }.freeze
TIMEOUT = '60'
ENV_1T = { 'JULIA_NUM_THREADS' => '1', 'OMP_NUM_THREADS' => '1' }.freeze

def julia(script, *args)
  ['julia', '-t', '1', "--project=#{ROOT}", File.join(__dir__, script), *args]
end

PROGRAMS = {
  'bisect' => ->(_) { julia('fd_bisect.jl', '3') },
  'bisect14' => ->(_) { julia('fd_bisect.jl', '3', '0', '1e-14') },
  'bkn' => ->(_) { [File.join(BUILD, 'bkn_dist'), '3'] },
  'bkn14' => ->(_) { [File.join(BUILD, 'bkn_dist_rtol14'), '3'] },
  'cgal' => ->(_) { [File.join(BUILD, 'cgal_dist'), '1e-10', '3'] },
  'exact' => ->(_) { julia('fd_exact.jl', '1', 'auto') },
  'tables' => ->(_) { julia('fd_exact.jl', '1', 'tables') },
  'sweep' => ->(set) { ['timeout', TIMEOUT, File.join(BUILD, 'frog_driver'), 'sweep', SCALE[set].to_s, '1'] },
  'dijkstra' => ->(set) { ['timeout', TIMEOUT, File.join(BUILD, 'frog_driver'), 'dijkstra', SCALE[set].to_s, '1'] }
}.freeze

# The frog programs run once per pair, so that a timeout loses one pair only. A run that
# fails otherwise (a crash, the out-of-memory killer) gives "fileA fileB FAILED <status>".
def run_per_pair(cmd, pairs, io)
  pairs.each do |pair|
    out, status = Open3.capture2(ENV_1T, *cmd, stdin_data: "#{pair}\n")
    io.write(per_pair_line(out, status, pair))
    io.flush
  end
end

# The output of one run: its own, or the TIMEOUT line (exit 124, from timeout) or FAILED.
def per_pair_line(out, status, pair)
  return out if status.success?
  return "#{pair} TIMEOUT\n" if status.exitstatus == 124

  "#{pair} FAILED #{status.exitstatus || status.termsig}\n"
end

def run_set(prog, set, out, count)
  pairs = File.readlines(File.join(DATA, "#{set}.pairs"), chomp: true)
  pairs = pairs.first(count) if count
  cmd = PROGRAMS.fetch(prog).call(set)
  path = File.join(out, "#{set}.#{prog}.txt")
  File.open("#{path}.part", 'w') do |io|
    next run_per_pair(cmd, pairs, io) if %w[sweep dijkstra].include?(prog)

    result, status = Open3.capture2(ENV_1T, *cmd, stdin_data: pairs.join("\n") << "\n")
    abort "#{set}: #{prog} failed" unless status.success?
    io.write(result)
  end
  File.rename("#{path}.part", path)
  warn "#{set}: #{prog} done (#{pairs.size} pairs)"
end

prog = ARGV.fetch(0) { abort 'usage: run.rb <program> <out_dir> [pairs per set] [set ...]' }
abort "unknown program #{prog}; one of #{PROGRAMS.keys.join(', ')}" unless PROGRAMS.key?(prog)
out = FileUtils.mkdir_p(ARGV.fetch(1)).first
count = ARGV[2] && ARGV[2] != 'all' ? Integer(ARGV[2]) : nil
sets = ARGV.drop(3)
(sets.empty? ? SETS : sets).each { |set| run_set(prog, set, out, count) }

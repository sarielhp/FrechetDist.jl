#!/usr/bin/env ruby
# frozen_string_literal: true

# Runs the decider queries of Bringmann, Künnemann and Nusser on one dataset with
# examples/benchmarks/run_queries_test.jl, on their curves and query files (raw/frechet;
# made by ruby examples/benchmarks/reproduce.rb setup decider):
#
#   ruby examples/benchmarks/run_test_queries.rb characters|geolife|sigspatial [--threads]
#
# One thread by default; --threads runs the queries on all threads. The list of query
# files and the results (tests.txt, tests_times.txt, errors_log.txt) go to
# output/queries/.

require 'fileutils'

SETS = %w[characters geolife sigspatial].freeze
ROOT = File.expand_path('../..', __dir__)
OUT = File.join(ROOT, 'output', 'queries')
BKN = File.join(ROOT, 'raw/frechet')
CURVES = { 'characters' => 'characters/data/', 'geolife' => 'Geolife Trajectories 1.3/data/',
           'sigspatial' => 'sigspatial/' }.freeze

set = ARGV.first
abort "usage: run_test_queries.rb #{SETS.join('|')} [--threads]" unless SETS.include?(set)
threads = ARGV.include?('--threads')

FileUtils.mkdir_p(OUT)
list = File.join(OUT, "#{set}_query_files.txt")
queries = Dir.glob(File.join(BKN, 'test_data/decider_benchmark_queries', "#{set}_query_*.txt"))
abort "No query files in #{BKN}: run ruby examples/benchmarks/reproduce.rb setup decider first." if queries.empty?
File.write(list, queries.sort.map { |path| "#{path}\n" }.join)

command = ['julia', "--project=#{File.join(ROOT, 'examples')}", File.join(__dir__, 'run_queries_test.jl'),
           threads ? 'file' : 'sfile', File.join(BKN, 'test_data/benchmark', CURVES[set]), list]
start = Process.clock_gettime(Process::CLOCK_MONOTONIC)
ok = system({ 'JULIA_NUM_THREADS' => threads ? 'auto' : '1' }, *command, chdir: ROOT)
puts format('Running time: %<seconds>.1f s', seconds: Process.clock_gettime(Process::CLOCK_MONOTONIC) - start)
exit(ok ? 0 : 1)

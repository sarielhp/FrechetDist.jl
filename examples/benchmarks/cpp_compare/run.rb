#!/usr/bin/env ruby
# frozen_string_literal: true

# Runs the decider benchmark of Bringmann, Künnemann and Nusser on their C++ code and on
# FrechetDist, one program at a time on one thread. See README.md for the setup.
#
#   ruby examples/benchmarks/cpp_compare/run.rb [runs] [dataset...]
#
# Outputs go to OUT: <dataset>_<program><TAG>.log (one line per query file) and
# <dataset>_<program><TAG>_answers.txt (one line per query). Environment:
# FD_MODE is the mode of fd_bench.jl (default pid), TAG a suffix for the output names
# (default none), PROGRAMS the programs to run (default cpp,fd), OUT the output directory
# (default output/cpp_compare), SAMPLE a file listing the query files to run (one name
# per line, as sample40.txt; default all).

require 'fileutils'

ROOT = File.expand_path('../../..', __dir__)
CPP = File.join(ROOT, 'raw/frechet')
BENCH = File.join(CPP, 'test_data/benchmark')
QUERIES = File.join(CPP, 'test_data/decider_benchmark_queries')
OUT = File.expand_path(ENV.fetch('OUT', File.join(ROOT, 'output/cpp_compare')))
CURVES = {
  'sigspatial' => File.join(BENCH, 'sigspatial/'),
  'characters' => File.join(BENCH, 'characters/data/'),
  'geolife' => File.join(BENCH, 'Geolife Trajectories 1.3/data/')
}.freeze

runs = ARGV.first || '3'
sets = ARGV.drop(1)
sets = CURVES.keys if sets.empty?
tag = ENV.fetch('TAG', '')
fd_mode = ENV.fetch('FD_MODE', 'pid')
programs = ENV.fetch('PROGRAMS', 'cpp,fd').split(',')
FileUtils.mkdir_p(OUT)
env = { 'JULIA_NUM_THREADS' => '1', 'OMP_NUM_THREADS' => '1' }

sets.each do |set|
  files = Dir.glob(File.join(QUERIES, "#{set}_query_decider_*.txt"))
  files &= File.readlines(ENV['SAMPLE'], chomp: true).map { |f| File.join(QUERIES, f) } if ENV['SAMPLE']
  answers = ->(prog) { File.join(OUT, "#{set}_#{prog}#{tag}_answers.txt") }
  cmds = {
    'cpp' => [File.join(CPP, 'build_bench/decider_bench'), CURVES[set], answers['cpp'], runs, *files],
    'fd' => ['julia', "--project=#{ROOT}", File.join(__dir__, 'fd_bench.jl'), fd_mode, CURVES[set],
             answers['fd'], runs, *files]
  }
  cmds.slice(*programs).each do |prog, cmd|
    warn "#{set}: #{prog} #{fd_mode if prog == 'fd'} (#{files.size} query files)"
    log = File.join(OUT, "#{set}_#{prog}#{tag}.log")
    system(env, *cmd, out: log) or abort "#{set}: #{prog} failed"
  end
end

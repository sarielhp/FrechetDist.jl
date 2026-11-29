#!/usr/bin/env ruby
# frozen_string_literal: true

# Operation counts of the C++ decider of Bringmann, Künnemann and Nusser and of
# frechet_c_decide_exact on the same queries (every stride-th file of the sample of
# examples/benchmarks/cpp_compare): free intervals, distances between points (other than
# those inside the free intervals and those of the prefix lengths, which the C++ code
# computes when it reads a curve), and boxes of the free-space search. Machine- and
# language-independent, unlike the times.
#
# C++: bkn_profile.cpp built with inlining off (counting only, never timed) and run under
# valgrind's callgrind, collecting inside its per-query decisions only; the calls of
# Point::dist_sqr, IntersectionAlgorithm::intersection_interval and
# FrechetLight::getReachableIntervals, divided by the number of passes the collection
# covers: the calls of getReachableIntervals over the boxes of one pass (bkn_profile
# writes them per query). FrechetDist: the counters of per_query.jl.
#
# Usage: ruby examples/benchmarks/paper/count_ops.rb <out_dir> [stride] [dataset...]
require 'csv'
require 'fileutils'

ROOT = File.expand_path('../../..', __dir__)
CPP = File.join(ROOT, 'raw/frechet')
BENCH = File.join(CPP, 'test_data/benchmark')
QUERIES = File.join(CPP, 'test_data/decider_benchmark_queries')
SAMPLE = File.join(ROOT, 'examples/benchmarks/cpp_compare/sample40.txt')
CURVES = {
  'sigspatial' => File.join(BENCH, 'sigspatial/'),
  'characters' => File.join(BENCH, 'characters/data/'),
  'geolife' => File.join(BENCH, 'Geolife Trajectories 1.3/data/')
}.freeze
BIN = File.join(CPP, 'build_bench/bkn_profile_count')
SOURCES = %w[frechet_light frechet_naive geometry_basics filter orth_range_search parser query
             times curve].map { |s| "src/#{s}.cpp" }.freeze

def build
  src = File.join(__dir__, 'bkn_profile.cpp')
  return if File.exist?(BIN) && File.mtime(BIN) > File.mtime(src)

  system('g++', '-O2', '-g', '-fno-inline', '-DNDEBUG', '-std=c++11', '-DNVERBOSE', '-fopenmp', '-DWITH_OPENMP',
         '-Isrc', '-o', BIN, src, *SOURCES, chdir: CPP) or abort 'build failed'
end

def files(set, stride)
  File.readlines(SAMPLE, chomp: true).select { |f| f.start_with?("#{set}_") }.each_slice(stride).map(&:first)
end

# Calls by (caller, callee) in a callgrind output file (name-compressed format).
def call_pairs(path)
  names = {}
  pairs = Hash.new(0)
  fn = cfn = nil
  File.foreach(path) do |l|
    if (m = l.match(/^(c?)fn=\((\d+)\)(?: (.*))?$/))
      names[m[2]] = m[3].strip if m[3]
      m[1] == 'c' ? (cfn = names[m[2]]) : (fn = names[m[2]])
    elsif (m = l.match(/^calls=(\d+)/)) && cfn
      pairs[[fn, cfn]] += m[1].to_i
    end
  end
  pairs
end

def calls_to(pairs, callee, except_from = nil)
  pairs.sum { |(from, to), n| to.include?(callee) && !(except_from && from.include?(except_from)) ? n : 0 }
end

def cpp_counts(set, stride, out)
  cg = File.join(out, "#{set}_callgrind.out")
  system('valgrind', '--tool=callgrind', '--toggle-collect=decide*', "--callgrind-out-file=#{cg}", BIN,
         CURVES[set], File.join(out, "#{set}_count.csv"), '1', *files(set, stride).map { |f| File.join(QUERIES, f) },
         out: File::NULL, err: File::NULL) or abort "#{set}: callgrind failed"
  pairs = call_pairs(cg)
  counts = { intervals: calls_to(pairs, 'intersection_interval'),
             distances: calls_to(pairs, 'Point::dist_sqr', 'smallDistanceAt'),
             boxes: calls_to(pairs, 'getReachableIntervals') }
  passes = passes(counts[:boxes], File.join(out, "#{set}_count.csv"))
  counts.transform_values { |v| v / passes }
end

# The passes over the queries that callgrind collected: its calls of getReachableIntervals
# over the boxes of one pass.
def passes(calls, csv)
  one = CSV.read(csv, headers: true).sum { |r| r['boxes'].to_i }
  ratio = Float(calls) / one
  abort "#{csv}: #{calls} boxes collected, #{one} per pass" unless one.positive? && (ratio - ratio.round).abs < 1e-9
  ratio.round
end

def fd_counts(set, out)
  rows = CSV.read(File.join(out, "#{set}_fd.csv"), headers: true)
  { intervals: rows.sum { |r| r['free_intervals'].to_i }, distances: rows.sum { |r| r['distances'].to_i },
    boxes: rows.sum { |r| r['boxes'].to_i }, queries: rows.size }
end

abort 'usage: count_ops.rb <out_dir> [stride] [dataset...]' if ARGV.empty?
out = File.expand_path(ARGV[0])
stride = (ARGV[1] || '10').to_i
sets = ARGV.drop(2)
sets = CURVES.keys if sets.empty?
FileUtils.mkdir_p(out)
build
cpp = sets.to_h { |s| [s, cpp_counts(s, stride, out)] }
system({ 'JULIA_NUM_THREADS' => '1' }, 'julia', "--project=#{ROOT}", '-t', '1', File.join(__dir__, 'per_query.jl'),
       out, sets.join(','), stride.to_s, out: File::NULL) or abort 'per_query.jl failed'
puts '| Dataset | Queries | Free intervals (C++ / FD) | Other distances (C++ / FD) | Boxes (C++ / FD) |',
     '|---|--:|--:|--:|--:|'
sets.each do |s|
  ours = fd_counts(s, out)
  cells = %i[intervals distances boxes].map { |k| format('%<c>d / %<f>d', c: cpp[s][k], f: ours[k]) }
  puts "| #{s} | #{ours[:queries]} | #{cells.join(' | ')} |"
end

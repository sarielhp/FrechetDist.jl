#!/usr/bin/env ruby
# frozen_string_literal: true

# Per-query profiles of the C++ decider of Bringmann, Künnemann and Nusser (bkn_profile.cpp)
# and of frechet_c_decide_exact (per_query.jl) on the same queries, the sample of
# examples/benchmarks/cpp_compare; then compare_profiles.rb compares them. Builds
# bkn_profile from their sources (raw/frechet, as set up by examples/benchmarks/reproduce.rb
# decider) with the flags of cpp_compare, unchanged, into raw/frechet/build_bench.
#
# Usage: ruby examples/benchmarks/paper/per_query.rb <out_dir> [stride] [dataset...]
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
BIN = File.join(CPP, 'build_bench/bkn_profile')
SOURCES = %w[frechet_light frechet_naive geometry_basics filter orth_range_search parser query
             times curve].map { |s| "src/#{s}.cpp" }.freeze
ENV1 = { 'JULIA_NUM_THREADS' => '1', 'OMP_NUM_THREADS' => '1' }.freeze

def build
  src = File.join(__dir__, 'bkn_profile.cpp')
  return if File.exist?(BIN) && File.mtime(BIN) > File.mtime(src)

  FileUtils.mkdir_p(File.dirname(BIN))
  system('g++', '-O2', '-g', '-DNDEBUG', '-std=c++11', '-fno-omit-frame-pointer', '-DNVERBOSE', '-fopenmp',
         '-DWITH_OPENMP', '-flto', '-Isrc', '-o', BIN, src, *SOURCES, chdir: CPP) or abort 'build failed'
end

def files(set, stride)
  File.readlines(SAMPLE, chomp: true).select { |f| f.start_with?("#{set}_") }.each_slice(stride).map(&:first)
end

abort 'usage: per_query.rb <out_dir> [stride] [dataset...]' if ARGV.empty?
out = File.expand_path(ARGV[0])
stride = (ARGV[1] || '1').to_i
sets = ARGV.drop(2)
sets = CURVES.keys if sets.empty?
FileUtils.mkdir_p(out)
build
sets.each do |set|
  warn "#{set}: C++"
  system(ENV1, BIN, CURVES[set], File.join(out, "#{set}_cpp.csv"), '3',
         *files(set, stride).map { |f| File.join(QUERIES, f) }, out: File::NULL) or abort "#{set}: bkn_profile failed"
end
warn 'FrechetDist'
system(ENV1, 'julia', "--project=#{ROOT}", '-t', '1', File.join(__dir__, 'per_query.jl'), out, sets.join(','),
       stride.to_s) or abort 'per_query.jl failed'

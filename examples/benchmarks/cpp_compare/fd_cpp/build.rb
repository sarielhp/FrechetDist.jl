#!/usr/bin/env ruby
# frozen_string_literal: true

# Builds fd_bench (fd_bench.cpp): the decider of Bringmann, Künnemann and Nusser (their
# sources in raw/frechet, unchanged) and the C++ port of frechet_c_decide_exact
# (fd_decider.cpp) in one program, with the same optimization flags for both.
#
#   ruby examples/benchmarks/cpp_compare/fd_cpp/build.rb [out_dir]
#
# Builds three programs in out_dir (default output/cpp_compare/fd_cpp):
#   fd_bench_o3   -O3 -march=native -fno-math-errno -flto
#   fd_bench_o2   -O2 -fno-math-errno -flto (their CMake build is -O2, RelWithDebInfo)
#   fd_bench_cnt  as fd_bench_o3, with the work counters of the port (-DFD_COUNTERS)
# Their files are compiled with their -std=c++11, the port's with -std=c++17 and
# -ffp-contract=off (no fused products but those the port asks for, as in the Julia code).

require 'fileutils'

ROOT = File.expand_path('../../../..', __dir__)
BKN = File.join(ROOT, 'raw/frechet/src')
BKN_SOURCES = %w[frechet_light frechet_naive geometry_basics filter orth_range_search parser query times
                 curve].map { |f| File.join(BKN, "#{f}.cpp") }.freeze
PORT_SOURCES = %w[fd_decider fd_bench].map { |f| File.join(__dir__, "#{f}.cpp") }.freeze
COMMON = %w[-DNDEBUG -DNVERBOSE -fopenmp -DWITH_OPENMP -flto -fno-math-errno].freeze
VARIANTS = {
  'fd_bench_o3' => %w[-O3 -march=native],
  'fd_bench_o2' => %w[-O2],
  'fd_bench_cnt' => %w[-O3 -march=native -DFD_COUNTERS]
}.freeze

def compile(src, obj, flags)
  system('g++', *flags, '-c', src, '-o', obj) or abort "compile failed: #{src}"
end

def build(out, name, opt)
  objs = File.join(out, "#{name}.obj")
  FileUtils.mkdir_p(objs)
  bkn = BKN_SOURCES.map do |src|
    File.join(objs, "#{File.basename(src, '.cpp')}.o").tap { |o| compile(src, o, opt + COMMON + %w[-std=c++11]) }
  end
  port = PORT_SOURCES.map do |src|
    File.join(objs, "#{File.basename(src, '.cpp')}.o").tap do |o|
      compile(src, o, opt + COMMON + ['-std=c++17', '-ffp-contract=off', "-I#{BKN}"])
    end
  end
  system('g++', *opt, *COMMON, *bkn, *port, '-o', File.join(out, name)) or abort "link failed: #{name}"
end

out = File.expand_path(ARGV.first || File.join(ROOT, 'output/cpp_compare/fd_cpp'))
VARIANTS.each { |name, opt| build(out, name, opt) }
puts "built #{VARIANTS.keys.join(', ')} in #{out}"

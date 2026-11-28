#!/usr/bin/env ruby
# frozen_string_literal: true

# Prepares the curves of the benchmark of Conradi, van der Hoog and Rotenberg (the
# subsets their profile300.py / profile100.py use), so that every program reads the same
# curves:
# - the .out files of their test suite are split by their first column, columns 3 and 4
#   divided by 1000 (as their install.py does, with exact decimals);
# - the curve files are sorted by name and the first 300 (or 100) are kept;
# - each curve is written with its original decimal coordinates, one "x y" per line
#   (whitespace, not commas: the pigeon files of data/pigeons separate by commas, which
#   their C++ reader and that of Bringmann et al. misread);
# - the pairs are those of pairs/<set>.pairs (200 of all pairs of the kept curves, drawn
#   with Random.new(7); OV pairs curveA with curveB), written with full paths to
#   <out>/<set>.pairs. The draw is repeated and compared with the committed lists.
#
# Inputs (from the root of the repository): raw/frog/discrete-subtrajectory-clustering-
# test-suite, raw/frog/exactFrechetUnleashed/OV, data/geolife, data/pigeons (all made by
# examples/benchmarks/reproduce.rb setup).
#
# Usage: ruby examples/benchmarks/frog/prep.rb [out_dir]   (default raw/frog/bench_data)
require 'bigdecimal'
require 'fileutils'

ROOT = File.expand_path('../../..', __dir__)
FROG = File.join(ROOT, 'raw/frog')
SUITE = File.join(FROG, 'discrete-subtrajectory-clustering-test-suite/data')
PAIRS = File.join(__dir__, 'pairs')

# [name, source, kept curves, mode]; a source is a directory or a .out file to split.
SETS = [
  ['geolife', File.join(ROOT, 'data/geolife'), 300, :all],
  ['pigeons', File.join(ROOT, 'data/pigeons'), 300, :all],
  ['athens', File.join(SUITE, 'mapconstruction/athens_large.out'), 300, :all],
  ['ov', File.join(FROG, 'exactFrechetUnleashed/OV'), nil, :paired],
  ['chicago', File.join(SUITE, 'mapconstruction/chicago.out'), 100, :all],
  ['drifter', File.join(SUITE, 'drifter/drifter.out'), 100, :all],
  ['unid', File.join(SUITE, 'unid/unid_00.out'), 100, :all],
  ['berlin', File.join(SUITE, 'mapconstruction/berlin_large.out'), 100, :all]
].freeze

# Curves of a .out file: { "group.txt" => ["x y", ...] }, coordinates divided by 1000.
def split_out(path)
  groups = Hash.new { |h, k| h[k] = [] }
  File.foreach(path) do |line|
    f = line.split
    next unless f.size == 4

    groups["#{f[0]}.txt"] << [f[2], f[3]].map { |t| (BigDecimal(t) / 1000).to_s('F') }.join(' ')
  end
  groups
end

# Curves of a directory: { file name => ["x y", ...] } (commas or blanks separate).
def read_dir(dir)
  Dir.children(dir).reject { |n| n == 'dataset.txt' || n.start_with?('.') }.to_h do |name|
    rows = File.readlines(File.join(dir, name)).map { |l| l.split(/[,\s]+/).reject(&:empty?) }
    [name, rows.reject(&:empty?).map { |r| r.join(' ') }]
  end
end

def kept_names(curves, keep, mode)
  names = curves.keys.sort
  return names.select { |n| n.end_with?('.curveA') && curves.key?(n.sub(/A\z/, 'B')) } if mode == :paired

  names.first(keep)
end

def drawn_pairs(names, mode)
  return names.map { |a| [a, a.sub(/A\z/, 'B')] } if mode == :paired

  names.combination(2).to_a.sample(200, random: Random.new(7))
end

def prepare(set, out)
  name, src, keep, mode = set
  abort "#{name}: #{src} is missing (run examples/benchmarks/reproduce.rb setup)" unless File.exist?(src)
  curves = File.directory?(src) ? read_dir(src) : split_out(src)
  names = kept_names(curves, keep, mode)
  dir = FileUtils.mkdir_p(File.join(out, name)).first
  used = mode == :paired ? names + names.map { |a| a.sub(/A\z/, 'B') } : names
  used.each { |n| File.write(File.join(dir, n), curves[n].join("\n") << "\n") }
  committed = File.readlines(File.join(PAIRS, "#{name}.pairs"), chomp: true)
  drawn = drawn_pairs(names, mode).map { |a, b| "#{name}/#{a} #{name}/#{b}" }
  warn "#{name}: this Ruby draws other pairs than pairs/#{name}.pairs; the committed ones are used" if drawn != committed
  File.write(File.join(out, "#{name}.pairs"), committed.map do |l|
    l.gsub(/(\S+)/) do
      File.join(out, Regexp.last_match(1))
    end
  end.join("\n") << "\n")
  sizes = used.map { |n| curves[n].size }.sort
  median = sizes[sizes.size / 2]
  puts format('%<n>-8s %<c>4d curves, median %<m>5d vertices, %<p>3d pairs', n: name, c: used.size, m: median, p: committed.size)
end

out = File.expand_path(ARGV.fetch(0, File.join(FROG, 'bench_data')))
FileUtils.mkdir_p(out)
SETS.each { |set| prepare(set, out) }

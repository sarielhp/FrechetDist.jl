#!/usr/bin/env ruby
# frozen_string_literal: true

# Decider queries with known answers, from pairs of curves and their Fréchet distance d*
# (pairs/*.pairs): for each group of pairs (a k of Porto or Mopsi, a set of the
# benchmark of Conradi, van der Hoog and Rotenberg) and each delta = 2^-e, e = 10, 14, 18,
# 22, one file <set>_query_decider_<k>_-<e>_mixed.txt whose query distance is d*(1 + delta)
# or d*(1 - delta) by a fair coin (a fixed seed), so the answer of every query is known:
# truth.txt holds, per file, 1 (plus: d_F <= the distance) or 0 per query. Pairs at
# distance 0 (a curve twice) are dropped.
#
#   ruby make_queries.rb bkn <set> pairs/<set>.pairs <out_dir>   (porto, mopsi)
#   ruby make_queries.rb conradi pairs/conradi.pairs <out_dir>
#
# These are the query files of the runs in ../results (queries.sha256 lists their
# sha256 sums).
require 'fileutils'

SEED = 20_261_129
EXPONENTS = [10, 14, 18, 22].freeze

# The pairs of a .pairs file, grouped by their first column (in the order of the file):
# { group => [[curve_a, curve_b, d*], ...] }.
def read_pairs(path)
  groups = Hash.new { |h, k| h[k] = [] }
  File.foreach(path) do |line|
    next if line.start_with?('#')

    group, a, b, d = line.split
    groups[group] << [a, b, Float(d)]
  end
  groups
end

# One query file of the pairs at delta = 2^-e; returns its truth bits.
def write_queries(path, pairs, exponent, rng)
  bits = +''
  lines = pairs.map do |a, b, d|
    plus = rng.rand(2) == 1
    bits << (plus ? '1' : '0')
    delta = 2.0**-exponent
    "#{a} #{b} #{format('%.20g', d * (plus ? 1 + delta : 1 - delta))}\n"
  end
  File.write(path, lines.join)
  bits
end

# All the files of the groups, in the order given; returns the truth lines.
def write_groups(out, groups, min_distance)
  rng = Random.new(SEED)
  groups.flat_map do |(set, k), pairs|
    kept = pairs.select { |_, _, d| d > min_distance }
    warn "#{set} #{k}: #{pairs.size - kept.size} pairs at distance 0 dropped" if kept.size < pairs.size
    EXPONENTS.map do |e|
      name = "#{set}_query_decider_#{k}_-#{e}_mixed.txt"
      "#{name} #{write_queries(File.join(out, name), kept, e, rng)}"
    end
  end
end

mode = ARGV.shift
case mode
when 'bkn'
  set, pairs_file, out = ARGV
  groups = read_pairs(pairs_file).sort_by { |k, _| Integer(k) }.map { |k, pairs| [[set, k], pairs] }
  min_distance = 1e-6
when 'conradi'
  pairs_file, out = ARGV
  groups = read_pairs(pairs_file).map { |set, pairs| [[set, 1], pairs] }
  min_distance = 1e-9
else
  abort 'usage: make_queries.rb bkn <set> <pairs> <out_dir> | conradi <pairs> <out_dir>'
end
FileUtils.mkdir_p(out)
truth = write_groups(out, groups, min_distance)
File.write(File.join(out, 'truth.txt'), "#{truth.join("\n")}\n")
warn "#{truth.size} files in #{out}"

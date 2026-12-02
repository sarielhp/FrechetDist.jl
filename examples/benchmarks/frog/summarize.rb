#!/usr/bin/env ruby
# frozen_string_literal: true

# Tables of the frog benchmark from the outputs of run.rb in one directory: total seconds
# per set and program (the tables of docs/src/decide.md and docs/src/exact.md), pairs won
# per set, and the accuracy against the exact values of the frog code on the sets where
# its integer coordinates are exact. Programs without outputs are shown as "–".
#
#   ruby examples/benchmarks/frog/summarize.rb <dir> [dir ...]   (the first that has a file wins)
SETS = %w[geolife pigeons athens ov chicago drifter unid berlin].freeze
EXACT_SETS = %w[pigeons athens ov drifter unid].freeze
TIMEOUT_MS = 60_000.0
DISTANCE = [['bisect', 'bisection atol 1e-10'], ['bkn', 'BKN atol 1e-10'], ['cgal', 'CGAL 1e-10'],
            ['bisect14', 'bisection rtol 1e-14'], ['bkn14', 'BKN rtol 1e-14']].freeze
EXACT = [%w[exact frechet_c_compute_exact], ['tables', 'method = :tables'], ['sweep', 'frog sweep'],
         ['dijkstra', 'frog Dijkstra']].freeze

Result = Struct.new(:dist, :ms, :timeout)

# { "fileA fileB" => Result } of <dir>/<set>.<prog>.txt, or nil when it is missing.
def read_results(dirs, set, prog)
  path = dirs.map { |d| File.join(d, "#{set}.#{prog}.txt") }.find { |p| File.exist?(p) }
  return nil unless path

  File.readlines(path).filter_map do |line|
    t = line.split
    next if t[2] == 'TOOBIG'
    next warn("#{path}: #{line.chomp}") if t[2] == 'FAILED'

    timeout = t[2] == 'TIMEOUT'
    ["#{t[0]} #{t[1]}", Result.new(timeout ? nil : t[2].to_f, timeout ? TIMEOUT_MS : t[-1].to_f, timeout)]
  end.to_h
end

def load_all(dirs, progs)
  SETS.to_h { |set| [set, progs.to_h { |p| [p, read_results(dirs, set, p)] }] }
end

def total_cell(res)
  return '–' unless res

  s = format('%.2f', res.values.sum(&:ms) / 1000)
  res.values.any?(&:timeout) ? "≥ #{s}" : s
end

def table(title, cols, all, with_pairs)
  head = ['Set', *('pairs' if with_pairs), *cols.map { |_, label| label }]
  rows = SETS.map do |set|
    res = all[set]
    n = cols.filter_map { |p, _| res[p]&.size }.max || 0
    [set, *(n.to_s if with_pairs), *cols.map { |p, _| total_cell(res[p]) }]
  end
  totals = cols.map { |p, _| total_cell(merged(all, p)) }
  rows << ['**total**', *('' if with_pairs), *totals]
  ["### #{title}", '', "| #{head.join(' | ')} |", "|:--|#{'--:|' * (head.size - 1)}",
   *rows.map { |r| "| #{r.join(' | ')} |" }, '']
end

# All sets' results of a program, or nil if one set is missing.
def merged(all, prog)
  parts = SETS.map { |set| all[set][prog] }
  return nil if parts.any?(&:nil?)

  parts.each_with_index.with_object({}) { |(h, i), acc| h.each { |k, v| acc["#{i} #{k}"] = v } }
end

# Pairs where ours is faster than ref, per set: "set n/m".
def wins(all, ours, ref)
  SETS.filter_map do |set|
    a = all[set][ours]
    b = all[set][ref]
    next unless a && b

    keys = a.keys & b.keys
    "#{set} #{keys.count { |k| a[k].ms < b[k].ms }}/#{keys.size}"
  end.join(', ')
end

# Largest absolute (or relative) difference from the frog values on the exactly scaled sets.
def accuracy(all, prog, relative)
  diffs = EXACT_SETS.flat_map do |set|
    mine = all[set][prog]
    frog = all[set]['sweep'] || all[set]['dijkstra']
    next [] unless mine && frog

    (mine.keys & frog.keys).filter_map do |k|
      d = mine[k].dist
      e = frog[k].dist
      next unless d && e

      relative ? (d - e).abs / e : (d - e).abs
    end
  end
  diffs.empty? ? '–' : format('%.2g', diffs.max)
end

def median(values) = values.sort[(values.size - 1) / 2]

def median_mean(values) = format('%<m>.3f / %<a>.3f', m: median(values), a: values.sum / values.size)

# Per set: medians and means (ms) of ours and ref, pairs ours wins, the worst ratio
# ours/ref with its two times, and ref's median on the pairs ours loses.
def pair_rows(all, ours, ref)
  SETS.filter_map do |set|
    a = all[set][ours]
    b = all[set][ref]
    next unless a && b

    keys = a.keys & b.keys
    x = keys.map { |k| a[k].ms }
    y = keys.map { |k| b[k].ms }
    worst = keys.max_by { |k| a[k].ms / b[k].ms }
    lost = keys.reject { |k| a[k].ms < b[k].ms }.map { |k| b[k].ms }
    [set, median_mean(x), median_mean(y),
     "#{keys.size - lost.size}/#{keys.size}",
     format('%<r>.1f (%<a>.3f against %<b>.3f)', r: a[worst].ms / b[worst].ms, a: a[worst].ms, b: b[worst].ms),
     lost.empty? ? '–' : format('%.3f', median(lost))]
  end
end

def pair_table(all, ours, ref, title)
  rows = pair_rows(all, ours, ref)
  return [] if rows.empty?

  head = ['Set', "#{ours} median / mean ms", "#{ref} median / mean ms", "#{ours} faster", 'worst ratio (ms)',
          "#{ref} median on the pairs lost (ms)"]
  ["#### #{title}", '', "| #{head.join(' | ')} |", "|:--|#{'--:|' * (head.size - 1)}",
   *rows.map { |r| "| #{r.join(' | ')} |" }, '']
end

# Timeouts of the frog programs, the largest pair and its times, and whether the two
# methods of the exact distance agree bit for bit.
def facts(all)
  timeouts = %w[sweep dijkstra].map do |p|
    n = SETS.sum { |set| all[set][p]&.values&.count(&:timeout) || 0 }
    "#{p} #{n}"
  end
  exact = SETS.filter_map { |set| [all[set]['exact'], all[set]['tables']] if all[set]['exact'] && all[set]['tables'] }
  same = exact.sum { |a, b| (a.keys & b.keys).count { |k| a[k].dist == b[k].dist } }
  pairs = exact.sum { |a, b| (a.keys & b.keys).size }
  ["- Frog timeouts (60 s): #{timeouts.join(', ')}.",
   "- frechet_c_compute_exact, default against method = :tables: the same value on #{same} of #{pairs} pairs.",
   *largest(all), '']
end

# The pair with the most vertex pairs n m, and the times of the programs on it.
def largest(all)
  best = nil
  SETS.each do |set|
    res = all[set]['exact'] or next
    res.each_key do |k|
      nm = k.split.map { |f| File.foreach(f).count }.reduce(:*)
      best = [nm, set, k] if best.nil? || nm > best[0]
    end
  end
  return [] unless best

  nm, set, key = best
  sizes = key.split.map { |f| File.foreach(f).count }.join(' × ')
  times = %w[exact tables sweep dijkstra bisect bkn].filter_map do |p|
    r = all[set][p]&.dig(key) and "#{p} #{r.timeout ? '≥ 60000' : format('%.1f', r.ms)} ms"
  end
  ["- The largest pair (#{set}, #{sizes} vertices, n m = #{nm}): #{times.join(', ')}."]
end

def notes(all)
  ['- Pairs where the first is faster than the second:',
   "  - bisection against BKN (atol 1e-10): #{wins(all, 'bisect', 'bkn')}",
   "  - bisection against CGAL: #{wins(all, 'bisect', 'cgal')}",
   "  - bisection against BKN (rtol 1e-14): #{wins(all, 'bisect14', 'bkn14')}",
   "  - frechet_c_compute_exact against frog sweep: #{wins(all, 'exact', 'sweep')}",
   "  - frechet_c_compute_exact against frog Dijkstra: #{wins(all, 'exact', 'dijkstra')}",
   "- Against the frog values on #{EXACT_SETS.join(', ')} (largest difference):",
   "  bisection atol 1e-10 #{accuracy(all, 'bisect', false)} (absolute), BKN #{accuracy(all, 'bkn', false)} " \
   "(absolute), bisection rtol 1e-14 #{accuracy(all, 'bisect14', true)} (relative), exact " \
   "#{accuracy(all, 'exact', true)} (relative), method = :tables #{accuracy(all, 'tables', true)} (relative).",
   '- A frog timeout counts as 60 s ("≥").', '']
end

abort 'usage: summarize.rb <dir> [dir ...]' if ARGV.empty?
all = load_all(ARGV, (DISTANCE + EXACT).map(&:first))
puts table('The distance: against BKN and CGAL (total seconds)', DISTANCE, all, false)
puts table('The exact distance: against the frog code (total seconds)', EXACT, all, true)
puts notes(all)
puts facts(all)
puts '### Per pair', ''
puts pair_table(all, 'bisect', 'bkn', 'Bisection (atol 1e-10) against BKN')
puts pair_table(all, 'bisect', 'cgal', 'Bisection (atol 1e-10) against CGAL')
puts pair_table(all, 'bisect14', 'bkn14', 'Bisection (rtol 1e-14) against BKN (rtol 1e-14)')
puts pair_table(all, 'exact', 'sweep', 'frechet_c_compute_exact against frog sweep')
puts pair_table(all, 'tables', 'sweep', 'method = :tables against frog sweep')

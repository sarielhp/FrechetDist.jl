#!/usr/bin/env ruby
# frozen_string_literal: true

# Tables (Markdown) from the CSV files of examples/benchmarks/paper/ablation.jl:
# the time of each variant by dataset and its ratio to the instrumented decider (`all`),
# which test settles the queries, and the work of the free-space searches by the
# distance of the query to the threshold (l). Several CSV files may be given (for
# example a run of `plain` on a subset): a variant is compared with `all` on the files
# it ran on.
#
# Usage: ruby examples/benchmarks/paper/summarize_ablation.rb <ablation.csv>...
require 'csv'

SETS = %w[sigspatial characters geolife].freeze
BY = %w[by_endpoints by_box_far by_upper_bound by_vertex_walk by_ball_walk by_far_vertex
        by_sausage_walk by_simplify by_free_space].freeze

def load(paths)
  paths.flat_map { |p| CSV.read(p, headers: true).map(&:to_h) }
end

def seconds(rows) = rows.sum { |r| r['seconds'].to_f }

def files_of(rows) = rows.map { |r| r['file'] }

# The rows of variant v in dataset set, restricted to the files in `only` when given.
def pick(rows, variant, set, only = nil)
  rows.select { |r| r['variant'] == variant && r['dataset'] == set && (only.nil? || only.include?(r['file'])) }
end

def time_cell(rows, variant, set)
  mine = pick(rows, variant, set)
  return '' if mine.empty?

  base = seconds(pick(rows, 'all', set, files_of(mine)))
  format('%<t>.3f (%<r>.2f)', t: seconds(mine), r: base.positive? ? seconds(mine) / base : 0)
end

def time_table(rows)
  puts '## Time by variant (s; ratio to `all` on the same files)', ''
  puts "| Variant | #{SETS.join(' | ')} |", "|---|#{'--:|' * SETS.size}"
  rows.map { |r| r['variant'] }.uniq.each do |v|
    puts "| #{v} | #{SETS.map { |s| time_cell(rows, v, s) }.join(' | ')} |"
  end
  puts
end

# The share of the queries (all datasets) each test settles, per variant: with a test
# off, the tests that take over its queries.
def settled_table(rows)
  puts '## Settled by (% of the queries of all datasets)', ''
  puts "| Variant | #{BY.map { |c| c.delete_prefix('by_') }.join(' | ')} |", "|---|#{'--:|' * BY.size}"
  rows.reject { |r| r['variant'] == 'pristine' }.group_by { |r| r['variant'] }.each do |v, mine|
    total = mine.sum { |r| r['queries'].to_i }
    cells = BY.map { |c| format('%.1f', 100.0 * mine.sum { |r| r[c].to_i } / total) }
    puts "| #{v} | #{cells.join(' | ')} |"
  end
  puts
end

def work_row(set, (level, sign), group)
  q = group.sum { |r| r['queries'].to_i }
  nm = group.sum { |r| r['nm'].to_f }
  cells = group.sum { |r| r['cells'].to_f + r['boundary_intervals'].to_f }
  format('| %<s>s | %<l>s %<y>s | %<q>d | %<t>.1f | %<c>.0f | %<f>.2e | %<b>.1f |',
         s: set, l: level, y: sign == 'plus' ? 'yes' : 'no', q: q, t: 1e6 * seconds(group) / q, c: cells / q, f: cells / nm,
         b: group.sum { |r| r['boxes'].to_f } / q)
end

def work_table(rows, variant)
  mine = rows.select { |r| r['variant'] == variant }
  return if mine.empty?

  puts "## Work by l and answer (variant `#{variant}`; per query)", ''
  puts '| Dataset | l, answer | Queries | Time (µs) | Cells + boundary intervals | Fraction of n·m | Boxes |',
       '|---|--:|--:|--:|--:|--:|--:|'
  SETS.each do |s|
    mine.select { |r| r['dataset'] == s }.group_by { |r| [r['l'].to_i, r['sign']] }.sort.each do |key, g|
      puts work_row(s, key, g)
    end
  end
  puts
end

abort 'usage: summarize_ablation.rb <ablation.csv>...' if ARGV.empty?
rows = load(ARGV)
time_table(rows)
settled_table(rows)
work_table(rows, 'all')
work_table(rows, 'plain')

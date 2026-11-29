#!/usr/bin/env ruby
# frozen_string_literal: true

# Compares the per-query profiles of per_query.rb: the C++ decider of Bringmann, Künnemann
# and Nusser (<set>_cpp.csv) against frechet_c_decide_exact (<set>_fd.csv), query by
# query. Prints (Markdown):
#   - which test settles the queries in each, with the time it takes;
#   - the queries split by where each program settles them (filters or free-space
#     search), with the time of both on each part: where the difference comes from;
#   - on the queries both search, the boxes and the times per query.
#
# Usage: ruby examples/benchmarks/paper/compare_profiles.rb <out_dir>
require 'csv'

SETS = %w[sigspatial characters geolife].freeze

def read(path) = CSV.read(path, headers: true).to_h { |r| [[r['file'], r['k']], r.to_h] }

def ms(rows, col = 'ns') = rows.sum { |r| r[col].to_f } / 1e6

def search?(row) = row['settler'] == 'free_space'

def median(values)
  s = values.sort
  s.empty? ? 0 : s[s.size / 2]
end

def settled(name, rows)
  total = rows.size
  rows.group_by { |r| r['settler'] }.sort_by { |_, g| -g.size }.map do |by, g|
    format('| %<p>s | %<b>s | %<q>.1f | %<t>.1f | %<m>.2f |',
           p: name, b: by, q: 100.0 * g.size / total, t: ms(g), m: 1e3 * ms(g) / g.size)
  end
end

def settled_table(set, cpp, ours)
  puts "### #{set}: settled by", ''
  puts '| Program | Test | Queries (%) | Time (ms) | µs per query |', '|---|---|--:|--:|--:|'
  puts settled('C++', cpp.values), settled('FrechetDist', ours.values), ''
end

def place(searched) = searched ? 'search' : 'filter'

# The queries split by where each program settles them.
def split_table(set, cpp, ours)
  puts "### #{set}: where the time goes (C++ / FrechetDist)", ''
  puts '| C++ | FrechetDist | Queries | C++ (ms) | FrechetDist (ms) |', '|---|---|--:|--:|--:|'
  groups = cpp.keys.group_by { |k| [search?(cpp[k]), search?(ours[k])] }
  groups.sort_by { |(one, two), _| [one ? 1 : 0, two ? 1 : 0] }.each do |(one, two), keys|
    puts format('| %<a>s | %<b>s | %<q>d | %<c>.1f | %<f>.1f |',
                a: place(one), b: place(two), q: keys.size,
                c: ms(keys.map { |k| cpp[k] }), f: ms(keys.map { |k| ours[k] }))
  end
  puts format('| all | all | %<q>d | %<c>.1f | %<f>.1f |', q: cpp.size, c: ms(cpp.values), f: ms(ours.values)), ''
end

def mean(keys, rows, col) = keys.sum { |k| rows[k][col].to_f } / keys.size

def both_search(set, cpp, ours)
  keys = cpp.keys.select { |k| search?(cpp[k]) && search?(ours[k]) }
  return if keys.empty?

  ratios = keys.map { |k| ours[k]['ns'].to_f / Float(cpp[k]['ns']) }
  puts format('%<s>s, queries both search (%<n>d): median time %<c>.1f µs (C++) and %<f>.1f µs (FrechetDist); ' \
              'median ratio %<r>.2f, FrechetDist faster on %<w>.0f%%; boxes per query %<bc>.0f (C++) and ' \
              '%<bf>.0f (FrechetDist), free intervals per query %<cf>.0f (FrechetDist)',
              s: set, n: keys.size, r: median(ratios), w: 100.0 * ratios.count { |x| x < 1 } / keys.size,
              c: median(keys.map { |k| cpp[k]['ns'].to_f }) / 1e3, f: median(keys.map { |k| ours[k]['ns'].to_f }) / 1e3,
              bc: mean(keys, cpp, 'boxes'), bf: mean(keys, ours, 'boxes'), cf: mean(keys, ours, 'cells'))
  puts
end

def check_answers(set, cpp, ours)
  abort "#{set}: the profiles cover different queries" unless cpp.keys.sort == ours.keys.sort
  bad = cpp.keys.count { |k| cpp[k]['answer'] != ours[k]['answer'] }
  abort "#{set}: #{bad} answers differ" if bad.positive?
end

abort 'usage: compare_profiles.rb <out_dir>' if ARGV.empty?
SETS.each do |set|
  path = ->(p) { File.join(ARGV[0], "#{set}_#{p}.csv") }
  next unless File.exist?(path['cpp']) && File.exist?(path['fd'])

  cpp = read(path['cpp'])
  ours = read(path['fd'])
  check_answers(set, cpp, ours)
  puts "## #{set} (#{cpp.size} queries)", ''
  settled_table(set, cpp, ours)
  split_table(set, cpp, ours)
  both_search(set, cpp, ours)
end

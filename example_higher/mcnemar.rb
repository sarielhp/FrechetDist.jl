#!/usr/bin/env ruby
# frozen_string_literal: true

# McNemar's exact test between two classifiers on the same queries, from the
# per-query CSV files that kth_classify.jl writes to output/ (columns query, label, and
# one column of predicted labels per method).
#
# Usage: ruby example_higher/mcnemar.rb A.csv:METHOD B.csv:METHOD
# Prints the number of common queries, both accuracies, the queries only A (only B)
# classifies correctly, and the two-sided p-value of the exact binomial test.
require 'csv'

# Whether each query of the file is classified correctly by the method: query => bool.
def correct(spec)
  file, method = spec.split(':', 2)
  table = CSV.read(file, headers: true)
  abort "#{file}: no column #{method}" unless table.headers.include?(method)
  table.to_h { |row| [row['query'], row[method] == row['label']] }
end

def binomial(total, k_of)
  (1..k_of).reduce(1) { |acc, i| acc * (total - k_of + i) / i }
end

# Two-sided exact p-value for the discordant pairs (p = 1/2 under the null).
def mcnemar_p(only_a, only_b)
  n = only_a + only_b
  return 1.0 if n.zero?

  tail = (0..[only_a, only_b].min).sum { |i| binomial(n, i) }
  [1.0, (2r * tail / (2r**n)).to_f].min
end

abort 'usage: mcnemar.rb A.csv:METHOD B.csv:METHOD' unless ARGV.size == 2
a = correct(ARGV[0])
b = correct(ARGV[1])
keys = a.keys & b.keys
only_a = keys.count { |q| a[q] && !b[q] }
only_b = keys.count { |q| b[q] && !a[q] }
format_args = {
  n: keys.size, acc_a: keys.count { |q| a[q] }.fdiv(keys.size),
  acc_b: keys.count { |q| b[q] }.fdiv(keys.size), only_a: only_a, only_b: only_b,
  p: mcnemar_p(only_a, only_b)
}
puts format('%<n>d queries  A %<acc_a>.3f  B %<acc_b>.3f  only A %<only_a>d  only B %<only_b>d  p = %<p>.2g',
            format_args)

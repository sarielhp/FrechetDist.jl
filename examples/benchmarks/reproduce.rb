#!/usr/bin/env ruby
# frozen_string_literal: true

# Reproduces the speed comparisons of the manual: downloads the other programs (the C++
# code of Bringmann, Künnemann and Nusser, the exact code of Conradi, van der Hoog and
# Rotenberg, Fred) and the data, builds the drivers, runs the benchmarks, and writes the
# tables. See docs/src/reproduce.md.
require 'etc'
require 'optparse'
require_relative 'reproduce/common'
require_relative 'reproduce/setup'
require_relative 'reproduce/benchmarks'
require_relative 'reproduce/tables'

STAGES = %w[check setup run tables all].freeze

HELP = <<~TEXT
  Usage: ruby examples/benchmarks/reproduce.rb [options] [stage] [benchmark ...]

  Stages (default: all):
    check    list the system tools that are missing for the benchmarks given
    setup    download the programs and the data, build, convert, verify checksums
    run      run the benchmarks (each step once; a finished step is skipped)
    tables   write <out>/tables.md from what has run
    all      setup, run and tables

  Benchmarks (default: all of them, about an hour; minutes measured on an 8-core desktop):
  %<list>s
  Data only (setup; included when no benchmark is given):
    webpage      the curves of the web page examples: the white storks (data/birds) and
                 the characters of BKN (data/characters)

  Options:
    --quick     tiny subsets of every benchmark (a few minutes): checks that
                everything runs; results go to output/reproduce_quick/
    --force     run the steps again even if they finished before
    --list      list the benchmarks and their steps
    -h, --help  this text

  Run from anywhere; everything is relative to the repository. Programs and data go to
  raw/ and data/ (and example_higher/data/), results to output/reproduce/. Nothing is
  deleted. Timings are only meaningful on an otherwise idle machine. CGAL (libcgal-dev,
  6.0 or later) is optional: it must be installed system-wide.
TEXT

def bench_list
  Benchmarks::BENCHMARKS.map { |b| format('  %-12<n>s %<d>s (%<m>s min)', n: b.name, d: b.desc, m: b.minutes) }.join("\n")
end

def list_steps(benches, quick, out)
  benches.each do |b|
    puts "#{b.name}: #{b.desc}, about #{b.minutes} min; setup: #{b.parts.join(', ')}"
    b.steps.call(quick, File.join(out, b.name)).each do |s|
      env = s.env.map { |k, v| "#{k}=#{Common.rel(v)} " }.join
      puts "  #{s.name}: #{env}#{s.cmd.map { |c| Common.rel(c) }.join(' ')}"
    end
  end
end

opts = { quick: false, force: false, list: false }
OptionParser.new do |o|
  o.on('--quick') { opts[:quick] = true }
  o.on('--force') { opts[:force] = true }
  o.on('--list') { opts[:list] = true }
  o.on('-h', '--help') do
    puts format(HELP, list: bench_list)
    exit
  end
end.parse!

stage = STAGES.include?(ARGV.first) ? ARGV.shift : 'all'
names = ARGV.empty? ? Benchmarks::BENCHMARKS.map(&:name) + Setup::EXTRAS.keys : ARGV
extras, names = names.partition { |n| Setup::EXTRAS.key?(n) }
benches = names.map { |n| Benchmarks.find(n) }
out = File.join(Common::ROOT, 'output', opts[:quick] ? 'reproduce_quick' : 'reproduce')
if opts[:list]
  list_steps(benches, opts[:quick], out)
  exit
end

parts = (benches.flat_map(&:parts) + extras.flat_map { |n| Setup::EXTRAS[n] }).uniq
case stage
when 'check' then Setup.check_tools(parts)
when 'setup' then Setup.run(parts)
when 'run' then Benchmarks.run(benches, out, quick: opts[:quick], force: opts[:force])
when 'tables' then Tables.write(out, opts[:quick])
else
  Setup.run(parts)
  Benchmarks.run(benches, out, quick: opts[:quick], force: opts[:force])
  Tables.write(out, opts[:quick])
end

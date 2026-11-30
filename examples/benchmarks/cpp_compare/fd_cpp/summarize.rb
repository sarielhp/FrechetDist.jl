#!/usr/bin/env ruby
# frozen_string_literal: true

# The tables of the decider comparison, from the raw results in results/ (see
# results/README.md). A speedup is BKN's time over the other's: the median over the
# rounds of each, BKN at the same build (-O3 unless said otherwise); above 1, the other
# code is faster.
#
#   ruby examples/benchmarks/cpp_compare/fd_cpp/summarize.rb [csv_dir]
#
# Prints the tables in Markdown; with csv_dir, also writes speedups.csv (machine, group,
# set, code, speedup) and delta.csv (machine, set, e, speedup) for the figures.
require 'fileutils'

RESULTS = File.join(__dir__, 'results')
MACHINES = {
  'ryzen7_5700g' => 'Ryzen 7 5700G', 'snapdragon_x1e78100' => 'Snapdragon X Elite',
  'core_ultra7_265' => 'Core Ultra 7 265'
}.freeze
GROUPS = {
  'sample' => %w[sigspatial characters geolife], 'porto' => %w[porto], 'mopsi' => %w[mopsi],
  'conradi' => %w[drifter pigeons chicago unid berlin geolife athens ov]
}.freeze
GROUP_NAMES = { 'sample' => 'BKN', 'porto' => 'taxi', 'mopsi' => 'routes', 'conradi' => 'Conradi et al.' }.freeze

def median(values)
  s = values.sort
  (s[(s.size - 1) / 2] + s[s.size / 2]) / 2.0
end

def lines(machine, file)
  path = File.join(RESULTS, machine, file)
  File.exist?(path) ? File.readlines(path).map(&:split) : []
end

# { [set, opt, who] => median ms } of a rounds file.
def round_medians(machine, group)
  times = Hash.new { |h, k| h[k] = [] }
  lines(machine, "#{group}.txt").each { |_, set, opt, who, ms| times[[set, opt, who]] << Float(ms) }
  times.transform_values { |v| median(v) }
end

# { set => median ms } of a Julia file.
def julia_medians(machine, group)
  times = Hash.new { |h, k| h[k] = [] }
  lines(machine, "j#{group}.txt").each { |_, _, set, ms| times[set] << Float(ms) }
  times.transform_values { |v| median(v) }
end

# One row per machine, group and set: BKN's times and the speedups.
def rows
  MACHINES.keys.product(GROUPS.keys).flat_map do |machine, group|
    t = round_medians(machine, group)
    j = julia_medians(machine, group)
    GROUPS[group].filter_map do |set|
      next unless (bkn = t[[set, 'o3', 'bkn']])

      { machine:, group:, set:, bkn:, port: bkn / t[[set, 'o3', 'fd']], julia: j[set] && (bkn / j[set]),
        port_o2: t[[set, 'o2', 'bkn']] / t[[set, 'o2', 'fd']] }
    end
  end
end

def fmt(value, digits = 2) = value ? format("%.#{digits}f", value) : '–'

def sig(value) = value ? format('%.3g', value) : '–'

def speedup_table(all)
  heads = MACHINES.values.flat_map { |m| ["#{m}: port", 'Julia'] }
  puts "| Data | Set | #{heads.join(' | ')} |", "|:--|:--|#{'--:|' * heads.size}"
  all.group_by { |r| [r[:group], r[:set]] }.each do |(group, set), rs|
    by = rs.to_h { |r| [r[:machine], r] }
    cells = MACHINES.keys.flat_map { |m| [fmt(by[m]&.dig(:port)), fmt(by[m]&.dig(:julia))] }
    puts "| #{GROUP_NAMES[group]} | #{set} | #{cells.join(' | ')} |"
  end
end

def o2_table(all)
  puts "| Data | Set | #{MACHINES.values.join(' | ')} |", "|:--|:--|#{'--:|' * MACHINES.size}"
  all.group_by { |r| [r[:group], r[:set]] }.each do |(group, set), rs|
    by = rs.to_h { |r| [r[:machine], r] }
    puts "| #{GROUP_NAMES[group]} | #{set} | #{MACHINES.keys.map { |m| fmt(by[m]&.dig(:port_o2)) }.join(' | ')} |"
  end
end

def desktop_times(all)
  puts '| Data | Set | BKN | port | Julia |', '|:--|:--|--:|--:|--:|'
  all.select { |r| r[:machine] == MACHINES.keys.first }.each do |r|
    port = r[:bkn] / r[:port]
    julia = r[:julia] && (r[:bkn] / r[:julia])
    puts "| #{GROUP_NAMES[r[:group]]} | #{r[:set]} | #{sig(r[:bkn])} | #{sig(port)} | #{sig(julia)} |"
  end
end

# BKN's protocol (deciderComparisonExp): { set => speedup } per machine.
def their_table
  puts "| Set | #{MACHINES.values.join(' | ')} |", "|:--|#{'--:|' * MACHINES.size}"
  %w[porto mopsi].each do |set|
    cells = MACHINES.keys.map do |m|
      t = lines(m, "their_#{set}.txt").group_by { |w| w[3] }.transform_values { |v| median(v.map { |w| Float(w[4]) }) }
      t['fd'] && fmt(t['bkn'] / t['fd'])
    end
    puts "| #{set} | #{cells.map { |c| c || '–' }.join(' | ')} |"
  end
end

def delta_rows
  MACHINES.keys.product(%w[porto mopsi]).flat_map do |machine, set|
    times = Hash.new { |h, k| h[k] = [] }
    lines(machine, "delta_#{set}.txt").each { |_, _, _, e, who, ms| times[[Integer(e), who]] << Float(ms) }
    [10, 14, 18, 22].filter_map do |e|
      next if times[[e, 'fd']].empty?

      { machine:, set:, e:, speedup: median(times[[e, 'bkn']]) / median(times[[e, 'fd']]) }
    end
  end
end

def delta_table(deltas)
  puts '| Machine | Set | δ = 2^-10 | 2^-14 | 2^-18 | 2^-22 |', '|:--|:--|--:|--:|--:|--:|'
  deltas.group_by { |r| [r[:machine], r[:set]] }.each do |(machine, set), rs|
    puts "| #{MACHINES[machine]} | #{set} | #{rs.map { |r| fmt(r[:speedup]) }.join(' | ')} |"
  end
end

def write_csv(dir, all, deltas)
  FileUtils.mkdir_p(dir)
  speed = all.flat_map do |r|
    %i[port julia port_o2].filter_map { |c| r[c] && [r[:machine], r[:group], r[:set], c, format('%.4f', r[c])].join(',') }
  end
  File.write(File.join(dir, 'speedups.csv'), "machine,group,set,code,speedup\n#{speed.join("\n")}\n")
  delta = deltas.map { |r| [r[:machine], r[:set], r[:e], format('%.4f', r[:speedup])].join(',') }
  File.write(File.join(dir, 'delta.csv'), "machine,set,e,speedup\n#{delta.join("\n")}\n")
end

all = rows
deltas = delta_rows
{
  'Speedup over BKN (-O3): the C++ port and the Julia package' => -> { speedup_table(all) },
  'Speedup of the port over BKN at -O2' => -> { o2_table(all) },
  "Milliseconds on the #{MACHINES.values.first} (-O3)" => -> { desktop_times(all) },
  "Speedup of the port in BKN's own protocol (deciderComparisonExp)" => -> { their_table },
  'Speedup of the port by δ' => -> { delta_table(deltas) }
}.each do |title, table|
  puts "### #{title}", ''
  table.call
  puts ''
end
write_csv(ARGV[0], all, deltas) if ARGV[0]

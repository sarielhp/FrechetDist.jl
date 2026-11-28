#!/usr/bin/env ruby
# frozen_string_literal: true

# Summarizes the outputs of run.rb (output/cpp_compare/): total decision time per dataset
# for each program, broken down by the query offset l of the file names
# (<set>_query_decider_<k>_<l>_<plus|minus>.txt: the query distance is the Fréchet
# distance times 1 + 10^l (plus) or 1 - 10^l (minus)), and every query on which the two
# programs disagree.
#
#   ruby examples/benchmarks/cpp_compare/summarize.rb [fd_tag eps]
#
# The outputs are read from OUT (default output/cpp_compare), as in run.rb.
#
# With a tag, the FrechetDist outputs of that run (TAG of run.rb) are compared with the
# untagged C++ outputs. With eps > 0 a disagreement is allowed in the files whose query
# distance is within a factor 1 +- eps of the distance (10^l <= eps), and counted
# separately; any other disagreement is an error.

OUT = File.expand_path(ENV.fetch('OUT', File.expand_path('../../../output/cpp_compare', __dir__)))
FD_TAG = ARGV[0] || ''
EPS = (ARGV[1] || '0').to_f

# file => [queries, yes, ms]; the loading times (ms, untimed) summed separately.
def read_log(path)
  rows = {}
  prep = 0.0
  File.foreach(path) do |line|
    f = line.split
    next unless f.size >= 4 && f[0].end_with?('.txt')

    rows[File.basename(f[0])] = [f[1].to_i, f[2].to_i, f[3].to_f]
    prep += f[4].to_f if f[4]
  end
  [rows, prep]
end

def read_answers(path)
  File.foreach(path).map do |line|
    a, b, r, ans = line.split
    [a, b, r.to_f, ans.to_i]
  end
end

def offset(file) = file[/_(-?\d+)_(plus|minus)\.txt\z/, 1].to_i
def sign(file) = file[/_(plus|minus)\.txt\z/, 1]

def print_times(cpp_log, fd_log)
  cpp, cpp_prep = read_log(cpp_log)
  fd, prep = read_log(fd_log)
  common = cpp.keys & fd.keys
  t_cpp = common.sum { |f| cpp[f][2] } / 1000
  t_fd = common.sum { |f| fd[f][2] } / 1000
  puts "  #{common.size} query files, #{common.sum { |f| cpp[f][0] }} queries"
  puts format('  C++ %<c>.2f s (+ %<cp>.2f s loading)   FrechetDist %<f>.2f s (+ %<fp>.2f s loading)   ' \
              'FrechetDist / C++ = %<r>.1f', c: t_cpp, cp: cpp_prep / 1000, f: t_fd, fp: prep / 1000, r: t_fd / t_cpp)
  faster = common.count { |f| fd[f][2] < cpp[f][2] }
  puts "  FrechetDist faster on #{faster} of #{common.size} query files"
  groups = common.group_by { |f| [sign(f), offset(f)] }
  groups.sort_by { |(s, l), _| [s == 'minus' ? 0 : 1, s == 'minus' ? -l : l] }.each do |(s, l), fs|
    c = fs.sum { |f| cpp[f][2] } / 1000
    d = fs.sum { |f| fd[f][2] } / 1000
    puts format('    %<s>-5s l=%<l>3d  C++ %<c>8.3f s  FD %<d>8.3f s  ratio %<r>6.1f', s: s, l: l, c: c, d: d, r: d / c)
  end
end

# The query file of each answer: the log lists the files in order, with their sizes.
def answer_files(cpp_log)
  File.foreach(cpp_log).flat_map do |line|
    f = line.split
    [File.basename(f[0])] * f[1].to_i
  end
end

def print_disagreements(set, cpp_log)
  a = read_answers(File.join(OUT, "#{set}_cpp_answers.txt"))
  b = read_answers(File.join(OUT, "#{set}_fd#{FD_TAG}_answers.txt"))
  same = a.size == b.size && a.zip(b).all? { |x, y| x[0..2] == y[0..2] }
  abort "#{set}: answer files have different queries" unless same
  files = answer_files(cpp_log)
  bad = a.each_index.reject { |k| a[k][3] == b[k][3] }
  allowed, wrong = bad.partition { |k| EPS.positive? && 10.0**offset(files[k]) <= EPS * (1 + 1e-9) }
  note = EPS.positive? ? " (#{allowed.size} within the tolerance, #{wrong.size} outside it)" : ''
  puts "  disagreements: #{bad.size} of #{a.size}#{note}"
  allowed.map { |k| "#{sign(files[k])} l=#{offset(files[k])}" }.tally.sort.each do |key, n|
    puts "    within tolerance: #{key}: #{n}"
  end
  wrong.first(20).each do |k|
    puts "    #{files[k]}: #{a[k][0]} #{a[k][1]} r=#{a[k][2]}  C++ #{a[k][3]}  FD #{b[k][3]}"
  end
end

%w[sigspatial characters geolife].each do |set|
  cpp_log = File.join(OUT, "#{set}_cpp.log")
  fd_log = File.join(OUT, "#{set}_fd#{FD_TAG}.log")
  next unless File.exist?(cpp_log) && File.exist?(fd_log)

  puts "== #{set}"
  print_times(cpp_log, fd_log)
  print_disagreements(set, cpp_log)
end

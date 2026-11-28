#!/usr/bin/env ruby
# frozen_string_literal: true

# Turns the whole KTH human action database (Schuldt, Laptev and Caputo, ICPR 2004;
# https://www.csc.kth.se/cvap/actions/) into curves for action classification: six
# actions, 25 persons, conditions d1-d4, every repetition listed in 00sequences.txt
# (about 2390 clips). Each frame, shrunk to WIDTH x HEIGHT pixels (area average,
# grayscale, scaled to [0, 1], row by row), is a point; a clip is its frames in order.
# Downloads the archives into data/kth/zip/ unless present (about 1.2 GB; needs unzip and
# ffmpeg).
#
# Writes data/curves/kth_<W>x<H>/<name>.f64 (W*H x frames Float64, frame after frame,
# little-endian) and index.csv (name,label,dims,vertices,file), the format curves.jl
# reads; a name is p<person>_<action>_d<condition>_r<repetition>.
#
# Usage: ruby example_higher/prepare_kth_all.rb [WIDTH HEIGHT]     (default 40 30)

require 'fileutils'

SRC = File.join(__dir__, 'data', 'kth')
BASE = 'https://www.csc.kth.se/cvap/actions/'
ACTIONS = %w[walking jogging running boxing handwaving handclapping].freeze
SEQUENCE = /^person(\d+)_(\w+)_d(\d)\s+frames\s+(.*)$/

def fetch(name)
  path = File.join(SRC, 'zip', name)
  return path if File.exist?(path)

  FileUtils.mkdir_p(File.dirname(path))
  puts "downloading #{BASE}#{name}"
  system('curl', '-sS', '-f', '-o', "#{path}.part", BASE + name, exception: true)
  File.rename("#{path}.part", path)
  path
end

# Every listed video with its frame ranges (1-based):
# [person, action, condition, [1..95, 96..185, ...]].
def sequences
  File.readlines(fetch('00sequences.txt')).filter_map do |line|
    m = line.match(SEQUENCE)
    next unless m

    ranges = m[4].split(',').map { |r| Range.new(*r.split('-').map(&:to_i)) }
    [m[1].to_i, m[2], m[3].to_i, ranges]
  end
end

def unpack_videos(action)
  dir = File.join(SRC, 'avi')
  return if Dir.glob(File.join(dir, "person*_#{action}_d*_uncomp.avi")).size >= 99

  FileUtils.mkdir_p(dir)
  system('unzip', '-n', '-q', fetch("#{action}.zip"), '-d', dir, exception: true)
end

# All frames of the video, shrunk and grayscale, one byte per pixel.
def decode(avi, size)
  scale = "scale=#{size[0]}:#{size[1]}:flags=area"
  raw = IO.popen(['ffmpeg', '-v', 'error', '-i', avi, '-vf', scale, '-fps_mode', 'passthrough',
                  '-f', 'rawvideo', '-pix_fmt', 'gray', '-'], 'rb', &:read)
  frames, rest = raw.bytesize.divmod(size[0] * size[1])
  raise "#{avi}: ffmpeg returned #{raw.bytesize} bytes" unless rest.zero?

  [raw, frames]
end

# Cuts one video into its clips; returns their index rows.
def cut(seq, size, out)
  person, action, cond, ranges = seq
  stem = format('person%<p>02d_%<a>s_d%<c>d', p: person, a: action, c: cond)
  avi = File.join(SRC, 'avi', "#{stem}_uncomp.avi")
  return warn("#{stem}: no video; skipped") || [] unless File.exist?(avi)

  raw, frames = decode(avi, size)
  pixels = size[0] * size[1]
  ranges.each_with_index.filter_map do |range, k|
    last = [range.last, frames].min
    next warn("#{stem} #{range}: only #{frames} frames; skipped") if last - range.first < 1

    warn("#{stem} #{range}: only #{frames} frames; cut at #{last}") if last < range.last
    name = format('p%<p>02d_%<a>s_d%<c>d_r%<k>d', p: person, a: action, c: cond, k: k + 1)
    bytes = raw.byteslice((range.first - 1) * pixels, (last - range.first + 1) * pixels)
    File.binwrite(File.join(out, "#{name}.f64"), bytes.unpack('C*').map { |v| v / 255.0 }.pack('E*'))
    [name, action, pixels, last - range.first + 1, "#{name}.f64"]
  end
end

def counts(rows, column)
  rows.group_by { |r| r[0].split('_')[column] }.transform_values(&:size).sort.to_h
end

size = ARGV.empty? ? [40, 30] : ARGV.map { |a| Integer(a) }
abort 'usage: prepare_kth_all.rb [WIDTH HEIGHT]' unless size.size == 2 && size.all?(&:positive?)
system('ffmpeg', '-version', out: File::NULL, exception: true)

out = File.join(__dir__, 'data', 'curves', "kth_#{size[0]}x#{size[1]}")
FileUtils.mkdir_p(out)
seqs = sequences
ACTIONS.each { |a| unpack_videos(a) }
queue = Queue.new
seqs.each_with_index { |s, i| queue << [s, i] }
queue.close
results = Array.new(seqs.size)
Array.new(8) do
  Thread.new { while (job = queue.pop) do results[job[1]] = cut(job[0], size, out) end }
end.each(&:join)
rows = results.flatten(1)
File.open(File.join(out, 'index.csv'), 'w') do |io|
  io.puts 'name,label,dims,vertices,file'
  rows.each { |r| io.puts r.join(',') }
end
listed = seqs.sum { |s| s[3].size }
puts "#{rows.size} clips (#{listed} listed) written to #{out}"
puts "by action: #{counts(rows, 1)}", "by condition: #{counts(rows, 2)}"
puts "frames: #{rows.map { |r| r[3] }.minmax.join(' to ')}, mean #{rows.sum { |r| r[3] } / rows.size}"

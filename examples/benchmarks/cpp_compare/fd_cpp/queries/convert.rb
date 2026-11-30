#!/usr/bin/env ruby
# frozen_string_literal: true

# The curves of Porto and Mopsi, in the format of Bringmann, Künnemann and Nusser (one
# "x y" per line) with a dataset.txt listing them, as their create_benchmark_decider
# reads them:
# - porto: the trips of the ECML/PKDD 2015 taxi challenge (UCI, "Taxi Service Trajectory
#   - Prediction Challenge", train.csv.zip) whose MISSING_DATA is False and which have at
#   least 10 distinct points; 16,384 of them by a reservoir sample with a fixed seed;
#   meters, equirectangular around (41.15, -8.61).
# - mopsi: the routes of Mopsi Routes 2014 (cs.uef.fi/mopsi/routes/dataset,
#   MopsiRoutes2014.zip, unpacked) with at least 10 distinct points; kilometers (the
#   meters rounded to 0.1 mm), equirectangular around (62.6, 29.76). In meters the
#   distances between the routes of different continents pass 2^19, where the bisection
#   of their calcDistance (absolute 1e-10) never ends.
#
#   ruby convert.rb porto <train.csv.zip> <out_dir>
#   ruby convert.rb mopsi <unpacked MopsiRoutes2014 dir> <out_dir>
require 'fileutils'

EARTH = 6_371_000.0
DEG = Math::PI / 180
MIN_POINTS = 10
PORTO_SAMPLE = 16_384
SEED = 20_261_129

# Meters east and north of (lat0, lon0), each rounded to 0.1 mm.
def project(pts, lat0, lon0)
  c = Math.cos(lat0 * DEG)
  pts.map do |lat, lon|
    [EARTH * (lon - lon0) * DEG * c, EARTH * (lat - lat0) * DEG].map { |v| format('%.4f', v) }
  end
end

def distinct(pts)
  pts.chunk_while { |a, b| a == b }.map(&:first)
end

def write_curve(out, name, rows)
  File.write(File.join(out, name), rows.map { |x, y| "#{x} #{y}\n" }.join)
  name
end

# The points [lat, lon] of the complete trips of the CSV, a reservoir sample of them.
def porto_sample(zip)
  rng = Random.new(SEED)
  keep = []
  seen = 0
  IO.popen(['unzip', '-p', zip]) do |io|
    io.each_line do |line|
      m = line.match(/"False","\[(\[.*\])\]"\s*$/) or next
      pts = distinct(m[1].scan(/\[(-?[\d.]+),(-?[\d.]+)\]/).map { |lon, lat| [lat.to_f, lon.to_f] })
      next if pts.size < MIN_POINTS

      seen += 1
      j = keep.size < PORTO_SAMPLE ? keep.size : rng.rand(seen)
      keep[j] = pts if j < PORTO_SAMPLE
    end
  end
  warn "porto: #{seen} trips qualify, #{keep.size} kept"
  keep
end

def porto(zip, out)
  porto_sample(zip).each_with_index.map { |pts, i| write_curve(out, "#{i + 1}.txt", project(pts, 41.15, -8.61)) }
end

def mopsi_route(file)
  distinct(File.readlines(file).filter_map { |l| (w = l.split).size >= 2 ? [w[0].to_f, w[1].to_f] : nil })
end

def mopsi(dir, out)
  files = Dir[File.join(dir, 'routes', '*', '*')].select { |f| File.file?(f) }.sort
  names = files.filter_map do |f|
    pts = mopsi_route(f)
    next if pts.size < MIN_POINTS

    km = project(pts, 62.6, 29.76).map { |xy| xy.map { |v| format('%.7f', v.to_f / 1000) } }
    write_curve(out, "#{f.split('/')[-2]}_#{File.basename(f)}.txt", km)
  end
  warn "mopsi: #{files.size} routes, #{names.size} kept"
  names
end

set, input, out = ARGV
abort 'usage: convert.rb porto|mopsi <input> <out_dir>' unless %w[porto mopsi].include?(set) && out
FileUtils.mkdir_p(out)
names = set == 'porto' ? porto(input, out) : mopsi(input, out)
File.write(File.join(out, 'dataset.txt'), "#{names.join("\n")}\n")

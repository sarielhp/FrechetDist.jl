#!/usr/bin/env ruby
# frozen_string_literal: true

# Every file of the repository outside src/ (tracked, or untracked and not ignored) must
# be named, by its path from the root, in a page of the manual (docs/src/*.md), so no
# file is left unexplained (except the private notes of PRIVATE). The files of a directory listed in DIRECTORIES are covered by
# naming the directory. Run by tools/gate (FAST_CHECKS in tools/settings.rb).
#
# Usage: ruby tools/docs_coverage.rb
ROOT = File.expand_path('..', __dir__)
# Directories of data files, named in the manual as a whole.
DIRECTORIES = ['examples/benchmarks/frog/pairs/', 'examples/benchmarks/cpp_compare/fd_cpp/queries/pairs/',
               'examples/benchmarks/cpp_compare/fd_cpp/results/'].freeze
# Private notes, kept in the repository but not named or linked in the manual.
PRIVATE = ['docs/private/'].freeze

files = IO.popen(%w[git ls-files -co --exclude-standard], chdir: ROOT, &:readlines).map(&:chomp)
files = files.select { |f| File.exist?(File.join(ROOT, f)) }.reject { |f| f.start_with?('src/', *PRIVATE) }
text = Dir.glob(File.join(ROOT, 'docs/src/*.md')).map { |p| File.read(p) }.join("\n")
# A path is named when it appears whole, not as the tail of a longer path
# (examples/Project.toml does not name Project.toml).
named = ->(path) { text.match?(%r{(?<![\w./-])#{Regexp.escape(path)}(?![\w/-])}) }
missing = files.reject { |f| named.call(f) || DIRECTORIES.any? { |d| f.start_with?(d) && named.call(d) } }
abort "Files not named in docs/src/*.md (describe each in the appropriate page):\n  #{missing.join("\n  ")}" unless missing.empty?
puts "docs coverage: all #{files.size} files outside src/ are described in docs/src"

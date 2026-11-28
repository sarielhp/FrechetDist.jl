#!/usr/bin/env ruby
# frozen_string_literal: true

# Publishes the examples gallery (output/gallery/, made by
# examples/webpage/generate_examples.jl) on GitHub Pages: copies it into gallery/ of the
# gh-pages branch, in a git worktree under raw/, and commits it there. The docs
# deployment (docs/make.jl) replaces only its own folders (dev/, stable/, v*/), so the
# gallery stays. Without --push it only shows what would change.
#
# Usage: ruby examples/webpage/deploy_gallery.rb [--push]
require 'fileutils'
require 'find'
require 'open3'

ROOT = File.expand_path('../..', __dir__)
GALLERY = File.join(ROOT, 'output/gallery')
WORK = File.join(ROOT, 'raw/gh-pages')
BRANCH = 'gh-pages'
MAX_TOTAL_MB = 100
MAX_FILE_MB = 20

def git(*args, dir: ROOT)
  out, status = Open3.capture2e('git', *args, chdir: dir)
  abort "git #{args.join(' ')} failed:\n#{out}" unless status.success?
  out
end

# Aborts unless the gallery is complete and small enough for the gh-pages branch.
def check_gallery
  abort "#{GALLERY}/index.html is missing: run examples/webpage/generate_examples.jl" unless
    File.file?(File.join(GALLERY, 'index.html'))
  sizes = Find.find(GALLERY).select { |f| File.file?(f) }.to_h { |f| [f, File.size(f)] }
  big = sizes.select { |_, s| s > MAX_FILE_MB * 1_000_000 }
  abort "files over #{MAX_FILE_MB} MB: #{big.keys.join(', ')}" unless big.empty?
  total = sizes.values.sum / 1e6
  abort format('the gallery is %<t>.1f MB, over %<m>d MB', t: total, m: MAX_TOTAL_MB) if total > MAX_TOTAL_MB
  puts format('gallery: %<n>d files, %<t>.1f MB', n: sizes.size, t: total)
end

def busy_docs_run?
  out, status = Open3.capture2e('gh', 'run', 'list', '--status', 'in_progress', '--limit', '5', chdir: ROOT)
  status.success? && !out.strip.empty?
rescue Errno::ENOENT
  false
end

def prepare_worktree
  git('fetch', '--quiet', 'origin', BRANCH)
  git('worktree', 'remove', '--force', WORK) if Dir.exist?(WORK)
  git('worktree', 'add', '--quiet', '--detach', WORK, "origin/#{BRANCH}")
end

def copy_gallery
  target = File.join(WORK, 'gallery')
  git('rm', '-r', '--quiet', '--ignore-unmatch', 'gallery', dir: WORK)
  FileUtils.rm_rf(target)
  FileUtils.cp_r(GALLERY, target)
  git('add', '-A', 'gallery', dir: WORK)
end

check_gallery
push = ARGV.delete('--push')
abort 'Usage: ruby examples/webpage/deploy_gallery.rb [--push]' unless ARGV.empty?
prepare_worktree
copy_gallery
stat = git('diff', '--cached', '--shortstat', dir: WORK).strip
if stat.empty?
  puts 'gallery/ on gh-pages is up to date'
elsif !push
  puts "would commit: #{stat} (run with --push to publish)"
else
  abort 'a GitHub Actions run is in progress (its docs deployment force-pushes gh-pages): try later' if busy_docs_run?
  sha = git('rev-parse', '--short', 'HEAD').strip
  git('commit', '--quiet', '-m', "gallery based on #{sha}", dir: WORK)
  git('push', '--quiet', 'origin', "HEAD:#{BRANCH}", dir: WORK)
  puts "published: #{stat}; https://sarielhp.github.io/FrechetDist.jl/gallery/"
end
git('worktree', 'remove', '--force', WORK)

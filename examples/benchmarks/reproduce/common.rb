# frozen_string_literal: true

require 'digest'
require 'fileutils'
require 'open3'

# Paths and helpers shared by the stages of reproduce.rb.
module Common
  ROOT = File.expand_path('../../..', __dir__)
  BENCH = File.expand_path('..', __dir__) # examples/benchmarks
  RAW = File.join(ROOT, 'raw')                    # downloaded programs and data (ignored by git)
  DOWNLOADS = File.join(RAW, 'downloads')
  BUILD = File.join(RAW, 'build')                 # the compiled drivers
  BKN = File.join(RAW, 'frechet')                 # the C++ code of Bringmann, Künnemann and Nusser
  BKN_DATA = File.join(BKN, 'test_data/benchmark')
  FROG = File.join(RAW, 'frog')                   # the frog benchmark (Conradi, van der Hoog, Rotenberg)
  HIGHER = File.join(ROOT, 'example_higher')
  FRED_PYTHON = File.join(RAW, 'fred-venv/bin/python')
  CHECKSUMS = File.join(__dir__, 'checksums.txt')

  # The environment of every command: no window can open (the desktop may be Wayland or X),
  # and Julia runs on one thread unless a step says otherwise.
  QUIET_ENV = { 'WAYLAND_DISPLAY' => nil, 'DISPLAY' => nil, 'GKSwstype' => '100', 'QT_QPA_PLATFORM' => 'offscreen',
                'JULIA_NUM_THREADS' => '1', 'OMP_NUM_THREADS' => '1' }.freeze

  module_function

  def say(msg) = warn("== #{msg}")

  def rel(path) = path.delete_prefix("#{ROOT}/")

  # Runs a command (an array), echoing it; aborts on failure.
  def sh(*cmd, chdir: ROOT, env: {})
    warn "   $ #{cmd.join(' ')}#{" (in #{rel(chdir)})" unless chdir == ROOT}"
    system(QUIET_ENV.merge(env), *cmd, chdir: chdir) or abort "failed: #{cmd.join(' ')}"
  end

  def ok?(*cmd)
    _out, status = Open3.capture2e(*cmd)
    status.success?
  rescue SystemCallError
    false
  end

  # The digest of a file, or of a directory: SHA-256 of its sorted "sha256  relative path"
  # lines (regular files, without dataset.txt, *.pairs and dot files).
  def digest(path, only = '**/*')
    return Digest::SHA256.file(path).hexdigest if File.file?(path)

    lines = Dir.glob(only, File::FNM_DOTMATCH, base: path).sort.filter_map do |f|
      full = File.join(path, f)
      next if !File.file?(full) || File.basename(f).start_with?('.') || f.end_with?('dataset.txt', '.pairs')

      "#{Digest::SHA256.file(full).hexdigest}  #{f}\n"
    end
    Digest::SHA256.hexdigest(lines.join)
  end

  # { relative path => digest } of checksums.txt.
  def checksums
    File.readlines(CHECKSUMS).reject { |l| l.start_with?('#') || l.strip.empty? }.to_h do |l|
      sum, path = l.chomp.split('  ', 2)
      [path, sum]
    end
  end

  # Checks a prepared input against checksums.txt; aborts on a mismatch, or only warns
  # (strict: false) for data that depend on the version of a tool (ffmpeg's decoders).
  def verify(path, strict: true, only: nil)
    key = only ? "#{rel(path)}/#{only}" : rel(path)
    want = checksums[key] or return warn("   (no checksum for #{key})")
    got = only ? digest(path, only) : digest(path)
    msg = "#{key}: checksum #{got[0, 16]}..., expected #{want[0, 16]}...: not the data of the published runs"
    return strict ? abort(msg) : warn("   WARNING: #{msg}") if got != want

    warn "   #{key}: checksum OK"
  end
end

# frozen_string_literal: true

require_relative 'common'

# The setup stage: checks the system tools, downloads the other programs and the data,
# builds the drivers, converts the data, and checks every converted input against
# checksums.txt. Each part is skipped when its result is already in place; nothing that
# exists is deleted or overwritten.
module Setup
  include Common
  extend Common

  # Downloads: file name in raw/downloads, URL, SHA-256.
  FILES = {
    geolife: ['Geolife Trajectories 1.3.zip',
              'https://download.microsoft.com/download/F/4/8/F4894AA5-FDBC-481E-9285-D5F8C4C4F039/Geolife%20Trajectories%201.3.zip',
              '1107c5ac064d0a23c8d021a8736a77e53abc75b227062e6260342c6a8d86bdb6'],
    sigspatial: ['shortest-sf.tgz', 'http://sfsp.mpi-inf.mpg.de/shortest-sf.tgz',
                 '33d3262ef389e543f1ab7e857814f7bd349895027fe1b7d87841b906efdab793'],
    characters: ['mixoutALL_shifted.mat',
                 'https://archive.ics.uci.edu/ml/machine-learning-databases/character-trajectories/mixoutALL_shifted.mat',
                 '00ab9af03f74167b5ddee9d5f3e7ed3da8df0bc49d2e9c4078c51857fdc13ebe'],
    frog: ['exactFrechetUnleashed-v1.0.zip',
           'https://zenodo.org/api/records/19074030/files/JacobusTheSecond/exactFrechetUnleashed-v1.0.zip/content',
           'e9f2ba04b999ac1c55e4023da1176e1bff6e71dd65f463c625b01bbb5ddb736c'],
    pigeons: ['pigeons_pollonara_2017_csv.zip',
              'https://frechet.xyz/download/right_hemisphere_advantage_in_route_fidelity_in_homing_pigeons__data_from_pollonara_et_al__2017__csv.zip',
              '1cb747115159d89c32cc97595ff823a7ba15387f2ffade066b9d71575c38e61c'],
    # The Movebank download page now serves HTML; this is the CSV it served (Rotics et al. 2018).
    storks: ['storks_rotics_2018_gps.csv',
             'https://frechet.xyz/download/eastern_flyway_spring_migration_of_adult_white_storks__data_from_rotics_et_al__2018__gps.csv',
             '07df7d22d558f87a7a12bf49d1cf23d13c91596ff028d77c488c79aca667baec']
  }.freeze
  # Git repositories: URL, commit, directory.
  REPOS = {
    bkn: ['https://gitlab.mpi-klsb.mpg.de/anusser/frechet_distance.git', '93f8d4467c1f2df7f7bbf643823e05082c0fc700', BKN],
    suite: ['https://github.com/dacin21/discrete-subtrajectory-clustering-test-suite.git',
            '27c497b2e26c66e62084377edb5b45281b72f220', File.join(FROG, 'discrete-subtrajectory-clustering-test-suite')]
  }.freeze
  FRED = 'Fred-Frechet==1.14.5'
  # The C++ codes are built with the same result-neutral flags as the decider comparison
  # (examples/benchmarks/cpp_compare/fd_cpp/build.rb): -O3 for the machine, and no errno
  # from sqrt. BKN as there; CGAL and the exact frog code also with -ffp-contract=off, so
  # that no product is fused into a different rounding.
  BKN_FLAGS = %w[-O3 -march=native -fno-math-errno -DNDEBUG -std=c++11 -DNVERBOSE -fopenmp -DWITH_OPENMP -flto].freeze
  FAST_FLAGS = %w[-O3 -march=native -fno-math-errno -ffp-contract=off].freeze
  BKN_SOURCES = %w[frechet_light.cpp frechet_naive.cpp geometry_basics.cpp filter.cpp orth_range_search.cpp
                   parser.cpp query.cpp times.cpp curve.cpp].freeze
  # The stopping rule of the BKN variant at relative precision 1e-14 (applied to a copy).
  BKN_RULE = "\twhile (max - min >= epsilon) {"
  BKN_RULE14 = "\twhile (max - min >= 1e-14 * min && min < (max + min)/2. && (max + min)/2. < max) {"
  CGAL_HEADER = '/usr/include/CGAL/Frechet_distance.h'

  # System tools: name => [check, how to get it (Debian/Ubuntu package)].
  TOOLS = {
    'git' => [%w[git --version], 'git'], 'curl' => [%w[curl --version], 'curl'],
    'unzip' => [%w[unzip -v], 'unzip'], 'tar' => [%w[tar --version], 'tar'],
    'g++' => [%w[g++ --version], 'g++ (build-essential)'], 'cmake' => [%w[cmake --version], 'cmake'],
    'gmp' => [%w[test -f /usr/include/gmpxx.h], 'libgmp-dev'],
    'python3' => [%w[python3 --version], 'python3'], 'venv' => [%w[python3 -m venv --help], 'python3-venv'],
    'octave' => [%w[octave --version], 'octave'], 'ffmpeg' => [%w[ffmpeg -version], 'ffmpeg'],
    'julia' => [%w[julia --version], 'Julia 1.10 or later (https://julialang.org/downloads/)'],
    'QuickEnv' => [['julia', '--startup-file=no', '-e', 'using QuickEnv'],
                   "the Julia package QuickEnv: julia -e 'using Pkg; Pkg.add(\"QuickEnv\")'"]
  }.freeze

  # The parts of the setup: tools they need, and what they make.
  PARTS = {
    julia_envs: [%w[julia]], bkn: [%w[git g++]], bkn_data: [%w[curl unzip tar python3 octave]],
    cgal: [%w[g++]], frog: [%w[curl unzip g++ gmp]], suite: [%w[git]],
    geolife: [%w[curl unzip python3]], pigeons: [%w[curl unzip julia]], bench_data: [%w[]],
    fred: [%w[python3 venv g++ cmake]], higher_env: [%w[julia QuickEnv]], pems: [%w[]], kth: [%w[unzip ffmpeg]],
    kth_all: [%w[unzip ffmpeg]], hydraulic: [%w[unzip]], mocap: [%w[]], storks: [%w[curl julia]],
    characters: [%w[]]
  }.freeze

  # Data that no benchmark uses, set up by name (`setup webpage`) or with all of them.
  EXTRAS = { 'webpage' => %i[julia_envs bkn bkn_data characters storks geolife pigeons] }.freeze

  module_function

  # The missing tools of the given parts, as "name: how to get it" lines.
  def missing_tools(parts)
    names = parts.flat_map { |p| PARTS.fetch(p).first }.uniq
    names.reject { |n| ok?(*TOOLS.fetch(n).first) }.map { |n| "#{n}: install #{TOOLS[n].last}" }
  end

  def check_tools(parts)
    missing = missing_tools(parts)
    warn 'CGAL (optional, for the CGAL column): not found; install libcgal-dev (6.0 or later)' unless File.exist?(CGAL_HEADER)
    return say('all the tools needed are present') if missing.empty?

    abort "Missing tools; install them and run again:\n  #{missing.join("\n  ")}"
  end

  def run(parts)
    check_tools(parts)
    FileUtils.mkdir_p([DOWNLOADS, BUILD, FROG])
    parts.each do |part|
      say "setup: #{part}"
      send(:"setup_#{part}")
    end
  end

  # A download in raw/downloads, checked against its SHA-256.
  def fetch(key)
    name, url, sha = FILES.fetch(key)
    path = File.join(DOWNLOADS, name)
    unless File.exist?(path)
      sh('curl', '-fL', '--retry', '3', '-o', "#{path}.part", url)
      File.rename("#{path}.part", path)
    end
    got = Digest::SHA256.file(path).hexdigest
    abort "#{rel(path)}: SHA-256 #{got}, expected #{sha} (remove it to download again)" if got != sha
    path
  end

  def clone(key)
    url, commit, dir = REPOS.fetch(key)
    sh('git', 'clone', '--quiet', url, dir) unless Dir.exist?(dir)
    sh('git', '-c', 'advice.detachedHead=false', 'checkout', '--quiet', commit, chdir: dir)
  end

  def setup_julia_envs
    [ROOT, File.join(ROOT, 'examples')].each do |project|
      sh('julia', "--project=#{project}", '-e', 'using Pkg; Pkg.instantiate()')
    end
  end

  # BKN's code, its decider benchmark driver (BKN_FLAGS; README of
  # cpp_compare), and the distance drivers (the same flags) at both stopping rules.
  def setup_bkn
    clone(:bkn)
    src = File.join(BKN, 'src')
    FileUtils.mkdir_p(File.join(BKN, 'build_bench'))
    build_bkn('build_bench/decider_bench', File.join(BENCH, 'cpp_compare/decider_bench.cpp'), BKN_SOURCES)
    build_bkn(File.join(BUILD, 'bkn_dist'), File.join(BENCH, 'frog/bkn_dist.cpp'), BKN_SOURCES)
    copy = File.join(BUILD, 'bkn14/frechet_light.cpp')
    FileUtils.mkdir_p(File.dirname(copy))
    code = File.read(File.join(src, 'frechet_light.cpp'))
    abort 'frechet_light.cpp: the stopping rule to replace is not there once' unless code.scan(BKN_RULE).size == 1
    File.write(copy, code.sub(BKN_RULE, BKN_RULE14))
    others = BKN_SOURCES.drop(1).map { |f| File.join(src, f) }
    build_bkn(File.join(BUILD, 'bkn_dist_rtol14'), File.join(BENCH, 'frog/bkn_dist.cpp'), [copy, *others])
  end

  def build_bkn(out, main, sources)
    paths = sources.map { |f| f.start_with?('/') ? f : "src/#{f}" }
    sh('g++', *BKN_FLAGS, '-Isrc', '-o', out, main, *paths, chdir: BKN)
  end

  # Their data, converted by their scripts unchanged (the part of fetch_and_convert_data.sh
  # after the downloads): characters by octave, sigspatial, and Geolife with the original
  # converter (whose numbering the query files use).
  def setup_bkn_data
    dirs = ['characters/data', 'sigspatial', 'Geolife Trajectories 1.3/data'].map { |d| File.join(BKN_DATA, d) }
    unless File.exist?(File.join(BKN_DATA, 'sigspatial/dataset.txt'))
      started = ['characters', 'sigspatial', 'files', 'Geolife Trajectories 1.3'].select { |d| File.exist?(File.join(BKN_DATA, d)) }
      unless started.empty?
        abort "#{rel(BKN_DATA)}: a previous conversion stopped half way; remove #{started.join(', ')} there and run again"
      end
      %i[geolife sigspatial characters].each { |k| FileUtils.cp(fetch(k), BKN_DATA) }
      script = File.read(File.join(BKN_DATA, 'fetch_and_convert_data.sh'))[/^# extract.*/m]
      sh('bash', '-c', script, chdir: BKN_DATA)
    end
    dirs.each { |d| verify(d) }
  end

  def setup_cgal
    return warn("   #{CGAL_HEADER} not found: the CGAL column is skipped") unless File.exist?(CGAL_HEADER)

    sh('g++', '-std=c++17', *FAST_FLAGS, '-DNDEBUG', '-o', File.join(BUILD, 'cgal_dist'), File.join(BENCH, 'frog/cgal_dist.cpp'),
       '-lgmp', '-lmpfr')
  end

  # The code of Conradi, van der Hoog and Rotenberg (Zenodo 10.5281/zenodo.19074030), and
  # its driver, built with a stub instead of the OpenCV visualizer.
  def setup_frog
    dir = File.join(FROG, 'exactFrechetUnleashed')
    unless Dir.exist?(dir)
      tmp = File.join(FROG, 'unzip')
      sh('unzip', '-q', '-o', fetch(:frog), '-d', tmp)
      File.rename(Dir.glob(File.join(tmp, '*exactFrechetUnleashed*')).first, dir)
      Dir.rmdir(tmp)
    end
    build = File.join(BUILD, 'frog')
    FileUtils.mkdir_p(build)
    FileUtils.cp(Dir.glob(File.join(dir, 'src/*.{h,cpp}')), build)
    FileUtils.cp(%w[FreespaceVisualizer.h frog_driver.cpp].map { |f| File.join(BENCH, 'frog', f) }, build)
    sh('g++', '-std=c++20', *FAST_FLAGS, '-DNDEBUG', '-fopenmp', '-o', File.join(BUILD, 'frog_driver'), 'frog_driver.cpp',
       'geometry_types.cpp', 'FrechetDistance.cpp', 'FrechetSubroutines.cpp', 'HierarchicalSimplification.cpp',
       '-lgmpxx', '-lgmp', chdir: build)
  end

  def setup_suite = clone(:suite)

  # data/geolife: the Geolife zip converted by examples/datasets/geolife_download/
  # geolife_converter.py, which keeps the trajectories that leave Beijing under other
  # names (the curves of the frog benchmark; not the numbering of BKN's query files).
  def setup_geolife
    target = File.join(ROOT, 'data/geolife')
    unless Dir.exist?(target)
      work = File.join(RAW, 'geolife_fd')
      top = File.join(work, 'Geolife Trajectories 1.3')
      abort "#{rel(work)} exists: remove it and run again" if Dir.exist?(work)
      sh('unzip', '-q', fetch(:geolife), '-d', work)
      FileUtils.mkdir_p(File.join(top, 'data'))
      sh('python3', File.join(BENCH, '../datasets/geolife_download/geolife_converter.py'), chdir: top)
      FileUtils.mkdir_p(File.dirname(target))
      File.rename(File.join(top, 'data'), target)
    end
    verify(target)
  end

  # data/pigeons: the Movebank CSV of Pollonara et al. split into curves.
  def setup_pigeons
    movebank('data/pigeons') do
      work = File.join(RAW, 'pigeons')
      sh('unzip', '-q', '-o', fetch(:pigeons), '-x', '__MACOSX/*', '-d', work) if Dir.glob(File.join(work, '*.csv')).empty?
      Dir.glob(File.join(work, '*.csv')).first
    end
  end

  # data/birds: the white storks of Rotics et al. (the web page examples), split the same way.
  def setup_storks = movebank('data/birds') { fetch(:storks) }

  # data/characters: the characters of BKN, converted by their script (setup_bkn_data).
  def setup_characters
    target = File.join(ROOT, 'data/characters')
    FileUtils.cp_r(File.join(BKN_DATA, 'characters/data'), target) unless Dir.exist?(target)
    verify(target)
  end

  # The curves of a Movebank CSV (given by the block) in dir, unless dir exists.
  def movebank(dir)
    target = File.join(ROOT, dir)
    sh('julia', '--project=examples', File.join(BENCH, '../datasets/movebank_splice.jl'), yield, target) unless Dir.exist?(target)
    verify(target)
  end

  def setup_bench_data
    data = File.join(FROG, 'bench_data')
    sh('ruby', File.join(BENCH, 'frog/prep.rb'), data) unless File.exist?(File.join(data, 'berlin.pairs'))
    verify(data)
  end

  def setup_fred
    return if ok?(FRED_PYTHON, '-c', 'import Fred')

    sh('python3', '-m', 'venv', File.dirname(FRED_PYTHON, 2))
    sh(File.join(File.dirname(FRED_PYTHON), 'pip'), 'install', FRED)
  end

  def higher_data(script, dir, strict: true)
    path = File.join(HIGHER, dir)
    sh('ruby', File.join(HIGHER, script)) unless File.exist?(File.join(path, 'index.csv'))
    verify(path, strict: strict)
  end

  # The scripts of example_higher/ activate their environment through QuickEnv.
  def setup_higher_env
    sh('julia', "--project=#{HIGHER}", '-e', 'using Pkg; Pkg.instantiate()')
  end

  def setup_pems = higher_data('prepare_pems.rb', 'data/curves/pems')
  def setup_kth = higher_data('prepare_kth.rb', 'data/curves/kth', strict: false)
  def setup_kth_all = higher_data('prepare_kth_all.rb', 'data/curves/kth_40x30', strict: false)

  # The CMU motion-capture trials of trials.txt, in example_higher/data/.
  def setup_mocap
    sh('ruby', File.join(HIGHER, 'download.rb'))
    verify(File.join(HIGHER, 'data'), only: '*.{amc,asf}')
  end

  def setup_hydraulic
    sh('ruby', File.join(HIGHER, 'download_hydraulic.rb'))
    (1..6).each { |k| verify(File.join(HIGHER, "data/hydraulic/PS#{k}.txt")) }
  end
end

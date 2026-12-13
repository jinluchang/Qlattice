{ stdenv
, lib
, config
, buildPythonPackage
, meson-python
, qlat
, qlat_utils
, qlat_cps
, qlat_grid
, build
, wheel
, git
, which
, rsync
, bash
, time
, mpi
, mpiCheckPhaseHook
, openssh
, qlat-src
, qlat-name ? ""
, cudaSupport ? config.cudaSupport
, cudaPackages ? {}
, nvcc-arch ? "sm_86"
, version ? "current"
}:

let

  # The tree variants pass source directories, which builtins.path copies into
  # the store under the package name.  The '-pypi' variants pass
  # `pkgs.fetchPypi` tarballs instead, and the commands below
  # (`python3 -m build -ns ./qlat-utils`) need unpacked source directories, so
  # unpack each tarball into a directory named after the package: stdenv's
  # default unpack hook copies a directory source to the store-name suffix
  # ('qlat-utils' here), which is the same name builtins.path gives the tree
  # sources.
  src-dir = name: src:
    if builtins.isPath src
    then builtins.path { name = name; path = src; }
    else stdenv.mkDerivation {
      name = name;
      src = src;
      dontBuild = true;
      dontFixup = true;
      installPhase = ''
        mkdir -p $out
        cp -a . $out
      '';
    };

  srcs = [
    (src-dir "qlat-utils" qlat-src.qlat-utils)
    (src-dir "qlat-ref" qlat-src.qlat-ref)
    (src-dir "qlat" qlat-src.qlat)
    (src-dir "qlat-cps" qlat-src.qlat-cps)
    (src-dir "qlat-grid" qlat-src.qlat-grid)
  ];

in (buildPythonPackage.override { stdenv = stdenv; }) rec {

  inherit version srcs;

  pname = "qlat-pypi${qlat-name}";

  pyproject = false;

  sourceRoot = ".";

  enableParallelBuilding = true;

  build-system = [
    qlat
    qlat_cps
    qlat_grid
    build
    wheel
  ];

  nativeBuildInputs = [
    git
    time
    mpi
    mpiCheckPhaseHook
    openssh
    which
    rsync
  ]
  ++ lib.optionals cudaSupport [ cudaPackages.cuda_nvcc ]
  ;

  propagatedBuildInputs = [
  ];

  dependencies = [
    qlat_utils
    qlat
    qlat_cps
    qlat_grid
    meson-python
  ];

  preConfigure = let
    gpu_extra = ''
      pwd
      #
      echo "LD_LIBRARY_PATH=$LD_LIBRARY_PATH"
      #
      echo "CXX=$CXX"
      echo "CXXFLAGS=$CXXFLAGS"
      echo "LDFLAGS=$LDFLAGS"
      #
      echo "MPICXX=$MPICXX"
      echo "OMPI_CXX=$OMPI_CXX"
      #
      export num_proc=$((NIX_BUILD_CORES / 16 + 1))
    '';
    cpu_extra = ''
    '';
    extra = ''
      source ${qlat}/bin/cuda-mpi-qlat.sh echo
    '' + (if cudaSupport then gpu_extra else cpu_extra);
  in extra + ''
    export OMP_NUM_THREADS=2
    #
    export
    echo
    ls -l
    echo
    pwd
    #
    # meson-python builds each sdist from the temporary git repository created
    # below, and `git add .` records everything currently in the source tree.
    # Drop the Python caches a development checkout accumulates first, so
    # __pycache__/*.pyc and .pytest_cache cannot leak into any of the sdists.
    find . -type d \( -name __pycache__ -o -name .pytest_cache \) -prune -exec rm -rf {} +
    find . -type f -name '*.pyc' -delete
    #
    git init
    git config user.email "ljin.luchang@gmail.com"
    git config user.name "Luchang Jin"
    git add .
    git commit -m "everything"
    mkdir qlat-pypi
    python3 -m build -ns -o qlat-pypi ./qlat-utils
    python3 -m build -ns -o qlat-pypi ./qlat-ref
    python3 -m build -ns -o qlat-pypi ./qlat
    python3 -m build -ns -o qlat-pypi ./qlat-cps
    python3 -m build -ns -o qlat-pypi ./qlat-grid
    #
    mkdir -p "$out/share/qlat-pypi"
    rsync -a --delete qlat-pypi "$out/share/"
  '';

  dontBuild = true;
  dontInstall = true;

  postFixup = ''
    mkdir -pv "$out"/share/version
    echo ${version} >"$out"/share/version/${pname}
  '';

}

{ stdenv
, lib
, config
, buildPythonPackage
, qlat
, qlat_utils
, qlat_ref
, qlat_cps
, qlat_grid
, pytestCheckHook
, pytest
, mpiCheckPhaseHook
, mpi
, git
, which
, qlat-src
, qlat-name ? ""
, cudaSupport ? config.cudaSupport
, cudaPackages ? {}
, nvcc-arch ? "sm_86"
, ngpu ? "1"
, version ? "current"
}:

let

  has-repo-tests = qlat-src.repo-root != null;

  # Tests under the top-level `repo-tests/` inspect the whole working tree
  # (package sources, fixtures, examples, docs), so they must run from a full
  # repo-root snapshot rather than a single package src.  Exclude only the
  # large or machine-local directories; the fixture binaries are kept.
  repo-src = if has-repo-tests then builtins.path {
    path = qlat-src.repo-root;
    name = "qlat-repo-src";
    filter = path: _type:
      let
        root = toString qlat-src.repo-root;
        path_s = toString path;
        rel = lib.removePrefix (root + "/") path_s;
        base = baseNameOf path_s;
      in
        if path_s == root then true
        else if rel == "tmp" || rel == "distfiles" then false
        else if base == "__pycache__" || base == ".pytest_cache"
          || base == ".ruff_cache" || base == ".git" then false
        else if lib.hasPrefix "result-py-local" base then false
        else if lib.hasSuffix ".pyc" base || lib.hasSuffix ".pyo" base then false
        else true;
  } else qlat-src.qlat;

in (buildPythonPackage.override { stdenv = stdenv; }) rec {

  pname = "qlat-repo-tests${qlat-name}";

  inherit version;

  src = repo-src;

  # The target is a check-only wrapper around the existing repo source: it
  # installs no Python package and only runs the top-level integration suite
  # against the already-built qlat/qlat_utils/qlat_ref/qlat_cps/qlat_grid
  # packages.  Keeping those packages in `dependencies` (rather than as
  # checkInputs of qlat) avoids any package-check cycle.
  pyproject = false;

  build-system = [
    qlat
    qlat_utils
    qlat_ref
    qlat_cps
    qlat_grid
  ];

  nativeBuildInputs = [
    git
    mpi
    which
  ]
  ++ lib.optionals cudaSupport [ cudaPackages.cuda_nvcc ]
  ;

  propagatedBuildInputs = [
    mpi
  ];

  dependencies = [
    qlat
    qlat_utils
    qlat_ref
    qlat_cps
    qlat_grid
  ];

  nativeCheckInputs = [
    pytestCheckHook
    pytest
    mpiCheckPhaseHook
  ];

  dontUsePytestXdist = true;

  pytestFlags = [
    "-p" "no:cacheprovider"
    "-v"
  ];

  enabledTestPaths = [ "repo-tests" ];

  # The integration tests read the checkout from QLAT_REPO_ROOT/cwd and run
  # CPS/Grid/geometry subprocesses against the installed packages.  Source the
  # qlat environment shim so CXX/MPICXX (including NVCC.py in CUDA builds) and
  # LD_LIBRARY_PATH match the installed library.
  preCheck = ''
    export QLAT_REPO_ROOT="$PWD"
    export NGPU=${toString ngpu}
    source ${qlat}/bin/cuda-mpi-qlat.sh echo
  '';

  dontBuild = true;
  dontInstall = true;

  doCheck = has-repo-tests;

  postFixup = ''
    mkdir -pv "$out"/share/version
    echo ${version} >"$out"/share/version/${pname}
  '';

}

{ stdenv
, config
, lib
, buildPythonPackage
, cython
, meson-python
, meson
, ninja
, pkg-config
, numpy
, psutil
, jax
, jaxlib
, zlib
, eigen
, git
, which
, bash
, autoAddDriverRunpath
# Check-time inputs.  They are declared as plain function arguments (the same
# way qlat_ref.nix does) and are resolved by `python3.pkgs.callPackage` from the
# final top-level package set, so nixpkgs/q-pkgs.nix needs no change; they
# never enter the closure of an environment that installs qlat_utils.
, pytestCheckHook
, pytest
, pytest-xdist
, qlat_ref
, openmp ? null
, qlat-src
, qlat-name ? ""
, cudaSupport ? config.cudaSupport
, cudaSupportInLibs ? false
, cudaPackages ? {}
, nvcc-arch ? "sm_86"
, nixgl ? null
, version ? "current"
}:

let

  pname = "qlat_utils";

  is-linux = lib.lists.elem builtins.currentSystem lib.platforms.linux;

  # The suite lives only in the working tree: the released sdists that the
  # -pypi variants fetch carry no tests/ directory (verified for qlat_utils
  # 1.21), so pytest would exit 5 ("no tests ran") and fail the build.
  # builtins.isPath distinguishes the two sources: a path literal for the tree
  # variants, a fetched store path (a string) for -pypi.
  has-test-suite = builtins.isPath qlat-src.qlat-utils;

in buildPythonPackage.override { stdenv = stdenv; } {

  pname = pname;
  version = version;
  # The variant suffix must NOT be in pname: pythonMetadataCheckPhase resolves
  # the installed dist-info by pname, and only the project name matches it.
  name = "qlat_utils${qlat-name}-${version}";

  pyproject = true;

  src = qlat-src.qlat-utils;

  enableParallelBuilding = true;

  build-system = [
    meson-python
    pkg-config
    cython
    numpy
  ];

  nativeBuildInputs = [
    git
    which
    bash
  ]
  ++ lib.optionals cudaSupport [ cudaPackages.cuda_nvcc ]
  ++ lib.optionals cudaSupport [ nixgl ]
  ;

  propagatedBuildInputs = [
    zlib
    eigen
  ]
  ++ lib.optional stdenv.cc.isClang openmp
  ++ lib.optionals cudaSupport [
    cudaPackages.cccl
    cudaPackages.cuda_cudart
    cudaPackages.cuda_profiler_api
    cudaPackages.libcublas
    cudaPackages.libcufft
  ]
  ++ lib.optionals cudaSupport [ autoAddDriverRunpath ]
  ;

  dependencies = [
    bash
    meson
    ninja
    pkg-config
    cython
    numpy
    psutil
    jax
    jaxlib
  ];

  postPatch = ''
    # The quoted literal '"-j4"' must stay in [tool.meson-python.args] of
    # pyproject.toml, otherwise this substitution silently stops applying and
    # the build falls back to a hard-coded 4-way compile.
    sed -i "s/'-j4'/'-j$NIX_BUILD_CORES'/" pyproject.toml
  '';

  # The tests are a standard-library unittest suite in the source tree (they are
  # not installed into the wheel: qlat_utils/meson.build has no install_sources
  # for tests/), run with pytest + pytest-xdist so the nix check exercises the
  # documented runner instead of a second, differently-configured code path: a
  # pytest-only collection failure cannot hide behind a green unittest run.
  # qlat_ref is a check-time input used by the reference-parity tests -- it is a
  # runtime dependency of nothing here, and it depends on numpy only, so
  # qlat_utils-check -> qlat_ref is acyclic.
  #
  # pytestCheckHook appends pytestCheckPhase to preDistPhases; a non-zero pytest
  # exit fails the build.
  nativeCheckInputs = [
    pytestCheckHook
    pytest
    pytest-xdist
    qlat_ref
  ];

  # The paths and parallel defaults live in [tool.pytest.ini_options] of
  # pyproject.toml (testpaths = ["tests"], addopts = "-n auto --maxprocesses=4
  # --dist loadfile"), so a developer's `cd qlat-utils && python3 -m pytest`
  # needs no flags and the local and nix invocations cannot drift apart.
  #
  # pytest-xdist ships its own nix setup hook that appends
  # `--numprocesses=$NIX_BUILD_CORES` during preInstallCheck.  In the sandbox
  # that is the *host* core count, which lands after the pyproject defaults and
  # would silently override the --maxprocesses cap.  dontUsePytestXdist disables
  # that hook, letting the pyproject settings govern so the nix check is the
  # same command a developer runs.
  dontUsePytestXdist = true;

  # -p no:cacheprovider: never write .pytest_cache into the build directory.
  # -v:                    a failure names the test in the nix log.
  pytestFlags = [
    "-p" "no:cacheprovider"
    "-v"
  ];

  # Only run the check when the suite is actually present (see has-test-suite).
  #
  # NOTE: the switch has to be spelled `doCheck`, not `doInstallCheck`.  nixpkgs'
  # mk-python-derivation.nix lists BOTH names in `excludeDrvArgNames` and then
  # re-derives the phase flag as `doInstallCheck = attrs.doCheck or true`, so a
  # `doInstallCheck` given here is silently discarded (verified: with
  # `doInstallCheck = builtins.isPath ...` the -pypi derivation still evaluated
  # to doInstallCheck = true).  Going through `doCheck` is what reaches the
  # attribute that mk-python-derivation actually reads, and `doInstallCheck` is
  # what stdenv's runPhase checks before running installCheckPhase.
  # Verified: tree variant -> doInstallCheck = true, -pypi -> false.
  doCheck = has-test-suite;

  pythonImportsCheck = [ "qlat_utils" ];

  preConfigure = let
    gl_extra = if nixgl == null
    then ''
      mkdir -pv "$out/bin"
      echo "#!/usr/bin/env bash" >$out/bin/nixgl-qlat.sh
      echo '"$@"' >>$out/bin/nixgl-qlat.sh
    ''
    else ''
      mkdir -pv "$out/bin"
      ls "${nixgl}/bin/nixGL"
      echo "#!/usr/bin/env bash" >$out/bin/cuda-qlat.sh
      echo "# Source nixGL env var" >>$out/bin/cuda-qlat.sh
      echo >>$out/bin/nixgl-qlat.sh
      cat "${nixgl}/bin/nixGL" | grep -v 'exec ' | grep -v '^#!' >>$out/bin/nixgl-qlat.sh
      echo >>$out/bin/nixgl-qlat.sh
      echo '"$@"' >>$out/bin/nixgl-qlat.sh
    '';
    gpu_extra = ''
      pwd
      mkdir -pv "$out/bin"
      #
      cp -pv "${qlat-src.qcore}/bin/NVCC.py" "$out/bin/NVCC.py"
      patchShebangs --build "$out/bin/NVCC.py"
      #
      echo "#!/usr/bin/env bash" >$out/bin/cuda-qlat.sh
      echo "# Source nixGL and NVCC env var" >>$out/bin/cuda-qlat.sh
      echo >>$out/bin/cuda-qlat.sh
      #
      cat >>"$out/bin/cuda-qlat.sh" <<EOF
        #
        source $out/bin/nixgl-qlat.sh :
        #
        # GXX="-w"
        #
        GXX=""
        GXX+=" -Xcudafe '--diag_suppress=20014'"
        GXX+=" -Xcudafe '--diag_suppress=20236'"
        GXX+=" -Xcudafe '--diag_suppress=20012'"
        GXX+=" -Xcudafe '--diag_suppress=20011'"
        GXX+=" -Xcudafe '--diag_suppress=1160'"
        GXX+=" -Xcudafe '--diag_suppress=177'"
        GXX+=" -Xcudafe '--diag_suppress=550'"
        #
        export NVCC_OPTIONS="-std=c++17 -arch=${nvcc-arch} --expt-extended-lambda --expt-relaxed-constexpr -fopenmp -fno-strict-aliasing \$GXX" # -D__DEBUG_VECUTILS__
        export QLAT_CXX="$out/bin/NVCC.py -ccbin c++ \$NVCC_OPTIONS"
        export QLAT_CXXFLAGS="--NVCC-compile -D__QLAT_BARYON_SHARED_SMALL__" # -fPIC
        export QLAT_LDFLAGS="--NVCC-link" # --shared
        #
        export CXX="\$QLAT_CXX"
        export CXXFLAGS="\$QLAT_CXXFLAGS"
        export LDFLAGS="\$QLAT_LDFLAGS"
        #
        export JAX_PLATFORMS="${if cudaSupportInLibs then "cuda" else "cpu"}"
        #
        ${if cudaSupport || !is-linux then "export q_num_mp_processes=0" else ""}
      EOF
      #
      echo >>$out/bin/cuda-qlat.sh
      echo '"$@"' >>$out/bin/cuda-qlat.sh
    '';
    cpu_extra = ''
      mkdir -pv "$out/bin"
      echo "#!/usr/bin/env bash" >$out/bin/cuda-qlat.sh
      cat >>"$out/bin/cuda-qlat.sh" <<EOF
        source $out/bin/nixgl-qlat.sh :
        export JAX_PLATFORMS="${if cudaSupportInLibs then "cuda" else "cpu"}"
        ${if cudaSupport || !is-linux then "export q_num_mp_processes=0" else ""}
      EOF
      #
      echo >>$out/bin/cuda-qlat.sh
      echo '"$@"' >>$out/bin/cuda-qlat.sh
    '';
    extra = if cudaSupport then gpu_extra else cpu_extra;
  in gl_extra + extra + ''
    source $out/bin/cuda-qlat.sh echo
    #
    echo "LD_LIBRARY_PATH=$LD_LIBRARY_PATH"
    echo "CXX=$CXX"
    echo "CXXFLAGS=$CXXFLAGS"
    echo "LDFLAGS=$LDFLAGS"
    #
    echo
    export
    echo
  '';

  preFixup = ''
    # echo
    # echo ldd $out
    # ldd $out/lib/python3*/site-packages/qlat_utils/timer.cpython-*.so
    # echo
    # echo readelf -d $out
    # readelf -d $out/lib/python3*/site-packages/qlat_utils/timer.cpython-*.so
    # echo
  '';

  postFixup = ''
    # echo
    # echo ldd $out
    # ldd $out/lib/python3*/site-packages/qlat_utils/timer.cpython-*.so
    # echo
    # echo readelf -d $out
    # readelf -d $out/lib/python3*/site-packages/qlat_utils/timer.cpython-*.so
    # echo
    mkdir -pv "$out"/share/version
    echo ${version} >"$out"/share/version/${pname}${qlat-name}
  '';

}

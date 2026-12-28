{
  # Path or fetchTarball result to nixpkgs. Auto-detected from `version` if null.
  nixpkgs ? null,
  # NixOS release version string. Used to fetch matching nixpkgs when `nixpkgs` is null.
  version ? null,
  # Number of NVIDIA GPUs as a string. Auto-detected from /dev/nvidia* if null.
  # E.g. "2"
  ngpu ? null,
  # CUDA compute capability string (major.minor). Auto-detected via nvidia-smi if null.
  # E.g. "8.6"
  cudaCapability ? null,
  # Enable CUDA forward compatibility (bool). Defaults to false if null.
  cudaForwardCompat ? null,
  # Use gitee mirrors instead of github (bool). Defaults to false if null.
  use-gitee ? null,
}:

let

  opts = import ./options.nix {
    inherit nixpkgs version ngpu cudaCapability cudaForwardCompat use-gitee;
  };

in let

  inherit (opts) nixpkgs version ngpu cudaCapability cudaForwardCompat use-gitee;
  inherit (opts) options-default mk-options mk-qlat-name;
  inherit (opts) import-nixpkgs import-nixgl;
  inherit (opts) nixpkgs-release;
  inherit (opts) version-pypi;
  inherit (opts) pypi-hash;
  inherit (opts) options-list qlat-name-list qlat-name-list-file-from-str qlat-name-list-file;

  # Per-test wall-clock cap for the examples test packages.  nix-build does not
  # pass arbitrary environment variables into the build sandbox, so read the
  # opt-in variable here at evaluation time and wire it into the derivation
  # instead.  Unset keeps the Makefile default (60m); a slow local GPU run can
  # use e.g. QLAT_EXAMPLE_TEST_TIMEOUT=180m on the nix-build command line.
  example-test-timeout = let
    t = builtins.getEnv "QLAT_EXAMPLE_TEST_TIMEOUT";
  in if t == "" then null else t;

  mk-overlay = options: final-g: prev-g: let
    opts = mk-options options;
    #
    pkgs = prev-g;
    #
    inherit (pkgs) buildEnv buildFHSEnv cudaPackages lib mkShell;
    #
    is-linux = (lib.lists.elem builtins.currentSystem lib.platforms.linux);
    #
    call-pkg = pkgs.callPackage;
    py-call-pkg = python3.pkgs.callPackage;
    #
    qlat-name = mk-qlat-name opts;
    #
    qlat-stdenv = if opts.use-clang
    then pkgs.clangStdenv
    else if opts.use-cuda
    then cudaPackages.backendStdenv
    else pkgs.gccStdenv;
    #
    openmp = if qlat-stdenv.cc.isClang
    then pkgs.llvmPackages.openmp
    else null;
    #
    qlat-eigen = if opts.use-grid-gpt
    then grid-lehner
    else pkgs.eigen;
    #
    # nixos-26.11 ships CUDA 13.5, whose CCCL package installs its headers
    # un-nested at include/<hdr> and then adds `include/cccl -> include` (a
    # self-referential symlink) for downstream CMake.  That alias cannot live in
    # a buildEnv: buildEnv walks the tree recursively
    # (include/cccl/cccl/cccl/...) and either reports conflicting subpaths or
    # fails with ELOOP.  Build a copy of the merged toolkit whose include/cccl
    # is a finite one-level alias instead.  CUDA 12.9 (nixos-26.05) has a real
    # include/cccl directory and does not need this wrapper.
    cuda-merged-13-fixed =
      if !(opts.use-cuda-software && lib.versionAtLeast cudaPackages.cudaMajorMinorVersion "13.0")
      then null
      else pkgs.runCommand "cuda-merged-cccl-alias-fixed" { } ''
        mkdir -p "$out"
        for x in ${cudaPackages.cudatoolkit}/* ${cudaPackages.cudatoolkit}/.[!.]*; do
          [ -e "$x" ] || [ -L "$x" ] || continue
          b=$(basename "$x")
          if [ "$b" = include ]; then
            mkdir -p "$out/include/cccl"
            for y in "$x"/* "$x"/.[!.]*; do
              [ -e "$y" ] || [ -L "$y" ] || continue
              c=$(basename "$y")
              [ "$c" = cccl ] && continue
              ln -s "$y" "$out/include/$c"
              ln -s "../$c" "$out/include/cccl/$c"
            done
          else
            ln -s "$x" "$out/$b"
          fi
        done
      '';
    #
    qlat-cc = {
      cc = qlat-stdenv.cc;
      # cc-c = qlat-stdenv.cc.libc;
      # cc-cc = qlat-stdenv.cc.cc;
      # cc-cc-c = qlat-stdenv.cc.cc.lib;
    }
    //
    { inherit (pkgs) pkg-config; }
    //
    (if opts.use-clang then { inherit openmp; } else {})
    //
    (if opts.use-cuda-software then ({
      cuda_cudart = lib.meta.hiPrio cudaPackages.cuda_cudart;
    }
    // {
      inherit (cudaPackages)
      cuda_nvcc
      cuda_profiler_api
      libcufft
      libcublas
      libnpp
      cudnn
      nccl
      ;
      cudatoolkit = if cuda-merged-13-fixed != null then cuda-merged-13-fixed else cudaPackages.cudatoolkit;
    }
    # For CUDA 13.x cuda_cccl is only an alias for cccl (deprecated attr); the
    # headers it provides are already part of cudatoolkit above, so listing it
    # again would duplicate include/cccl.  Keep it for CUDA 12.x, where it is a
    # separate package and cudatoolkit does not merge its headers.
    // lib.optionalAttrs (!(lib.versionAtLeast cudaPackages.cudaMajorMinorVersion "13.0")) {
      inherit (cudaPackages) cuda_cccl;
    }) else {}
    );
    #
    nvidia_x11_bin = if opts.ngpu == "0" || ! opts.use-cuda-software
    then null
    else pkgs.linuxPackages.nvidia_x11.bin;
    #
    ucx-mt = (pkgs.ucx.overrideAttrs (final: prev: {
      configureFlags = prev.configureFlags ++ [
        "--enable-mt"
      ];
    })).override {
      enableCuda = opts.use-cuda-software;
    };
    ucx-mt-dev = buildEnv {
      name = "ucx-mt-dev";
      paths = [ ucx-mt ];
      extraOutputsToInstall = [ "out" "bin" "dev" "lib" "static" "man" "doc" "info" ];
    };
    mpi = if ! opts.use-ucx && ! opts.use-cuda-software
    then pkgs.mpi
    else if ! opts.use-cuda-software
    then pkgs.mpi.overrideAttrs (final: prev: {
      configureFlags = prev.configureFlags
      ++ lib.optionals opts.use-ucx [ "--with-ucx=${lib.getDev ucx-mt-dev}" ];
    })
    else (pkgs.mpi.overrideAttrs (final: prev: {
      configureFlags = prev.configureFlags
      ++ (let
        cudaSupport = opts.use-cuda-software;
        use-ucx = opts.use-ucx;
      in [
        (lib.withFeatureAs use-ucx "with-ucx" "${lib.getDev ucx-mt-dev}")
        (lib.withFeatureAs cudaSupport "cuda-libdir" "${lib.getLib cudaPackages.cuda_cudart}/lib/stubs")
      ]
      );
      env.NIX_CFLAGS_COMPILE = lib.concatStringsSep " " [
        "-Wno-error=int-conversion"
        "-Wno-error=incompatible-pointer-types"
        "-Wno-error=implicit-function-declaration"
      ];
    })).override {
      cudaSupport = opts.use-cuda-software;
    };
    python3 = pkgs.python3.override {
      packageOverrides = final: prev: rec {
        mpi4py = if ! opts.use-cuda-software
        then prev.mpi4py
        else prev.mpi4py.overridePythonAttrs (py-prev: {
          nativeBuildInputs = (py-prev.nativeBuildInputs or []) ++ [
            qlat-nixgl
            pkgs.which
          ];
          preInstallCheck = ''
            which nixGL
            echo
            echo "run with nixGL"
            echo
            cat $(which nixGL) | grep -v 'exec ' | grep -v '^#!' > nix-gl.sh
            echo
            echo cat nix-gl.sh
            cat nix-gl.sh
            source nix-gl.sh
            echo
            echo $LD_LIBRARY_PATH
          '';
        });
        # jax checks stay off in the cudasupport variant: two upstream "no
        # warning" tests fail on machines with a visible NVIDIA GPU, and the
        # suite takes about 27 min.
        jax = if ! opts.use-cudasupport
        then prev.jax
        else prev.jax.overridePythonAttrs (py-prev: {
          doCheck = false;
        });
        # keras check inputs include jax, so it cannot be enabled while jax's
        # checks are off.
        keras = if ! opts.use-cudasupport
        then prev.keras
        else prev.keras.overridePythonAttrs (py-prev: {
          doCheck = false;
        });
        accelerate = if ! opts.use-cudasupport
        then prev.accelerate
        else prev.accelerate.overridePythonAttrs (py-prev: { });
        # manim 0.20.1 (the version nixos-26.05 ships) is not Pillow-13 clean.
        #
        # Camera.display_image_mobject() allocates the overlay it pastes an
        # ImageMobject into with
        #   Image.fromarray(np.zeros((self.pixel_height, self.pixel_width)),
        #                   mode="RGBA")
        # -- a 2-D float array labelled RGBA. Pillow 13.0.0 rejects that
        # mismatch with ValueError("Invalid mode for data type"), so every
        # ImageMobject scene breaks at runtime, not just the two checkPhase
        # tests that are currently disabled instead of fixed. manim 0.22.1
        # fixed it by allocating the same transparent overlay with
        # Image.new("RGBA", (width, height), (0, 0, 0, 0)); backport that
        # allocation here so the full test suite keeps running.
        #
        # Only manim < 0.22 needs the backport: nixos-26.11 ships manim 0.22.1,
        # whose source already has Image.new(), so the unconditional
        # --replace-fail rewriting above would abort the build there.  Keep the
        # --replace-fail semantics for the releases that still need the fix, so
        # an upstream change cannot silently leave the bug in place.
        # Revisit (drop this override) once nixos-26.05 carries manim >= 0.22.
        manim = prev.manim.overridePythonAttrs (py-prev:
          lib.optionalAttrs (lib.versionOlder py-prev.version "0.22") {
            postPatch = (py-prev.postPatch or "") + ''
              substituteInPlace manim/camera/camera.py \
                --replace-fail 'full_image = Image.fromarray(' 'full_image = Image.new(' \
                --replace-fail \
                  'np.zeros((self.pixel_height, self.pixel_width)),' \
                  $'"RGBA",\n            (self.pixel_width, self.pixel_height),' \
                --replace-fail \
                  '            mode="RGBA",' \
                  '            (0, 0, 0, 0),'
            '';
          });
        gvar = pkgs.python3.pkgs.callPackage ./gvar.nix {};
        # vegas 6.4.1's _random_batch generator is rejected by Cython 3.3
        # ("C struct/union member cannot be a memory view": a memoryview slice
        # cannot live in the generator frame).  patches/vegas-cython-3.3.patch
        # yields zero-copy views of the owning numpy arrays instead of slicing
        # the memoryviews, so it builds with Cython 3.2 and 3.3 alike.
        vegas = (pkgs.python3.pkgs.callPackage ./vegas.nix { gvar = gvar; }).overrideAttrs (o: {
          postPatch = (o.postPatch or "") + ''
            patch -p1 <${./patches/vegas-cython-3.3.patch}
          '';
        });
        lsqfit = pkgs.python3.pkgs.callPackage ./lsqfit.nix { gvar = gvar; vegas = vegas; };
        corrfitter = pkgs.python3.pkgs.callPackage ./corrfitter.nix { lsqfit = lsqfit; gvar = gvar; };
        qcd_ml = pkgs.python3.pkgs.callPackage ./qcd_ml.nix {};
        # diffusers = pkgs.python3.pkgs.callPackage
        # (import "${n-pkgs-src}/pkgs/development/python-modules/diffusers/default.nix") {
        #   jax = jax; diffusers = diffusers;
        # };
        # ollama = pkgs.python3.pkgs.callPackage
        # (import "${n-pkgs-src}/pkgs/development/python-modules/ollama/default.nix") {
        # };
      };
    };
    #
    grid-lehner-c-lime = if opts.use-cps then qio else c-lime;
    #
    nixgl = (import-nixgl { pkgs = pkgs; }).auto.nixGLDefault;
    #
    qlat-nixgl = if opts.use-cuda-software then nixgl else null;
    #
    cuba-quad = if opts.use-cubaquad
    then call-pkg ./cuba-quad.nix { stdenv = qlat-stdenv; }
    else null;
    #
    c-lime = call-pkg ./c-lime.nix { stdenv = qlat-stdenv; };
    qmp = call-pkg ./qmp.nix { stdenv = qlat-stdenv; };
    qio = call-pkg ./qio.nix { stdenv = qlat-stdenv; };
    cps = call-pkg ./cps.nix { stdenv = qlat-stdenv; };
    grid-lehner = call-pkg ./grid-lehner.nix {
      stdenv = qlat-stdenv;
      c-lime = grid-lehner-c-lime;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      cpuinfo-sys = opts.cpuinfo-sys;
    };
    #
    # Version of the packages built from the working tree (../VERSION).
    qlat-version-tree = lib.removePrefix "v" (builtins.replaceStrings [ "\n" ] [ "" ] (builtins.readFile ../VERSION));
    # -pypi variants take all five package sources (qlat-ref included) from the
    # PyPI release, so their derivation version is that release.
    qlat-version = if opts.use-pypi != null then version-pypi else qlat-version-tree;
    #
    version-pypi-git = let
      parts = builtins.split "\\." version-pypi;
      major = builtins.elemAt parts 0;
      minor = builtins.elemAt parts 2;
    in "${major}.${lib.fixedWidthNumber 2 (lib.toInt minor)}";
    #
    git-src = builtins.fetchGit {
      url = if use-gitee then "https://gitee.com/jinluchang/Qlattice" else "https://github.com/jinluchang/Qlattice";
      ref = "refs/tags/v${version-pypi-git}";
    };
    #
    pypi-qlat-utils = pkgs.fetchPypi { pname = "qlat_utils"; version = version-pypi; hash = pypi-hash.qlat_utils; };
    pypi-qlat = pkgs.fetchPypi { pname = "qlat"; version = version-pypi; hash = pypi-hash.qlat; };
    pypi-qlat-grid = pkgs.fetchPypi { pname = "qlat_grid"; version = version-pypi; hash = pypi-hash.qlat_grid; };
    pypi-qlat-cps = pkgs.fetchPypi { pname = "qlat_cps"; version = version-pypi; hash = pypi-hash.qlat_cps; };
    pypi-qlat-ref = pkgs.fetchPypi { pname = "qlat_ref"; version = version-pypi; hash = pypi-hash.qlat_ref; };
    #
    qlat-src = if opts.use-pypi != null
    then {
      qlat-utils = pypi-qlat-utils;
      qlat = pypi-qlat;
      qlat-grid = pypi-qlat-grid;
      qlat-cps = pypi-qlat-cps;
      # qlat-ref is published on PyPI alongside the other four packages. Its
      # first published release is 1.21 (the package was added after the v1.20
      # tag), so the 1.20 release fetched here is the 1.21 package content with
      # only the version changed: it exists precisely to keep the -pypi
      # variant uniformly sourced from PyPI at version-pypi.
      qlat-ref = pypi-qlat-ref;
      examples-cpp = "${git-src}/examples-cpp";
      examples-cpp-grid = "${git-src}/examples-cpp-grid";
      examples-py = "${git-src}/examples-py";
      examples-py-gpt = "${git-src}/examples-py-gpt";
      examples-py-cps = "${git-src}/examples-py-cps";
      docs = "${git-src}/docs";
      qcore = "${git-src}/qcore";
      repo-root = null;
    }
    else {
      qlat-utils = ../qlat-utils;
      qlat = ../qlat;
      qlat-grid = ../qlat-grid;
      qlat-cps = ../qlat-cps;
      qlat-ref = ../qlat-ref;
      examples-cpp = ../examples-cpp;
      examples-cpp-grid = ../examples-cpp-grid;
      examples-py = ../examples-py;
      examples-py-gpt = ../examples-py-gpt;
      examples-py-cps = ../examples-py-cps;
      docs = ../docs;
      qcore = ../qcore;
      repo-root = ../.;
    };
    #
    qlat_utils = py-call-pkg ./qlat_utils.nix {
      stdenv = qlat-stdenv;
      eigen = qlat-eigen;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      cudaSupportInLibs = opts.use-cudasupport;
      nvcc-arch = opts.nvcc-arch;
      nixgl = qlat-nixgl;
      version = qlat-version;
    };
    qlat = py-call-pkg ./qlat.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      version = qlat-version;
    };
    qlat_grid = py-call-pkg ./qlat_grid.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      version = qlat-version;
    };
    qlat_cps = py-call-pkg ./qlat_cps.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      version = qlat-version;
    };
    qlat_ref = py-call-pkg ./qlat_ref.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      # The -pypi source is the PyPI sdist, whose METADATA version is
      # version-pypi; the working-tree source keeps the tree version.  The
      # derivation version must equal the wheel METADATA version or nixpkgs
      # >= 26.11's python-metadata-check-hook.sh fails the build, so use the
      # same version the sources were selected with.
      version = qlat-version;
    };
    gpt-lehner = py-call-pkg ./gpt-lehner.nix {
      stdenv = qlat-stdenv;
      cudaSupport = opts.use-cuda;
    };
    #
    qlat-examples-cpp = py-call-pkg ./qlat-examples-cpp.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda-software;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      version = qlat-version;
    };
    qlat-examples-cpp-grid = py-call-pkg ./qlat-examples-cpp-grid.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda-software;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      version = qlat-version;
    };
    qlat-examples-py = py-call-pkg ./qlat-examples-py.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda-software;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      example-test-timeout = example-test-timeout;
      version = qlat-version;
    };
    qlat-examples-py-gpt = py-call-pkg ./qlat-examples-py-gpt.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda-software;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      example-test-timeout = example-test-timeout;
      version = qlat-version;
    };
    qlat-examples-py-cps = py-call-pkg ./qlat-examples-py-cps.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda-software;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      example-test-timeout = example-test-timeout;
      version = qlat-version;
    };
    qlat-repo-tests = py-call-pkg ./qlat-repo-tests.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      qlat = qlat;
      qlat_utils = qlat_utils;
      qlat_ref = qlat_ref;
      qlat_cps = qlat_cps;
      qlat_grid = qlat_grid;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      ngpu = opts.ngpu;
      version = qlat-version;
    };
    qlat_docs = py-call-pkg ./qlat_docs.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      version = qlat-version;
    };
    qlat_pypipkgs = py-call-pkg ./qlat_pypipkgs.nix {
      stdenv = qlat-stdenv;
      qlat-src = qlat-src;
      cudaSupport = opts.use-cuda;
      nvcc-arch = opts.nvcc-arch;
      version = qlat-version;
    };
    #
    qlat-dep-pkgs = {
      inherit (pkgs) git zlib gsl fftw fftwFloat hdf5-cpp openssl gmp mpfr;
    } // (if opts.use-cuda-software then { inherit qlat-nixgl; } else {});
    #
    qlat-dep-pkgs-extra = if ! opts.use-grid-gpt && ! opts.use-cps then {
      inherit mpi cuba-quad qlat-eigen;
    } else if opts.use-grid-gpt && ! opts.use-cps then {
      inherit mpi cuba-quad qlat-eigen grid-lehner c-lime;
    } else if ! opts.use-grid-gpt && opts.use-cps then {
      inherit mpi cuba-quad qlat-eigen cps qmp qio;
    } else {
      inherit mpi cuba-quad qlat-eigen cps qmp qio grid-lehner;
    };
    qlat-py-pkgs = (if ! opts.use-grid-gpt && ! opts.use-cps then {
      inherit qlat_utils qlat qlat_ref;
    } else if opts.use-grid-gpt && ! opts.use-cps then {
      inherit qlat_utils qlat qlat_grid gpt-lehner qlat_ref;
    } else if ! opts.use-grid-gpt && opts.use-cps then {
      inherit qlat_utils qlat qlat_cps qlat_ref;
    } else {
      inherit qlat_utils qlat qlat_grid qlat_cps gpt-lehner qlat_docs qlat_pypipkgs qlat_ref;
    }) // {
      # Test-runner tooling, not runtime dependencies of the qlat packages.
      # Putting it here makes the in-package pytest suites runnable (and
      # parallel) from qlat-py/qlat-env and from qlat-jhub-py (which includes
      # this set below).
      inherit (python3.pkgs) pytest pytest-xdist;
    };
    qlat-tests-pkgs = (if ! opts.use-grid-gpt && ! opts.use-cps then {
      inherit qlat-examples-cpp qlat-examples-py qlat_ref;
    } else if opts.use-grid-gpt && ! opts.use-cps then {
      inherit qlat-examples-cpp qlat-examples-cpp-grid qlat-examples-py qlat-examples-py-gpt qlat_ref;
    } else if ! opts.use-grid-gpt && opts.use-cps then {
      inherit qlat-examples-cpp qlat-examples-py qlat-examples-py-cps qlat_ref;
    } else {
      inherit qlat-examples-cpp qlat-examples-cpp-grid qlat-examples-py qlat-examples-py-gpt qlat-examples-py-cps qlat_ref;
    }) // lib.optionalAttrs (opts.use-grid-gpt && opts.use-cps && opts.use-pypi == null) {
      inherit qlat-repo-tests;
    };
    #
    qlat-py = python3.withPackages (ps: builtins.attrValues qlat-py-pkgs);
    qlat-pkgs = {
      qlat-py = lib.meta.hiPrio qlat-py;
    }
    // {
      inherit
      qlat-nixgl
      qlat-stdenv
      mpi
      nvidia_x11_bin
      ;
    }
    // qlat-dep-pkgs
    // qlat-dep-pkgs-extra;
    qlat-tests = buildEnv {
      name = "qlat-tests${qlat-name}";
      paths = builtins.attrValues qlat-tests-pkgs;
      extraOutputsToInstall = [ "out" "bin" "dev" "lib" "static" "man" "doc" "info" ];
    };
    qlat-env = buildEnv {
      name = "qlat-env${qlat-name}";
      paths = builtins.attrValues qlat-pkgs;
      extraOutputsToInstall = [ "out" "bin" "dev" "lib" "static" "man" "doc" "info" ];
      # ignoreCollisions = true;
    };
    qlat-sh = mkShell rec {
      name = "qlat-sh${qlat-name}";
      packages = [ qlat-env ];
      inputsFrom = packages;
      buildInputs = builtins.attrValues qlat-cc;
      shellHook = ''
      '';
    };
    qlat-fhs = buildFHSEnv {
      name = "qlat-fhs${qlat-name}";
      targetPkgs = pkgs: [
        qlat-env
      ] ++ builtins.attrValues qlat-cc;
      multiPkgs = pkgs: [
        qlat-env
      ] ++ builtins.attrValues qlat-cc;
      runScript = "bash";
      extraOutputsToInstall = [ "bin" "dev" "lib" "static" "man" "doc" "info" ];
      profile=''
        # PKG_CONFIG_PATH="/usr/lib/pkgconfig:/usr/share/pkgconfig"
      '';
    };
    qlat-jhub-py = python3.withPackages (ps: builtins.attrValues ({
      inherit (ps)
      ipykernel
      pip
      numpy
      scipy
      sympy
      jax
      jaxlib
      gvar
      vegas
      qcd_ml
      lsqfit
      corrfitter
      meson
      ninja
      mpi4py
      openai
      psutil
      cython
      pybind11
      pythran
      poetry-core
      pkgconfig
      meson-python
      scikit-build
      setuptools-scm
      pyproject-metadata
      build
      wheel
      pyproject-hooks
      pep517
      packaging
      tomli
      flit-core
      virtualenv
      h5py
      sentencepiece
      sphinx
      linkify-it-py
      myst-parser
      pytools
      lz4
      soundfile
      pypdf
      pypdfium2
      pymupdf
      pikepdf
      pdfrw
      pdfplumber
      pdf2docx
      pdf2image
      fpdf2
      img2pdf
      reportlab
      pdfminer-six
      awkward
      uproot
      iminuit
      hepunits
      networkx
      joblib
      dask
      tables
      zarr
      tqdm
      pyarrow
      bokeh
      ipython
      mypy
      black
      memory-profiler
      tabulate
      pyyaml
      click
      tiktoken
      playwright
      pycairo
      moderngl
      av
      imageio-ffmpeg
      ffmpeg-python
      librosa
      pydub
      python-pptx
      scikit-image
      moviepy
      manim
      ;
    }
    // (if is-linux then {
      inherit (ps)
      xarray
      weasyprint
      numba
      torch
      flax
      matplotlib
      ipywidgets
      scikit-learn
      accelerate
      jupyter-server-mathjax
      jupyterlab
      jupyterhub
      jupyterhub-systemdspawner
      xformers
      rich
      transformers
      plotly
      seaborn
      pandas
      torchvision
      torchaudio
      tensorboard
      optuna
      datasets
      tokenizers
      safetensors
      # nixpkgs 26.11 marks pyhanko broken on Darwin (OSError: One or more
      # parameters passed to a function were not valid;
      # broken = stdenv.hostPlatform.isDarwin), so keep it Linux-only.
      pyhanko
      ;
    } else {}
    )
    // (if opts.use-cuda-software then {
      inherit (ps)
      pycuda
      bitsandbytes
      diffusers
      ;
    } else {}
    )
    // qlat-py-pkgs
    ));
    qlat-lib-set = ({
      qlat-jhub-py = lib.meta.hiPrio qlat-jhub-py;
      clang-tools = lib.meta.lowPrio pkgs.clang-tools;
    }
    // {
      inherit
      qlat-nixgl
      mpi
      nvidia_x11_bin
      ;
      inherit (pkgs)
      bashInteractive
      bash-completion
      stdenvNoCC
      coreutils
      openssh
      findutils
      ruff
      m4
      git
      gnumake
      zlib
      hwloc
      killall
      wget
      which
      gnugrep
      ripgrep
      rsync
      automake
      autoconf
      gsl
      fftw
      fftwFloat
      openssl
      gnuplot
      twine
      file
      zip
      unzip
      bzip2
      curl
      expat
      jq
      nixfmt
      nixfmt-tree
      sqlite
      icu
      libsodium
      libssh
      nspr
      nss
      zstd
      pdftk
      qpdf
      poppler-utils
      ghostscript
      ;
      pipx = pkgs.pipx;
    } // (if is-linux
    then {
      util-linux = lib.meta.hiPrio pkgs.util-linux;
      inherit (pkgs)
      linux-pam
      fuse3
      pipewire
      cups
      dbus
      acl
      alsa-lib
      at-spi2-atk
      at-spi2-core
      attr
      gdk-pixbuf
      glib
      atk
      gtk3
      pango
      cairo
      libappindicator-gtk3
      libdrm
      libGL
      libglvnd
      libnotify
      libpulseaudio
      libunwind
      libusb1
      libuuid
      libxkbcommon
      mesa
      vulkan-loader
      texliveFull
      fontconfig
      freetype
      wl-clipboard
      xclip
      xsel
      xvfb
      xvfb-run
      ;
    }
    else {}
    )
    // qlat-cc
    // qlat-dep-pkgs
    // qlat-dep-pkgs-extra
    );
    qlat-jhub-env = buildEnv {
      name = "qlat-jhub-env${qlat-name}";
      paths = builtins.attrValues qlat-lib-set;
      extraOutputsToInstall = [ "out" "bin" "dev" "lib" "static" "man" "doc" "info" ];
      # ignoreCollisions = true;
      postBuild = ''
        cat >$out/bin/setenv-qlat.sh <<EOF
          # Set up environment variables for qlat
          export PATH="$out/bin\''${PATH:+:\$PATH}"
          export LD_LIBRARY_PATH="$out/lib:$out/lib64\''${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
          export LIBRARY_PATH="$out/lib:$out/lib64\''${LIBRARY_PATH:+:\$LIBRARY_PATH}"
          export CPATH="$out/include\''${CPATH:+:\$CPATH}"
          export PKG_CONFIG_PATH="$out/lib/pkgconfig\''${PKG_CONFIG_PATH:+:\$PKG_CONFIG_PATH}"
          #
          source $out/bin/cuda-mpi-qlat.sh :
          #
          "\$@"
        EOF
      '';
    };
    qlat-jhub-sh = mkShell rec {
      name = "qlat-jhub-sh${qlat-name}";
      packages = [ qlat-jhub-env ];
      inputsFrom = packages;
      buildInputs = builtins.attrValues qlat-cc;
      shellHook = ''
      '';
    };
    qlat-jhub-fhs = buildFHSEnv {
      name = "qlat-jhub-fhs${qlat-name}";
      targetPkgs = pkgs: [
        qlat-jhub-env
      ] ++ builtins.attrValues qlat-cc;
      multiPkgs = pkgs: [
        qlat-jhub-env
      ] ++ builtins.attrValues qlat-cc;
      runScript = "bash";
      extraOutputsToInstall = [ "bin" "dev" "lib" "static" "man" "doc" "info" ];
      profile=''
        # PKG_CONFIG_PATH="/usr/lib/pkgconfig:/usr/share/pkgconfig"
      '';
    };
    #
    q-pkgs = {
      inherit qlat-py qlat-env qlat-sh qlat-fhs;
      inherit qlat-jhub-py qlat-jhub-env qlat-jhub-sh qlat-jhub-fhs;
      inherit qlat-tests;
    };
    #
  in {
    inherit qlat-name;
    inherit use-gitee;
    inherit qlat-nixgl qlat-stdenv;
    inherit python3 mpi openmp ucx-mt ucx-mt-dev;
    inherit c-lime qmp qio cps cuba-quad grid-lehner gpt-lehner;
    inherit qlat-src qlat-version;
    inherit qlat_utils qlat qlat_grid qlat_cps qlat_ref;
    inherit qlat-examples-cpp qlat-examples-cpp-grid qlat-examples-py qlat-examples-py-gpt qlat-examples-py-cps;
    inherit qlat-repo-tests;
    inherit qlat_docs qlat_pypipkgs;
    inherit qlat-py qlat-tests qlat-env qlat-sh qlat-fhs;
    inherit qlat-jhub-py qlat-jhub-env qlat-jhub-sh qlat-jhub-fhs;
    inherit qlat-pkgs q-pkgs;
    inherit qlat-lib-set;
    qlat-options = opts;
    qlat-use-pypi = opts.use-pypi;
    # nixpkgs 26.11 ships llama-cpp 1.0.0, whose ctest suite has two cases that
    # fail in the q-pkgs environments:
    # - "test-llama-context" does not finish inside the ctest timeout when the
    #   library is built with CUDA support in the GPU-less nix build sandbox
    #   (the cudasupport variant turns config.cudaSupport on for the whole
    #   package set).
    # - "test-quant-type-selection" fails on Darwin arm64: its quantized-type
    #   snapshot expectations disagree on that platform (10/11 models pass and
    #   Qwen3.6-27B reports only 13/33 ftype sections, e.g. expected mxfp4, got
    #   q8_0).
    # llama-cpp is not used by qlat/Grid/GPT or MPI; it reaches these
    # environments only through ffmpeg-full -> whisper-cpp (the JupyterHub ML
    # stack), so skip just those cases and keep the rest of the suite running.
    # Linux without cudaSupport still runs the entire upstream suite.
    llama-cpp = if opts.use-cudasupport || pkgs.stdenv.hostPlatform.isDarwin
    then pkgs.llama-cpp.overrideAttrs (drv-final: drv-prev: {
      disabledTests = (drv-prev.disabledTests or [])
      ++ lib.optionals opts.use-cudasupport [ "test-llama-context" ]
      ++ lib.optionals pkgs.stdenv.hostPlatform.isDarwin [ "test-quant-type-selection" ];
    })
    else pkgs.llama-cpp;
  };

  mk-q-pkgs = options: let
    opts = mk-options options;
    qlat-name = mk-qlat-name opts;
    pkgs = import-nixpkgs {
      config = {
        allowUnfree = opts.use-cuda-software;
        cudaSupport = opts.use-cudasupport;
        ${if opts.use-cudasupport then "cudaCapabilities" else null} = opts.cudaCapabilities;
        ${if opts.use-cudasupport then "cudaForwardCompat" else null} = opts.cudaForwardCompat;
      };
      overlays = [
        (mk-overlay opts)
      ];
    };
  in {
    "qlat-pkgs${qlat-name}" = pkgs.qlat-pkgs;
    "q-pkgs${qlat-name}" = pkgs.q-pkgs;
    "pkgs${qlat-name}" = pkgs;
    #
    "qlat-env${qlat-name}" = pkgs.qlat-env;
    "qlat-tests${qlat-name}" = pkgs.qlat-tests;
  };

  q-pkgs-list = builtins.map mk-q-pkgs options-list;

  all-q-pkgs = builtins.foldl' (s: v: s // v) {} q-pkgs-list;

  all-qlat-env = builtins.listToAttrs (builtins.map (v: {
    name = "qlat-env${v}";
    value = all-q-pkgs."qlat-env${v}";
  }) qlat-name-list);

  all-qlat-tests = builtins.listToAttrs (builtins.map (v: {
    name = "qlat-tests${v}";
    value = all-q-pkgs."qlat-tests${v}";
  }) qlat-name-list);

  q-pkgs = all-q-pkgs // {
    inherit mk-q-pkgs;
    inherit mk-overlay;
    inherit options-list qlat-name-list qlat-name-list-file-from-str;
    inherit qlat-name-list-file;
    inherit all-qlat-env all-qlat-tests;
    inherit options-default;
    inherit mk-options mk-qlat-name;
    inherit nixpkgs version ngpu cudaCapability cudaForwardCompat use-gitee;
  };

in builtins.deepSeq [
  nixpkgs-release
  options-default
  qlat-name-list
  qlat-name-list-file-from-str
] q-pkgs

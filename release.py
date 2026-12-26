#!/usr/bin/env python3
"""
Qlattice Release Automation Script.\n
A single-file Python script that automates the entire Qlattice release procedure.
Uses only Python standard library (no external dependencies).\n
    The release process consists of 10 sequential steps:
    1. Environment checks (VERSION file exists, git root, clean worktree)
    2. Build-pull loop (build tarballs, verify artifacts, pull github master and rebuild if needed)
    3. Tag the current commit with the version from VERSION file
    4. Push commit and tags to github (canonical) and gitee (mirror)
    5. Create GitHub Release from the tag
    6. Upload built packages to PyPI and wait until PyPI serves all five versions
    7. Bump version in VERSION file, update-sources.sh, and nix config
       (version-pypi and the fetchPypi sdist hashes read from the published
       PyPI sdists)
    8. Commit the version bump changes
    9. Verify new build compiles successfully
    10. Push the version bump to github and gitee\n
All steps use hard-fail error handling: any failure causes the script to exit
with a non-zero status. The script is fully automated with no interactive prompts.\n
Usage:
    python3 release.py                  # run the full release
    python3 release.py --update-pypi-pins [--version-pypi X.Y]
                       [--options-file PATH] [--dry-run] [--timeout SECONDS]
    # the second form refreshes only the pypi-hash pins in nixpkgs/options.nix
    # from the published PyPI sdists; it never tags, uploads, builds or commits\n
Requirements:
    - Script must be run from the project root (same directory as VERSION file)
    - Git working tree must be clean (no uncommitted changes)
    - ./VERSION file must exist and contain version string (e.g., "v0.90")
    - Remote "github" (canonical, push access required) and "gitee" (mirror)
      must be configured; the local "origin" (a fork) is never pushed to
    - Build dependencies: nix, twine, git
    - PyPI credentials configured via ~/.pypirc or environment variables\n
Environment variables:
    - RELEASE_PYPI_WAIT_TIMEOUT: total seconds to wait after the upload for PyPI
      to serve the uploaded sdists (default 1800 = 30 minutes).  The script
      polls the PyPI JSON API with exponential backoff (5 s, doubling, capped
      at 120 s), re-running the idempotent `twine upload --skip-existing` for
       still-missing sdists at most 3 times (the first retry no sooner than
      60 s after the upload), and fails before the VERSION bump / post-upload
      rebuild when the timeout expires.  --timeout overrides this for the
      --update-pypi-pins mode.\n
Design goals:
    - Prevent releasing from wrong directory or with uncommitted changes
    - Handle race conditions where remote commits arrive during 15-40 min build
    - Mark release commit with git tag for traceability
    - Retry unreliable gitee pushes up to 3 times with 30s delays
    - Safe re-runs via twine --skip-existing
    - Wait for PyPI to serve the uploaded sdists (with backoff and idempotent
      upload retries)
"""

import argparse
import base64
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import traceback
import urllib.error
import urllib.request
from pathlib import Path

# Global constant: repository root, i.e. the directory holding this script
PROJECT_ROOT = Path(__file__).resolve().parent

# Global constant: the "default" group out links, relative to the build base.
# build-many-qlat-pkgs.py writes <base>/nix/<group>/result* under
# '$HOME/qlat-build' or, when '$HOME' is not writable, under
# '<repo>/tmp/qlat-build'.
CORE_RESULT_REL_DIR = Path("qlat-build") / "nix" / "default"

# Global constant: store path suffix of the default qlat env, the build output
# that carries the PyPI sdists in share/qlat-pypi.  The "-pypi" variant env has
# a different suffix and is not the release artifact.
CORE_ENV_STORE_SUFFIX = "-qlat-env"

# Global constant: directory inside the build result holding the PyPI artifacts
PYPI_DIR = "qlat-pypi"

# Global constant: the PyPI sdists this release publishes, in upload order.
# The names are the distribution names normalized the way meson-python names
# the sdist files (``name-<version>.tar.gz``).  qlat-ref is the fifth package:
# it is listed explicitly so a build that silently stops producing it fails the
# release instead of uploading an incomplete package set and reporting success.
# This is also the key order of the generated 'pypi-hash' block, so the file
# names, the upload order and the nix attribute names live in one place.
EXPECTED_PACKAGES = (
    "qlat_utils",
    "qlat_ref",
    "qlat",
    "qlat_grid",
    "qlat_cps",
)

# Global constant: the nixpkgs/options.nix attribute set that pins the fetchPypi
# sdist hashes.  The nix patch switches every '-pypi' source to
# ``pkgs.fetchPypi { pname = "<dist>"; version = version-pypi;
# hash = pypi-hash.<dist>; }`` and options.nix carries the generated block that
# step 7 rewrites from the sha256 digests PyPI publishes for the released
# sdists, cross-checked against the locally built files, so every release pins
# the exact files it uploaded.  The binding line, its indentation and the
# closing '};' are kept; only the body between them is generated.
PYPI_HASH_BLOCK_COMMENT = (
    "# Generated by release.py when bumping the version; do not edit by hand."
)

# Global constant: regex for the whole 'pypi-hash = { ... };' block, i.e. from
# its binding line through the closing line at the same indentation.  The
# rewrite replaces the body and raises when the block is missing or duplicated:
# an older options.nix must fail the release loudly instead of silently
# releasing with unpinned (or stale) sdist hashes.
PYPI_HASH_BLOCK_RE = re.compile(
    r"(?m)^(?P<indent>[ \t]*)pypi-hash = \{[ \t]*\n"
    r".*?"
    r"^(?P=indent)\};[ \t]*(?P<eol>\n?)",
    re.DOTALL,
)

# Global constant: the 'version-pypi = "X.Y";' assignment in nixpkgs/options.nix
PYPI_VERSION_RE = re.compile(r'(?m)^[ \t]*version-pypi\s*=\s*"([^"]+)";[ \t]*$')

# Global constant: PyPI JSON API for one project (404 until a brand-new project exists)
PYPI_JSON_URL = "https://pypi.org/pypi/{project}/json"

# Global constant: User-Agent sent with the PyPI availability requests
PYPI_USER_AGENT = "qlat-release.py"

# Global constant: legacy PyPI sdist alias URL, i.e. the unhashed URL the
# '-pypi' nix derivations fetch.  nixpkgs/q-pkgs.nix uses ``pkgs.fetchPypi``
# with the pypi-hash pins, and its download URL is this
# '<base>/<dist>/<dist>-<version>.tar.gz' alias -- NOT the canonical hashed URL
# the JSON API lists.  The alias can lag the upload by seconds (the v1.22
# release aborted on such a 404), so the readiness gate polls it too.
# Every package this release publishes starts with 'q', which is the first path
# component of the alias.
LEGACY_PYPI_SDIST_URL = (
    "https://files.pythonhosted.org/packages/source/q/{dist}/{filename}"
)

# Global constant: environment variable overriding the total PyPI wait timeout
PYPI_WAIT_TIMEOUT_ENV = "RELEASE_PYPI_WAIT_TIMEOUT"

# Global constant: default total wait for PyPI availability (30 minutes)
DEFAULT_PYPI_WAIT_TIMEOUT = 1800.0

# Global constant: PyPI availability polling backoff (seconds)
PYPI_WAIT_INITIAL_DELAY = 5.0
PYPI_WAIT_BACKOFF_FACTOR = 2.0
PYPI_WAIT_MAX_DELAY = 120.0

# Global constant: re-run the idempotent upload after this many failed polls,
# at most this many times while waiting (in addition to the initial upload),
# and never sooner than the minimum elapsed time (PyPI needs a moment first)
PYPI_UPLOAD_RETRY_AFTER_POLLS = 3
PYPI_UPLOAD_RETRY_MAX = 3
PYPI_UPLOAD_RETRY_MIN_ELAPSED = 60.0

# Global constant: transient `twine upload` failures are retried with backoff
PYPI_UPLOAD_ATTEMPTS = 3
PYPI_UPLOAD_RETRY_DELAY = 30.0
PYPI_UPLOAD_RETRY_MAX_DELAY = 120.0

# Global constant: per-request timeout for the PyPI HTTP requests (seconds)
PYPI_HTTP_TIMEOUT = 30.0

# Global constant: substrings that mark a `twine upload` failure as permanent
# (bad credentials, bad metadata); everything else is retried as transient
PERMANENT_UPLOAD_ERROR_MARKERS = (
    "http 400",
    "http 401",
    "http 403",
    "400 bad request",
    "401 unauthorized",
    "403 forbidden",
    "unauthorized",
    "forbidden",
    "invalid or non-existent authentication",
    "invalid authentication",
    "authentication failed",
    "invalidapikey",
    "twineexception",
    "invalidurlerror",
    "invalid distribution",
    "metadata is missing",
    "metadata is invalid",
)

# Global constant: command that builds the default group into its out links
BUILD_CORE_CMD = [
    "./nixpkgs/build-many-qlat-pkgs.py",
    "--group",
    "default",
    "-j",
    "4",
    "--cores",
    "16",
]

# Global constant: tree sourced (no '-pypi') variant of BUILD_CORE_CMD.  Step 9
# runs it before the PyPI sourced build, so that a source tree regression is
# distinguished from a PyPI propagation failure; it is build cache warm after
# step 2 because it builds the same env from the working tree.
BUILD_CORE_TREE_CMD = [
    "./nixpkgs/build-many-qlat-pkgs.py",
    "--group",
    "default",
    "--qlat-name-list",
    '[""]',
    "-j",
    "4",
    "--cores",
    "16",
]

# Global constant: step 9 build retry policy.  Step 9 runs after the tag, the
# GitHub release and the PyPI upload became public and irreversible, so a
# transient build failure is retried instead of aborting the release.
BUILD_RETRY_ATTEMPTS = 3
BUILD_RETRY_DELAYS = (60.0, 120.0)

def get_core_result_dirs():
    """Return the directories that may hold the default group result links.\n
    build-many-qlat-pkgs.py writes the out links to
    '$HOME/qlat-build/nix/<group>/result*' and falls back to
    '<repo>/tmp/qlat-build/nix/<group>/result*' when '$HOME' is not writable.
    """
    return [
        Path.home() / CORE_RESULT_REL_DIR,
        PROJECT_ROOT / "tmp" / CORE_RESULT_REL_DIR,
    ]

def inspect_core_result_link(link):
    """Return (target, reason) describing a candidate default group result link.\n
    `reason` is None when the link is usable, i.e. it resolves to a qlat env
    store path with a 'share/qlat-pypi' directory; otherwise it is a short
    explanation used by the error message.
    """
    if not link.is_symlink():
        return None, "not a symlink"
    #
    try:
        target = link.resolve()
    except (OSError, RuntimeError) as e:
        return None, f"cannot resolve the symlink: {e}"
    #
    if not target.exists():
        return target, f"store path does not exist: {target}"
    if not target.name.endswith(CORE_ENV_STORE_SUFFIX):
        return target, f"store path is not a '{CORE_ENV_STORE_SUFFIX}' env"
    if not (target / "share" / PYPI_DIR).is_dir():
        return target, f"store path has no 'share/{PYPI_DIR}' directory"
    return target, None

def get_core_result_link_mtimes(base_dirs=None):
    """Return {link: lstat mtime} for every usable default group env result link.\n
    ``nix-build`` only rewrites an out link whose store path changed, so a build
    that reuses everything leaves the link and its mtime untouched.  Capturing
    this mapping before a build is what makes "the link was updated by the
    build" checkable afterwards.
    """
    if base_dirs is None:
        base_dirs = get_core_result_dirs()
    #
    mtimes = {}
    for base_dir in base_dirs:
        for link in sorted(base_dir.glob("result*")):
            _, reason = inspect_core_result_link(link)
            if reason is not None:
                continue
            mtimes[link] = link.lstat().st_mtime
    return mtimes

def find_core_result_link(base_dirs=None):
    """Return the newest usable default group env result link, or None.\n
    Every 'result*' link whose store path is the qlat env with
    'share/qlat-pypi' is a candidate; the newest one wins so a stale extra link
    left behind by an older build is not selected.
    """
    mtimes = get_core_result_link_mtimes(base_dirs)
    if not mtimes:
        return None
    return max(mtimes, key=lambda link: mtimes[link])

def resolve_core_result_link(base_dirs=None):
    """Return the default group env result link, exiting with an actionable error.\n
    Every candidate link is listed with the reason it was rejected, so a build
    layout change or a missing build is easy to diagnose.
    """
    if base_dirs is None:
        base_dirs = get_core_result_dirs()
    result_link = find_core_result_link(base_dirs)
    if result_link is not None:
        return result_link
    #
    print("ERROR: cannot find the default group build result link.")
    print(
        "ERROR: expected a 'result*' symlink whose store path is a "
        f"'{CORE_ENV_STORE_SUFFIX}' env with 'share/{PYPI_DIR}', scanned:"
    )
    for base_dir in base_dirs:
        print(f"    {base_dir}")
        links = sorted(base_dir.glob("result*"))
        if not links:
            print("        (no result* links)")
        for link in links:
            target, reason = inspect_core_result_link(link)
            shown_target = "?" if target is None else target
            print(f"        {link} -> {shown_target} [{reason or 'usable'}]")
    print(
        "ERROR: run ./nixpkgs/build-many-qlat-pkgs.py --group default first, or "
        "check that the build wrote its out links to one of the directories above."
    )
    sys.exit(1)

def get_sdist_version() -> str:
    """Return the VERSION file content without the leading "v".\n
    The sdist file names use the package version, i.e. ``qlat_ref-1.21.tar.gz``
    for the tag ``v1.21``.
    """
    version = Path("VERSION").read_text().strip()
    return version[1:] if version.startswith("v") else version

def get_expected_sdists(result_link=None):
    """Return the expected sdist paths, in upload order.\n
    The list is explicit (EXPECTED_PACKAGES), not a glob: a missing package must
    be a hard error, and qlat-ref must be published together with the others.
    """
    version = get_sdist_version()
    if result_link is None:
        result_link = resolve_core_result_link()
    pypi_dir = result_link / "share" / PYPI_DIR
    return [pypi_dir / f"{name}-{version}.tar.gz" for name in EXPECTED_PACKAGES]

def check_expected_sdists(result_link=None) -> None:
    """Exit with a clear message unless every expected sdist exists.\n
    Also reports sdists present in the directory but not in EXPECTED_PACKAGES,
    since an unexpected name means the packaging changed under the release.
    """
    if result_link is None:
        result_link = resolve_core_result_link()
    expected = get_expected_sdists(result_link)
    missing = [path for path in expected if not path.exists()]
    if missing:
        print("ERROR: Expected PyPI sdists are missing:")
        for path in missing:
            print(f"    {path}")
        print(
            f"ERROR: expected {len(expected)} sdists for version "
            f"{get_sdist_version()}: {', '.join(EXPECTED_PACKAGES)}"
        )
        sys.exit(1)
    unexpected = sorted(
        path for path in expected[0].parent.glob("qlat*.tar.gz") if path not in expected
    )
    if unexpected:
        print("WARNING: Unexpected PyPI sdists found (not uploaded):")
        for path in unexpected:
            print(f"    {path}")

def print_step(n: int, description: str) -> None:
    """Print step number and description for user feedback."""
    print(f"Step {n}: {description}")

def check_environment() -> None:
    """Step 1: Verify the environment is suitable for release.\n
    Checks:
        - VERSION file exists at project root
        - Script is running from git repository root
        - Working tree is clean (no uncommitted changes)
        - Required remotes (github, gitee) are configured\n
    Exits with error message if any check fails.
    """
    print_step(
        1, "Environment sanity checks: VERSION existence, git root, and clean worktree"
    )
    version_path = Path("VERSION")
    if not version_path.exists():
        print("ERROR: VERSION file does not exist at project root.")
        sys.exit(1)
    #
    try:
        toplevel = subprocess.run(
            ["git", "rev-parse", "--show-toplevel"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        ).stdout.strip()
    except subprocess.CalledProcessError as e:
        print(f"ERROR: git rev-parse failed: {e}")
        sys.exit(1)
    #
    script_parent = str(Path(__file__).resolve().parent)
    if toplevel != script_parent:
        print(
            f"ERROR: git top-level '{toplevel}' does not match script dir '{script_parent}'"
        )
        sys.exit(1)
    #
    status = subprocess.run(
        ["git", "status", "--porcelain"], stdout=subprocess.PIPE, text=True
    ).stdout.strip()
    if status:
        print(
            "ERROR: Working tree is not clean. Commit or stash changes before proceeding."
        )
        sys.exit(1)
    #
    # Verify required remotes exist
    remotes = subprocess.run(
        ["git", "remote"], stdout=subprocess.PIPE, text=True
    ).stdout.split()
    for required in ["github", "gitee"]:
        if required not in remotes:
            print(f"ERROR: Required remote '{required}' not configured.")
            sys.exit(1)
    #
    print("Environment checks passed.")

def build_pull_loop() -> None:
    """Step 2: Build tarballs with pull-to-rebuild loop.\n
    Runs the build script, resolves and verifies the env result link it
    wrote, then pulls the canonical 'master' branch from the github remote with
    --rebase.
    If new commits arrived during the build, rebuilds to include them.
    Repeats until no new commits are pulled (converges to stable state).\n
    This handles the race condition where someone pushes to the repo during
    the 15-40 minute build — ensures the release always contains the latest code.\n
    Exits on build failure, missing artifacts, or a pull failure; an interrupted
    rebase is aborted so the worktree is left usable.
    """
    print_step(2, "Build loop: build tarballs, verify, pull and re-build on updates")
    while True:
        # Record the result link and its ltime before build (lstat to get the
        # symlink's own mtime, not the target's)
        result_link_before = find_core_result_link()
        mtime_before = (
            result_link_before.lstat().st_mtime if result_link_before is not None else 0
        )
        #
        # Step A: build
        try:
            subprocess.run(BUILD_CORE_CMD, check=True)
        except subprocess.CalledProcessError:
            print("ERROR: Build script failed.")
            sys.exit(1)
        #
        # Step B: locate the env result link the build wrote and verify it
        result_link = resolve_core_result_link()
        target = result_link.resolve()
        if not target.exists():
            print(f"ERROR: {result_link} symlink target {target} does not exist.")
            sys.exit(1)
        mtime_after = result_link.lstat().st_mtime
        if mtime_after == mtime_before:
            print(
                f"ERROR: {result_link} was not updated by build script (stale symlink)."
            )
            sys.exit(1)
        #
        # Step C: verify artifacts exist
        tar_pattern = str(result_link / "share" / PYPI_DIR / "qlat*.tar.gz")
        tarballs = glob.glob(tar_pattern)
        if not tarballs:
            print(f"ERROR: Build artifacts not found matching {tar_pattern}")
            sys.exit(1)
        # Explicit list + ordering: qlat-ref must be in the release too.
        check_expected_sdists(result_link)
        #
        # Step D: record HEAD and pull
        head_before = subprocess.run(
            ["git", "rev-parse", "HEAD"], stdout=subprocess.PIPE, text=True
        ).stdout.strip()
        pull = subprocess.run(
            ["git", "pull", "--rebase", "github", "master"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        pull_output = (pull.stdout or "").strip()
        if pull.returncode != 0:
            print("ERROR: git pull --rebase github master failed.")
            # Print git's own output so the cause (auth, diverged branch,
            # conflict, ...) is visible instead of being swallowed.
            if pull_output:
                print(pull_output)
            # Never leave an interrupted rebase behind: abort it so the next
            # run starts from the original branch state.
            abort = subprocess.run(
                ["git", "rebase", "--abort"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if abort.returncode == 0:
                print("Aborted the interrupted rebase.")
            if "conflict" in pull_output.lower():
                print("ERROR: Rebase conflict during git pull. Aborting release.")
            else:
                print("ERROR: git pull failed. Aborting release.")
            sys.exit(1)
        #
        head_after = subprocess.run(
            ["git", "rev-parse", "HEAD"], stdout=subprocess.PIPE, text=True
        ).stdout.strip()
        if head_after != head_before:
            # New commits were pulled; re-run build
            continue
        else:
            # No updates from remote; finish loop
            break
    print("Build loop completed.")

def tag_version() -> None:
    """Step 3: Create a git tag for the current version.\n
    Reads version from VERSION file and creates a git tag.
    Fails fast if the tag already exists to prevent accidental overwrites.
    """
    print_step(3, "Tag version from VERSION file")
    version = Path("VERSION").read_text().strip()
    if not version:
        print("ERROR: VERSION file is empty.")
        sys.exit(1)
    # Ensure the tag doesn't already exist
    existing = subprocess.run(
        ["git", "tag", "--list", version], stdout=subprocess.PIPE, text=True
    ).stdout.strip()
    if existing:
        print(f"ERROR: tag {version} already exists — delete it or bump VERSION")
        sys.exit(1)
    subprocess.run(["git", "tag", version], check=True)
    print(f"Tagged {version}.")

def push_contents_and_tags() -> None:
    """Step 4: Push commit and tags to both remotes.\n
    Pushes branch contents and git tags to github (canonical) and gitee
    (mirror); the local origin remote (a fork) is never pushed to.  Includes
    retry logic for gitee which can be unreliable:
        - Up to 3 attempts per push operation
        - 30 second sleep between attempts
    """
    print_step(4, "Push contents and tags to remotes (github, gitee)")
    subprocess.run(["git", "push", "github"], check=True)
    subprocess.run(["git", "push", "github", "--tags"], check=True)
    #
    # Push to gitee with retries
    for remote in ["gitee"]:
        ok = False
        for attempt in range(3):
            res = subprocess.run(
                ["git", "push", remote],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if res.returncode == 0:
                ok = True
                break
            time.sleep(30)
        if not ok:
            print(f"ERROR: git push {remote} failed after retries.")
            sys.exit(1)
    #
    # Push tags to gitee as well
    for remote in ["gitee"]:
        ok = False
        for attempt in range(3):
            res = subprocess.run(
                ["git", "push", remote, "--tags"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if res.returncode == 0:
                ok = True
                break
            time.sleep(30)
        if not ok:
            print(f"ERROR: git push {remote} --tags failed after retries.")
            sys.exit(1)
    #
    print("Pushes to github and gitee completed.")

def get_github_repo() -> str:
    """Return the GitHub repository ("owner/repo") of the ``github`` remote.\n
    The release pushes only to the canonical ``github`` remote, so the GitHub
    Release must be created on that same repository.  Reading the remote URL
    instead of hard-coding the repository keeps the two in sync and makes it
    impossible for the local ``origin`` (possibly a fork) to receive the
    release.  Raises ValueError when the remote is missing or its URL is not a
    GitHub URL.
    """
    try:
        url = subprocess.run(
            ["git", "remote", "get-url", "github"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        ).stdout.strip()
    except subprocess.CalledProcessError as e:
        raise ValueError(f"cannot resolve the github remote URL: {e}") from e
    #
    match = re.match(
        r"^(?:git@github\.com:|https?://github\.com/)([^/]+)/([^/]+?)(?:\.git)?$",
        url,
    )
    if match is None:
        raise ValueError(f"github remote URL is not a GitHub URL: {url!r}")
    return f"{match.group(1)}/{match.group(2)}"

def create_github_release() -> None:
    """Step 5: Create a GitHub Release from the new tag using `gh` CLI.\n
    The release is created explicitly on the repository the canonical
    ``github`` remote points to (``--repo owner/repo``), so the local
    ``origin`` fork can never receive it.  Non-fatal: any Exception causes
    release creation to be skipped, script continues to remaining steps.
    Retries 3 times with 30s delays.
    """
    print_step(5, "Create GitHub Release using gh CLI (non-fatal, 3 retries)")
    version = Path("VERSION").read_text().strip()
    #
    try:
        repo = get_github_repo()
        for attempt in range(3):
            try:
                subprocess.run(
                    ["gh", "release", "create", version, "--repo", repo, "--notes", ""],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                print(f"GitHub Release '{version}' created.")
                return
            except subprocess.CalledProcessError as e:
                error_output = e.stderr or e.output or ""
                #
                # Check if tag already exists
                if (
                    "tag already exists" in error_output.lower()
                    or "already exists" in error_output.lower()
                ):
                    print(
                        f"INFO: GitHub Release '{version}' already exists, skipping creation."
                    )
                    print("Continuing with remaining steps...")
                    return
                #
                # Retry on failure (not last attempt)
                if attempt < 2:
                    print(f"Attempt {attempt + 1} failed: {error_output.strip()}")
                    print("Waiting 30 seconds before retry...")
                    time.sleep(30)
                    continue
                else:
                    # Final attempt failed
                    print("WARNING: GitHub Release creation failed after 3 attempts.")
                    print(f"Error: {error_output.strip()}")
                    print("Continuing with remaining steps...")
                    return
    #
    except FileNotFoundError:
        print("WARNING: 'gh' CLI not found. Skipping GitHub Release creation.")
        print("Continuing with remaining steps...")
        return
    except subprocess.TimeoutExpired as e:
        print(f"WARNING: GitHub Release creation timed out: {e}")
        print("Continuing with remaining steps...")
        return
    except ValueError as e:
        print(f"WARNING: cannot determine the canonical GitHub repository: {e}")
        print("Skipping GitHub Release creation.")
        print("Continuing with remaining steps...")
        return
    except Exception as e:
        # Catch all other unexpected exceptions with full traceback
        tb_str = traceback.format_exc()
        print("WARNING: Unexpected error creating GitHub Release:")
        print(f"Exception type: {type(e).__name__}")
        print(f"Exception message: {e}")
        print("Stack trace:")
        print(tb_str)
        print("Continuing with remaining steps...")
        return

class PyPIError(RuntimeError):
    """Base error for PyPI upload and availability failures."""

class PyPIUploadError(PyPIError):
    """`twine upload` failed permanently, or ran out of transient retries."""

class PyPIWaitTimeout(PyPIError):
    """PyPI did not serve the expected sdists within the wait timeout."""

def get_pypi_wait_timeout() -> float:
    """Return the total PyPI wait timeout in seconds.\n
    Reads RELEASE_PYPI_WAIT_TIMEOUT (default 1800 s = 30 min).  A non-numeric or
    negative value is a configuration error and falls back to the default.
    """
    raw = os.environ.get(PYPI_WAIT_TIMEOUT_ENV, "").strip()
    if not raw:
        return DEFAULT_PYPI_WAIT_TIMEOUT
    #
    try:
        timeout = float(raw)
    except ValueError:
        print(
            f"WARNING: invalid {PYPI_WAIT_TIMEOUT_ENV}={raw!r}; "
            f"using {DEFAULT_PYPI_WAIT_TIMEOUT:.0f}s."
        )
        return DEFAULT_PYPI_WAIT_TIMEOUT
    #
    if timeout < 0:
        print(
            f"WARNING: negative {PYPI_WAIT_TIMEOUT_ENV}={raw!r}; "
            f"using {DEFAULT_PYPI_WAIT_TIMEOUT:.0f}s."
        )
        return DEFAULT_PYPI_WAIT_TIMEOUT
    return timeout

def get_pypi_project_name(dist_name: str) -> str:
    """Return the PyPI project name for an sdist name.\n
    The sdist names use PEP 503 normalized names (``qlat_utils``); the JSON API
    accepts either spelling, but the dashed form matches the project URL.
    """
    return dist_name.replace("_", "-")

def get_sdist_dist_name(sdist_filename: str, version: str) -> str:
    """Return the distribution name spelled by an sdist file name.\n
    ``qlat_utils-1.22.tar.gz`` -> ``qlat_utils``.  The legacy PyPI alias URL and
    the nix expressions both use this underscore spelling, while the JSON API is
    queried with the dashed project name.
    """
    suffix = f"-{version}.tar.gz"
    if sdist_filename.endswith(suffix) and len(sdist_filename) > len(suffix):
        return sdist_filename[: -len(suffix)]
    return sdist_filename

def legacy_pypi_sdist_url(dist_name: str, version: str) -> str:
    """Return the legacy PyPI sdist URL that nix fetches for `dist_name`.\n
    nixpkgs/q-pkgs.nix uses ``pkgs.fetchPypi`` with the pypi-hash pins, and its
    download URL is this alias for
    '<base>/<dist>/<dist>-<version>.tar.gz' -- NOT the canonical hashed URL the
    JSON API lists -- so it is what the step 9 build actually downloads, and the
    PyPI readiness gate has to require it.  `dist_name` is the underscore
    spelling the nix expressions and the sdist file names use (``qlat_utils``,
    not ``qlat-utils``).
    """
    filename = f"{dist_name}-{version}.tar.gz"
    return LEGACY_PYPI_SDIST_URL.format(dist=dist_name, filename=filename)

def get_sdist_path(dist_name: str, version: str, result_link=None) -> Path:
    """Return the path of one expected sdist in the build result."""
    if result_link is None:
        result_link = resolve_core_result_link()
    return result_link / "share" / PYPI_DIR / f"{dist_name}-{version}.tar.gz"

def sdist_sha256_sri(data: bytes) -> str:
    """Return the SRI sha256 string nix's fetchPypi expects for the sdist `data`.\n
    ``fetchPypi``'s ``hash`` is a Nix ``sha256-<base64>`` SRI string, i.e. the
    base64 encoding of the raw sha256 digest, not its hex spelling:
    ``"sha256-" + base64.b64encode(hashlib.sha256(data).digest()).decode()``.
    """
    digest = hashlib.sha256(data).digest()
    return "sha256-" + base64.b64encode(digest).decode("ascii")

def sha256_hex_to_sri(hex_digest: str) -> str:
    """Return the nix SRI sha256 string for a hexadecimal sha256 digest.\n
    PyPI's JSON API publishes each file's sha256 as 64 hex digits; nix's
    fetchPypi expects the same raw digest in the ``sha256-<base64>`` SRI form.
    Raises ``ValueError`` for a malformed digest, so a caller can never pin a
    corrupted value.
    """
    try:
        digest = bytes.fromhex(hex_digest)
    except (TypeError, ValueError) as e:
        raise ValueError(f"invalid sha256 hex digest: {hex_digest!r}") from e
    if len(digest) != 32:
        raise ValueError(
            f"sha256 hex digest has {len(digest)} bytes (expected 32): {hex_digest!r}"
        )
    return "sha256-" + base64.b64encode(digest).decode("ascii")

def get_sdist_sha256_sri(sdist_path) -> str:
    """Return the SRI sha256 string of one built sdist.\n
    `sdist_path` is a path in the build result (see `get_sdist_path`).  A
    missing or unreadable file raises ``OSError``, so a caller can never pin the
    hash of nothing; `bump_version` turns that into a loud error and exit.
    """
    return sdist_sha256_sri(Path(sdist_path).read_bytes())

def get_sdist_sha256_sris(version: str, result_link=None) -> dict:
    """Return {dist_name: SRI sha256} for the built sdists of `version`.\n
    The paths come from `get_sdist_path` and the names/order from
    EXPECTED_PACKAGES (also the 'pypi-hash' key order).  Step 7 uses these to
    cross-check the PyPI-published digests (the authoritative pins) against the
    local artifacts the release built and uploaded.  A missing or unreadable
    sdist prints every failure and exits with a non-zero status, so a broken
    release can never silently skip the cross-check.
    """
    if result_link is None:
        result_link = resolve_core_result_link()
    hashes = {}
    unreadable = []
    for dist_name in EXPECTED_PACKAGES:
        sdist_path = get_sdist_path(dist_name, version, result_link)
        try:
            hashes[dist_name] = get_sdist_sha256_sri(sdist_path)
        except OSError as e:
            unreadable.append((sdist_path, e))
    #
    if unreadable:
        print(f"ERROR: cannot hash the PyPI sdists of version {version}:")
        for sdist_path, e in unreadable:
            print(f"    {sdist_path}: {e}")
        print(
            "ERROR: step 7 cross-checks the local sdist artifacts against the "
            "hashes PyPI publishes for the release, so the default group build "
            "result must contain all of: "
            f"{', '.join(EXPECTED_PACKAGES)}."
        )
        sys.exit(1)
    return hashes

def update_pypi_hash_block(text: str, hashes: dict) -> str:
    """Return `text` with the nixpkgs/options.nix 'pypi-hash' block rewritten.\n
    The whole block body is regenerated from `hashes` in EXPECTED_PACKAGES
    order, while the binding line, the closing '};' and their indentation are
    kept, so the attribute order is the fixed contract and the result is a
    fixpoint (running it twice yields the same bytes).  `hashes` must hold
    exactly the EXPECTED_PACKAGES keys.  Raises ``ValueError`` when the block is
    absent or duplicated: the nix patch guarantees exactly one, and skipping
    would silently stop pinning the release (or pin a stale block).
    """
    matches = list(PYPI_HASH_BLOCK_RE.finditer(text))
    if len(matches) != 1:
        raise ValueError(
            "expected exactly one 'pypi-hash = { ... };' block in "
            f"nixpkgs/options.nix, found {len(matches)}"
        )
    missing = [key for key in EXPECTED_PACKAGES if key not in hashes]
    unexpected = sorted(key for key in hashes if key not in EXPECTED_PACKAGES)
    if missing or unexpected:
        raise ValueError(
            f"the pypi-hash keys must be exactly {list(EXPECTED_PACKAGES)}; "
            f"missing {missing}, unexpected {unexpected}"
        )
    match = matches[0]
    indent = match.group("indent")
    key_indent = indent + "  "
    lines = [f"{indent}pypi-hash = {{", f"{key_indent}{PYPI_HASH_BLOCK_COMMENT}"]
    lines += [f'{key_indent}{key} = "{hashes[key]}";' for key in EXPECTED_PACKAGES]
    lines.append(indent + "};")
    block = "\n".join(lines) + match.group("eol")
    return text[: match.start()] + block + text[match.end() :]

def fetch_pypi_json(project: str, timeout: float = PYPI_HTTP_TIMEOUT):
    """Return (http_status, payload) from the PyPI JSON API for `project`.\n
    A 404 is returned as (404, None) instead of raised, because a brand-new
    project (qlat-ref before its first upload) legitimately 404s.  Other HTTP
    and network errors propagate; the availability check treats any exception
    as "not ready yet" and keeps polling.
    """
    url = PYPI_JSON_URL.format(project=project)
    request = urllib.request.Request(
        url, headers={"Accept": "application/json", "User-Agent": PYPI_USER_AGENT}
    )
    #
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return response.status, json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return 404, None
        raise

def check_hosted_file(url: str, timeout: float = PYPI_HTTP_TIMEOUT):
    """Return (is_available, detail) for a files.pythonhosted.org file URL.\n
    The JSON API can list a file slightly before the download CDN serves it, so
    a HEAD request is the final propagation check for the uploaded sdist.
    """
    request = urllib.request.Request(
        url, method="HEAD", headers={"User-Agent": PYPI_USER_AGENT}
    )
    #
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return True, f"HTTP {response.status}"
    except urllib.error.HTTPError as e:
        return False, f"HTTP {e.code}"
    except Exception as e:
        return False, f"request failed: {e}"

def check_pypi_package(
    project: str,
    version: str,
    sdist_filename: str,
    fetch_json=fetch_pypi_json,
    check_url=check_hosted_file,
    check_legacy_url=check_hosted_file,
):
    """Return (is_ready, detail) for one project version on PyPI.\n
    Ready means the JSON API lists `version` in ``releases`` with at least one
    file whose name is exactly `sdist_filename` (and, when `check_url` is
    given, that the canonical files.pythonhosted.org URL answers), and (when
    `check_legacy_url` is given) that the legacy
    '/packages/source/q/<dist>/<dist>-<version>.tar.gz' alias -- the URL the
    '-pypi' nix derivations fetch, which can lag the canonical URL -- answers
    too.  Everything else -- a 404 for a brand-new project, lagging metadata, a
    missing sdist, a network error, a yanked file -- is reported as "not ready
    yet" so the caller keeps polling instead of proceeding.
    """
    try:
        status, payload = fetch_json(project)
    except Exception as e:
        return False, f"PyPI JSON request failed: {e}"
    #
    if status == 404:
        return False, "HTTP 404 (project or release not visible yet)"
    if status != 200:
        return False, f"HTTP {status}"
    if not isinstance(payload, dict):
        return False, "unexpected PyPI JSON payload"
    #
    files = None
    releases = payload.get("releases")
    if isinstance(releases, dict):
        files = releases.get(version)
    #
    # The legacy JSON API also exposes the latest version under "urls"; accept
    # that as a fallback in case "releases" is ever dropped from the endpoint.
    if not files and (payload.get("info") or {}).get("version") == version:
        files = payload.get("urls")
    #
    if not files:
        return False, f"version {version} not listed yet"
    #
    matches = [entry for entry in files if entry.get("filename") == sdist_filename]
    if not matches:
        names = ", ".join(sorted(str(entry.get("filename")) for entry in files))
        return (
            False,
            f"version {version} listed without {sdist_filename} (files: {names})",
        )
    #
    if all(entry.get("yanked", False) for entry in matches):
        return False, f"{sdist_filename} is yanked"
    #
    url = matches[0].get("url")
    if check_url is not None and url:
        available, detail = check_url(url)
        if not available:
            return False, f"{sdist_filename} listed but not downloadable ({detail})"
    #
    # The canonical hashed URL being live does not mean the unhashed alias is:
    # on the v1.22 release the alias still 404'd seconds after the upload and the
    # step 9 nix build aborted, so the gate has to poll the URL nix downloads.
    if check_legacy_url is not None:
        legacy_url = legacy_pypi_sdist_url(
            get_sdist_dist_name(sdist_filename, version), version
        )
        available, detail = check_legacy_url(legacy_url)
        if not available:
            return False, f"legacy sdist URL not served yet ({legacy_url}: {detail})"
    return True, f"{sdist_filename} visible (canonical and legacy URLs)"

def get_pypi_sdist_sha256_sri(
    dist_name: str,
    version: str,
    fetch_json=None,
) -> str:
    """Return the nix SRI sha256 of one published PyPI sdist.\n
    Reads the sha256 digest that PyPI's JSON API publishes for the exact
    ``<dist_name>-<version>.tar.gz`` file, so the pin describes the file PyPI
    serves rather than a rebuild from the local working tree.  Raises
    ``PyPIError`` while the release/file/digest is not available yet (the
    caller polls with backoff), when the only matching file is yanked, or when
    the published digest is malformed.
    """
    if fetch_json is None:
        fetch_json = fetch_pypi_json
    project = get_pypi_project_name(dist_name)
    sdist_filename = f"{dist_name}-{version}.tar.gz"
    status, payload = fetch_json(project)
    if status == 404:
        raise PyPIError(f"PyPI has no {project} project yet")
    if status != 200 or not isinstance(payload, dict):
        raise PyPIError(f"PyPI JSON API returned HTTP {status} for {project}")
    releases = payload.get("releases") or {}
    files = releases.get(version)
    if files is None and (payload.get("info") or {}).get("version") == version:
        files = payload.get("urls")
    if not files:
        known = ", ".join(sorted(releases)) if isinstance(releases, dict) else ""
        known = known or "none"
        raise PyPIError(
            f"PyPI lists no files for {project} {version} yet (known releases: {known})"
        )
    matches = [entry for entry in files if entry.get("filename") == sdist_filename]
    if not matches:
        listed = ", ".join(str(entry.get("filename")) for entry in files)
        raise PyPIError(
            f"PyPI {project} {version} has no {sdist_filename} yet (listed: {listed})"
        )
    if all(entry.get("yanked", False) for entry in matches):
        raise PyPIError(f"{sdist_filename} is yanked on PyPI")
    digest_hex = ((matches[0].get("digests") or {}).get("sha256") or "").strip()
    if not digest_hex:
        raise PyPIError(
            f"PyPI does not publish a sha256 digest for {sdist_filename} yet"
        )
    try:
        return sha256_hex_to_sri(digest_hex)
    except ValueError as e:
        raise PyPIError(
            f"PyPI published an invalid sha256 digest for {sdist_filename}: {e}"
        ) from e

def get_pypi_sdist_sha256_sris(
    version: str,
    packages=EXPECTED_PACKAGES,
    timeout=None,
    get_hash=None,
    sleep=time.sleep,
    monotonic=time.monotonic,
    log=print,
    initial_delay: float = PYPI_WAIT_INITIAL_DELAY,
    backoff_factor: float = PYPI_WAIT_BACKOFF_FACTOR,
    max_delay: float = PYPI_WAIT_MAX_DELAY,
) -> dict:
    """Return {dist_name: SRI sha256} from the published PyPI sdists.\n
    Polls the sha256 digests PyPI publishes for `version` until every
    EXPECTED_PACKAGES sdist has one, with exponential backoff and the same
    total timeout as the availability wait (RELEASE_PYPI_WAIT_TIMEOUT by
    default).  This is the authoritative source for the 'pypi-hash' pins: it
    hashes exactly what PyPI serves, not a local rebuild.  A missing file,
    missing digest, yanked file, network error or malformed API response is
    retried; when the timeout expires, PyPIWaitTimeout lists every package
    still missing, so the caller exits without writing a partial pin block.
    """
    if timeout is None:
        timeout = get_pypi_wait_timeout()
    if get_hash is None:
        get_hash = get_pypi_sdist_sha256_sri
    start = monotonic()
    delay = initial_delay
    while True:
        hashes = {}
        missing = {}
        for dist_name in packages:
            try:
                hashes[dist_name] = get_hash(dist_name, version)
            except (PyPIError, urllib.error.URLError, OSError, ValueError) as e:
                missing[dist_name] = f"{type(e).__name__}: {e}"
        elapsed = monotonic() - start
        if not missing:
            log(
                f"INFO: fetched the PyPI sha256 digests of all "
                f"{len(packages)} sdists of version {version} in {elapsed:.1f}s."
            )
            return hashes
        details = "; ".join(f"{name} ({detail})" for name, detail in missing.items())
        if elapsed >= timeout:
            raise PyPIWaitTimeout(
                f"timed out after {elapsed:.1f}s waiting for the PyPI sha256 "
                f"digests of version {version}: {details}"
            )
        sleep_for = min(delay, max(timeout - elapsed, 0.0))
        log(
            f"INFO: waiting for the PyPI sha256 digests of version {version}; "
            f"missing: {', '.join(missing)}; next poll in {sleep_for:.1f}s "
            f"(elapsed {elapsed:.1f}s, timeout {timeout:.0f}s)."
        )
        sleep(sleep_for)
        delay = min(delay * backoff_factor, max_delay)

def get_missing_pypi_packages(
    version: str,
    packages=EXPECTED_PACKAGES,
    check_package=check_pypi_package,
    log=print,
):
    """Return [(dist_name, detail)] for the packages not yet visible on PyPI.\n
    Each package is checked with `check_package` (default: the JSON API, the
    canonical sdist URL and the legacy sdist alias that nix fetches), so a
    package whose canonical file is live but whose legacy alias still 404s is
    reported as missing and the wait loop keeps polling.
    """
    missing = []
    for dist_name in packages:
        project = get_pypi_project_name(dist_name)
        sdist_filename = f"{dist_name}-{version}.tar.gz"
        ready, detail = check_package(project, version, sdist_filename)
        if ready:
            log(f"INFO: PyPI serves {project} {version}: {detail}")
        else:
            log(f"INFO: PyPI does not serve {project} {version}: {detail}")
            missing.append((dist_name, detail))
    return missing

def is_permanent_upload_error(output: str) -> bool:
    """Return True for twine failures that retrying cannot fix.\n
    Authentication and metadata errors are permanent; anything else is treated
    as transient (network, 5xx, CDN lag) and retried a bounded number of times,
    so an unknown failure still ends in a clear error after the retries.
    """
    text = (output or "").lower()
    return any(marker in text for marker in PERMANENT_UPLOAD_ERROR_MARKERS)

def _run_twine_upload_command(tarballs):
    """Run one ``twine upload --skip-existing`` and return its result."""
    cmd = ["twine", "upload", "--skip-existing"] + list(tarballs)
    print(f"Running: {' '.join(cmd)}")
    #
    try:
        return subprocess.run(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
        )
    except OSError as e:
        raise PyPIUploadError(f"cannot run twine: {e}") from e

def run_twine_upload(
    tarballs,
    attempts: int = PYPI_UPLOAD_ATTEMPTS,
    initial_delay: float = PYPI_UPLOAD_RETRY_DELAY,
    max_delay: float = PYPI_UPLOAD_RETRY_MAX_DELAY,
    run_twine=_run_twine_upload_command,
    sleep=time.sleep,
    log=print,
) -> None:
    """Upload `tarballs` with ``twine upload --skip-existing``.\n
    Transient failures (network, 5xx, timeouts) are retried up to `attempts`
    times with exponential backoff; permanent failures (bad credentials, bad
    metadata) abort immediately with PyPIUploadError.  ``--skip-existing``
    makes every attempt idempotent, so retrying an already-uploaded release is
    safe.
    """
    tarballs = [str(path) for path in tarballs]
    delay = initial_delay
    output = ""
    for attempt in range(1, attempts + 1):
        log(
            f"INFO: twine upload attempt {attempt}/{attempts}: {len(tarballs)} sdist(s)."
        )
        result = run_twine(tarballs)
        output = ((result.stdout or "") + (result.stderr or "")).strip()
        if result.returncode == 0:
            log("INFO: twine upload succeeded.")
            return
        #
        if is_permanent_upload_error(output):
            raise PyPIUploadError(
                f"twine upload failed with a permanent error (attempt {attempt}/{attempts}); "
                f"check the PyPI credentials/metadata before re-running release.py:\n{output}"
            )
        #
        if attempt == attempts:
            break
        log(
            f"WARNING: twine upload attempt {attempt}/{attempts} failed transiently; "
            f"retrying in {delay:.0f}s:\n{output}"
        )
        sleep(delay)
        delay = min(delay * 2.0, max_delay)
    raise PyPIUploadError(
        f"twine upload failed after {attempts} attempt(s) (last output):\n{output}"
    )

def retry_pypi_upload(
    missing_dist_names,
    version: str = "",
    result_link=None,
    log=print,
) -> None:
    """Re-run the idempotent upload for the sdists still missing from PyPI."""
    if not version:
        version = get_sdist_version()
    if result_link is None:
        result_link = resolve_core_result_link()
    tarballs = [
        get_sdist_path(name, version, result_link) for name in missing_dist_names
    ]
    absent = [str(path) for path in tarballs if not path.exists()]
    if absent:
        raise PyPIUploadError(
            f"cannot retry the upload; sdist file(s) missing: {absent}"
        )
    log(f"INFO: retrying upload for: {', '.join(missing_dist_names)}")
    run_twine_upload(tarballs, log=log)

def wait_for_pypi_availability(
    version: str = "",
    packages=EXPECTED_PACKAGES,
    timeout=None,
    get_missing=None,
    retry_upload=None,
    sleep=time.sleep,
    monotonic=time.monotonic,
    log=print,
    initial_delay: float = PYPI_WAIT_INITIAL_DELAY,
    backoff_factor: float = PYPI_WAIT_BACKOFF_FACTOR,
    max_delay: float = PYPI_WAIT_MAX_DELAY,
    upload_retry_after: int = PYPI_UPLOAD_RETRY_AFTER_POLLS,
    upload_retry_max: int = PYPI_UPLOAD_RETRY_MAX,
    upload_retry_min_elapsed: float = PYPI_UPLOAD_RETRY_MIN_ELAPSED,
) -> float:
    """Block until PyPI serves every expected sdist, with backoff and upload retries.\n
    Polls `get_missing` (default: the PyPI JSON API plus a HEAD on both the
    canonical files.pythonhosted.org sdist URL and the legacy sdist alias the
    '-pypi' nix derivations fetch) immediately and then with exponential
    backoff (initial_delay, doubling, capped at max_delay).  Once
    `upload_retry_min_elapsed` seconds have passed, a still-missing package is
    re-uploaded with the idempotent ``twine upload --skip-existing`` after every
    `upload_retry_after` failed polls (at most `upload_retry_max` times).
    Returns the elapsed seconds once every package is visible; raises
    PyPIWaitTimeout once `timeout` seconds have elapsed, so the caller never
    proceeds on a lagging PyPI.  Every knob is injectable to keep this testable
    without network access or credentials.
    """
    if not version:
        version = get_sdist_version()
    if timeout is None:
        timeout = get_pypi_wait_timeout()
    if get_missing is None:
        #
        def get_missing():
            return get_missing_pypi_packages(version, packages, log=log)
    #
    if retry_upload is None:
        #
        def retry_upload(names):
            return retry_pypi_upload(names, version=version, log=log)
    #
    start = monotonic()
    delay = initial_delay
    poll_failures = 0
    polls_since_upload_retry = 0
    upload_retries = 0
    log(
        f"INFO: waiting up to {timeout:.0f}s for {len(packages)} package version(s) on PyPI "
        f"(backoff {initial_delay:.0f}s -> {max_delay:.0f}s, {upload_retry_max} upload retries; "
        f"{PYPI_WAIT_TIMEOUT_ENV} overrides the timeout)."
    )
    while True:
        missing = get_missing()
        elapsed = monotonic() - start
        if not missing:
            log(
                f"INFO: all {len(packages)} package version(s) are visible on PyPI "
                f"after {elapsed:.1f}s."
            )
            return elapsed
        #
        poll_failures += 1
        polls_since_upload_retry += 1
        missing_names = [name for name, _ in missing]
        log(
            f"INFO: PyPI poll {poll_failures}: {len(missing)}/{len(packages)} package(s) "
            f"not visible after {elapsed:.1f}s: {', '.join(missing_names)}"
        )
        if elapsed >= timeout:
            details = "; ".join(f"{name}: {detail}" for name, detail in missing)
            raise PyPIWaitTimeout(
                f"timed out after {elapsed:.1f}s (limit {timeout:.0f}s) waiting for PyPI to serve: "
                f"{details}.  The release stopped before the VERSION bump and the post-upload "
                f"rebuild.  Check https://pypi.org/project/<project>/ manually, upload the missing "
                f"sdist(s) again with `twine upload --skip-existing`, or set "
                f"{PYPI_WAIT_TIMEOUT_ENV}=<seconds> and re-run release.py."
            )
        #
        if (
            polls_since_upload_retry >= upload_retry_after
            and upload_retries < upload_retry_max
            and elapsed >= upload_retry_min_elapsed
        ):
            upload_retries += 1
            polls_since_upload_retry = 0
            log(
                f"INFO: still missing after {poll_failures} poll(s); retrying the upload "
                f"(retry {upload_retries}/{upload_retry_max}) for: {', '.join(missing_names)}"
            )
            retry_upload(missing_names)
            # Re-check right away: the retry may have been the missing piece.
            continue
        #
        sleep_for = min(delay, max(timeout - elapsed, 0.0))
        log(
            f"INFO: next PyPI poll in {sleep_for:.1f}s "
            f"(elapsed {elapsed:.1f}s, timeout {timeout:.0f}s, backoff {delay:.0f}s)."
        )
        sleep(sleep_for)
        delay = min(delay * backoff_factor, max_delay)

def upload_pypi() -> None:
    """Step 6: Upload built packages to PyPI and wait until PyPI serves them.\n
    Uploads the five expected sdists (qlat-utils, qlat-ref, qlat, qlat-grid,
    qlat-cps) in that fixed order, after validating their metadata with
    ``twine check``.  Uses twine with --skip-existing to safely handle re-runs
    without failing on already-uploaded versions.  Then waits (with backoff and
    idempotent upload retries, bounded by RELEASE_PYPI_WAIT_TIMEOUT) until PyPI
    serves every sdist through both the canonical URL and the legacy alias URL,
    because the post-upload rebuild fetches the alias and the JSON API / CDN /
    alias can lag behind the upload.
    """
    print_step(6, "Upload tarballs to PyPI and wait until PyPI serves them")
    # Fail early and explicitly if a package is missing; never upload a partial
    # release that silently leaves qlat-ref out.
    check_expected_sdists()
    version = get_sdist_version()
    tarballs = [str(path) for path in get_expected_sdists()]
    print("PyPI sdists in upload order:")
    for path in tarballs:
        print(f"    {path}")
    # Check the metadata and README rendering before touching PyPI.
    subprocess.run(["twine", "check"] + tarballs, check=True)
    #
    try:
        run_twine_upload(tarballs)
    except PyPIError as e:
        print(f"ERROR: {e}")
        print(
            "ERROR: The initial PyPI upload failed; the release stops before the VERSION bump."
        )
        sys.exit(1)
    #
    try:
        wait_for_pypi_availability(version)
    except PyPIError as e:
        print(f"ERROR: {e}")
        print(
            "ERROR: The release stops before the VERSION bump and the post-upload "
            "rebuild; no version bump commit was made by these steps."
        )
        sys.exit(1)
    print("PyPI upload completed; all five package versions are visible on PyPI.")

def bump_version() -> None:
    """Step 7: Bump version for next development cycle.\n
    Increments the minor version with a cap at 99; when minor wraps from 99→0, increment major:
    v0.99 → v1.00, v1.99 → v2.00, etc.
        - ./VERSION file (format: vX.Y)
        - Source files via ./scripts/update-sources.sh
        - version-pypi in nixpkgs/options.nix (format: X.Y, no 'v' prefix)
        - the pypi-hash block in nixpkgs/options.nix, regenerated from the
          sha256 digests PyPI publishes for the released sdists (SRI sha256,
          the ``hash`` ``pkgs.fetchPypi`` expects) and cross-checked against
          the local sdists; VERSION already names the next development version
          at that point, so the pins use the released version, not
          get_sdist_version()\n
    Exits with error if VERSION format is not recognized, if the released
    sdists are missing/unreadable or their PyPI digests are not published within
    RELEASE_PYPI_WAIT_TIMEOUT (or differ from the local files), or if the
    pypi-hash block is absent from options.nix (an older tree without the
    fetchPypi patch).
    """
    print_step(7, "Bump minor version, update sources and nix q-pkgs")
    version = Path("VERSION").read_text().strip()
    m = re.match(r"^v?(\d+)\.(\d+)$", version)
    if not m:
        print("ERROR: VERSION format not recognized (expected vX.Y).")
        sys.exit(1)
    major_old = int(m.group(1))
    minor_old = int(m.group(2))
    major = major_old
    minor_raw = minor_old + 1
    major += minor_raw // 100
    minor_num = minor_raw % 100
    new_version = f"v{major}.{minor_num:02d}"
    #
    # Update version-pypi in options.nix (bare number, no 'v').  Read the file
    # and prepare the new text before mutating VERSION: every network-dependent
    # check below happens while the working tree is still untouched.
    options_nix = Path("nixpkgs/options.nix")
    if not options_nix.exists():
        print("ERROR: nixpkgs/options.nix not found.")
        sys.exit(1)
    text = options_nix.read_text()
    new_pypi_version = f"{major_old}.{minor_old}"
    # Use \g<1> to avoid ambiguity when replacement starts with digits
    text_new = re.sub(
        r'(version-pypi\s*=\s*")[^"]+(")', r"\g<1>" + new_pypi_version + r"\g<2>", text
    )
    if text == text_new:
        print(
            "WARNING: version-pypi pattern not found in options.nix — manual update needed."
        )
    #
    # Pin the fetchPypi hashes from the sha256 digests PyPI publishes for the
    # sdists step 6 uploaded (new_pypi_version is the released version, because
    # VERSION has not been bumped yet).  A timeout or missing digest stops here
    # with VERSION, sources and options.nix untouched.
    try:
        sdist_hashes = get_pypi_sdist_sha256_sris(new_pypi_version)
    except PyPIError as e:
        print(
            f"ERROR: cannot read the PyPI sha256 digests for version "
            f"{new_pypi_version}: {e}"
        )
        print(
            "ERROR: the release stops before the VERSION/version-pypi bump; "
            "no files were changed by step 7."
        )
        sys.exit(1)
    # Cross-check against the sdists this release built and uploaded: a
    # mismatch means twine --skip-existing kept a different previously
    # uploaded file (or the local artifact changed).  Pinning only PyPI would
    # hide that divergence, so stop before writing the bump.
    local_sdist_hashes = get_sdist_sha256_sris(new_pypi_version)
    mismatched = [
        dist_name
        for dist_name in EXPECTED_PACKAGES
        if local_sdist_hashes.get(dist_name) != sdist_hashes.get(dist_name)
    ]
    if mismatched:
        print(
            f"ERROR: the local sdists built/uploaded for version "
            f"{new_pypi_version} differ from the files PyPI publishes:"
        )
        for dist_name in mismatched:
            print(
                f"    {dist_name}: local {local_sdist_hashes.get(dist_name)} "
                f"!= PyPI {sdist_hashes.get(dist_name)}"
            )
        print(
            "ERROR: twine --skip-existing may have skipped a different "
            "already-uploaded file; investigate before bumping the version."
        )
        sys.exit(1)
    try:
        text_hashed = update_pypi_hash_block(text_new, sdist_hashes)
    except ValueError as e:
        print(f"ERROR: cannot regenerate the pypi-hash block: {e}")
        print(
            "ERROR: the nixpkgs fetchPypi patch that adds the 'pypi-hash' block "
            "to nixpkgs/options.nix must be applied before releasing."
        )
        sys.exit(1)
    # Only now mutate the tree; everything above was read-only.
    Path("VERSION").write_text(new_version + "\n")
    subprocess.run(["./scripts/update-sources.sh"], check=True)
    options_nix.write_text(text_hashed)
    print(
        f"Version bumped to {new_version}, version-pypi updated to {new_pypi_version}."
    )
    print(
        f"Pinned the {len(sdist_hashes)} PyPI sdist hashes of version "
        f"{new_pypi_version} in {options_nix}."
    )

def read_version_pypi(text: str, options_path="nixpkgs/options.nix") -> str:
    """Return the version-pypi string assigned in an options file.\n
    `text` is the file content.  Requires exactly one
    'version-pypi = "X.Y";' assignment and raises ``ValueError`` otherwise, so
    a missing, duplicated or commented-out binding cannot be pinned silently.
    """
    matches = PYPI_VERSION_RE.findall(text)
    if len(matches) != 1:
        raise ValueError(
            f"expected exactly one 'version-pypi = \"X.Y\";' assignment in "
            f"{options_path}, found {len(matches)}"
        )
    return matches[0]

def update_pypi_pins(
    version_pypi=None,
    options_file=None,
    dry_run: bool = False,
    timeout=None,
) -> None:
    """Refresh the pypi-hash pins from the published PyPI sdists.\n
    This is the standalone pin mode (``--update-pypi-pins``): it reads the
    version-pypi binding from the options file (or uses `version_pypi`), waits
    for PyPI to serve all five sdists, reads their sha256 digests from the PyPI
    JSON API, and rewrites the pypi-hash block.  It never tags, uploads,
    builds, commits or pushes.  With `dry_run` it prints the pins and leaves
    the file unchanged.  Missing options file/block, an unknown version, a
    PyPI timeout or a malformed digest prints an error and exits non-zero; the
    file is only written after all five hashes are available.
    """
    if options_file is None:
        options_path = PROJECT_ROOT / "nixpkgs" / "options.nix"
    else:
        options_path = Path(options_file)
    if not options_path.is_file():
        print(f"ERROR: options file not found: {options_path}")
        sys.exit(1)
    text = options_path.read_text()
    try:
        version = (
            version_pypi
            if version_pypi is not None
            else read_version_pypi(text, options_path)
        )
    except ValueError as e:
        print(f"ERROR: cannot determine the PyPI version to pin: {e}")
        sys.exit(1)
    if not re.match(r"^\d+\.\d+$", version):
        print(
            f"ERROR: invalid PyPI version {version!r} "
            "(expected the options.nix format 'X.Y')."
        )
        sys.exit(1)
    if timeout is None:
        timeout = get_pypi_wait_timeout()
    if timeout < 0:
        print(f"ERROR: timeout must be non-negative, got {timeout}.")
        sys.exit(1)
    print(
        f"Refreshing the pypi-hash pins in {options_path} for version-pypi {version}."
    )
    try:
        wait_for_pypi_availability(version, timeout=timeout, upload_retry_max=0)
    except PyPIError as e:
        print(f"ERROR: {e}")
        print(
            "ERROR: PyPI did not make all five sdists available; "
            f"{options_path} was not modified."
        )
        sys.exit(1)
    try:
        hashes = get_pypi_sdist_sha256_sris(version, timeout=timeout)
    except PyPIError as e:
        print(f"ERROR: {e}")
        print(
            "ERROR: PyPI did not publish all five sha256 digests; "
            f"{options_path} was not modified."
        )
        sys.exit(1)
    try:
        text_new = update_pypi_hash_block(text, hashes)
    except ValueError as e:
        print(f"ERROR: cannot regenerate the pypi-hash block: {e}")
        sys.exit(1)
    print(f"Published PyPI sdist sha256 pins for version {version}:")
    for dist_name in EXPECTED_PACKAGES:
        print(f'    {dist_name} = "{hashes[dist_name]}";')
    if text_new == text:
        print(f"{options_path} already has these pins; no changes written.")
        return
    if dry_run:
        print(f"Dry run: would update {options_path}; no file was written.")
        return
    options_path.write_text(text_new)
    print(f"Updated {options_path} with the PyPI sdist pins of version {version}.")

def run_build_with_retries(
    cmd,
    attempts: int = BUILD_RETRY_ATTEMPTS,
    delays=BUILD_RETRY_DELAYS,
    log=print,
) -> None:
    """Run the build command `cmd`, retrying a transient failure a few times.\n
    This only runs in step 9, after the tag, the GitHub release and the PyPI
    upload are public and irreversible, so aborting on the first build hiccup is
    worse than waiting: a ``subprocess.CalledProcessError`` is retried
    `attempts` times with `delays[i]` seconds in between, and the failure of the
    last attempt is re-raised.  ``time.sleep`` is called through the `time`
    module so that a test can monkeypatch ``release.time.sleep``.
    """
    for attempt in range(1, attempts + 1):
        try:
            subprocess.run(cmd, check=True)
            return
        except subprocess.CalledProcessError as e:
            if attempt == attempts:
                raise
            #
            delay = delays[min(attempt - 1, len(delays) - 1)] if delays else 0.0
            log(
                f"WARNING: build attempt {attempt}/{attempts} failed "
                f"(exit status {e.returncode}); retrying in {delay:.0f}s."
            )
            time.sleep(delay)

def verify_new_build() -> None:
    """Step 9: Verify the new version builds successfully.\n
    Re-runs the build script with the bumped version, first for the tree sourced
    packages only and then for the PyPI sourced ones.  The tree-only build
    isolates a source tree regression from a PyPI propagation failure (it is
    build cache warm after step 2 because it builds the same env from the working
    tree), and the PyPI sourced build -- the one that fetches the sdists uploaded
    in step 6 -- is retried, because a failure this late happens after the
    release became public and cannot be undone.  Catches version-related build
    breakage after committing.
    """
    print_step(9, "Verify new build by rebuilding packages")
    # Both builds write the same default group out links and nix only rewrites a link
    # whose store path changed, so every usable link's mtime is captured once,
    # before either build, and the freshly resolved link is required to have a
    # new mtime afterwards.  Only the tree sourced env is a usable default group result
    # link (the '-pypi' env has a different store name), so the link is
    # unambiguous and adding the pre-check build does not weaken the check.
    link_mtimes_before = get_core_result_link_mtimes()
    #
    print("INFO: pre-check: building the tree sourced default packages only.")
    try:
        run_build_with_retries(BUILD_CORE_TREE_CMD)
    except subprocess.CalledProcessError:
        print(
            "ERROR: the tree sourced default build failed, so this is a source tree "
            "regression, not a PyPI propagation failure."
        )
        sys.exit(1)
    #
    print("INFO: building the default group packages from the PyPI sdists.")
    run_build_with_retries(BUILD_CORE_CMD)
    result_link = resolve_core_result_link()
    target = result_link.resolve()
    if not target.exists():
        print(f"ERROR: {result_link} symlink target {target} does not exist.")
        sys.exit(1)
    #
    mtime_before = link_mtimes_before.get(result_link, 0)
    mtime_after = result_link.lstat().st_mtime
    if mtime_after == mtime_before:
        print(f"ERROR: {result_link} was not updated by build script (stale symlink).")
        sys.exit(1)
    print("New build verification completed.")

def commit_bump() -> None:
    """Step 8: Commit the version bump changes.\n
    Creates a single atomic commit recording all version bump changes
    (VERSION file, source files, nix config) with informative message including new version.
    """
    print_step(8, "Commit the version bump changes")
    new_version = Path("VERSION").read_text().strip()
    subprocess.run(["git", "add", "-A"], check=True)
    subprocess.run(
        ["git", "commit", "-m", f"Upgrade version to {new_version}"], check=True
    )
    print("Commit created.")

def push_bump() -> None:
    """Step 10: Push the version bump to both remotes.\n
    Pushes the version bump commit to github (canonical) and gitee (mirror);
    the local origin remote (a fork) is never pushed to.  Includes retry logic
    for gitee (up to 3 attempts, 30s sleep).
    """
    print_step(10, "Push the bump to remotes (github and gitee)")
    subprocess.run(["git", "push", "github"], check=True)
    # Push gitee with retries
    for attempt in range(3):
        res = subprocess.run(
            ["git", "push", "gitee"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if res.returncode == 0:
            break
        time.sleep(30)
    else:
        print("ERROR: git push gitee failed after retries.")
        sys.exit(1)
    print("Push bump completed.")

def main() -> None:
    """Main entry point: runs all 10 release steps sequentially.\n
    Executes the complete release procedure:
        1. check_environment
        2. build_pull_loop
        3. tag_version
        4. push_contents_and_tags
        5. create_github_release
        6. upload_pypi
        7. bump_version
        8. commit_bump
        9. verify_new_build
        10. push_bump\n
    Prints "SUCCESS" on completion, exits with non-zero on any failure.
    """
    check_environment()
    version = Path("VERSION").read_text().strip()
    print(f"Current version: {version}")
    build_pull_loop()
    tag_version()
    push_contents_and_tags()
    create_github_release()
    upload_pypi()
    bump_version()
    commit_bump()
    verify_new_build()
    push_bump()
    print("SUCCESS")

def parse_args(argv=None):
    """Parse the command line (no arguments runs the full release)."""
    parser = argparse.ArgumentParser(
        description=(
            "Qlattice release automation.  With no options, runs the full "
            "10-step release procedure."
        ),
    )
    parser.add_argument(
        "--update-pypi-pins",
        action="store_true",
        help=(
            "only refresh the pypi-hash pins in nixpkgs/options.nix from the "
            "published PyPI sdists; do not run a release"
        ),
    )
    parser.add_argument(
        "--version-pypi",
        metavar="X.Y",
        help="PyPI version to pin (default: version-pypi currently in the options file)",
    )
    parser.add_argument(
        "--options-file",
        metavar="PATH",
        help="nixpkgs options file to update (default: nixpkgs/options.nix)",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        metavar="SECONDS",
        help=(
            "total seconds to wait for PyPI propagation (default: "
            "RELEASE_PYPI_WAIT_TIMEOUT or 1800)"
        ),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="with --update-pypi-pins, print the pins without writing the options file",
    )
    args = parser.parse_args(argv)
    if not args.update_pypi_pins and (
        args.version_pypi is not None
        or args.options_file is not None
        or args.timeout is not None
        or args.dry_run
    ):
        parser.error(
            "--version-pypi, --options-file, --timeout and --dry-run "
            "require --update-pypi-pins"
        )
    return args

def cli(argv=None) -> None:
    """Command line entry point: pin-refresh mode or the full release."""
    args = parse_args(argv)
    if args.update_pypi_pins:
        update_pypi_pins(
            version_pypi=args.version_pypi,
            options_file=args.options_file,
            dry_run=args.dry_run,
            timeout=args.timeout,
        )
        return
    main()

if __name__ == "__main__":
    cli()

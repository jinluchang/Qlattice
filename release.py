#!/usr/bin/env python3
"""
Qlattice Release Automation Script.\n
A single-file Python script that automates the entire Qlattice release procedure.
Uses only Python standard library (no external dependencies).\n
    The release process consists of 10 sequential steps:
    1. Environment checks (VERSION file exists, git root, clean worktree)
    2. Build-pull loop (build tarballs, verify artifacts, pull remote changes, rebuild if needed)
    3. Tag the current commit with the version from VERSION file
    4. Push commit and tags to both origin (GitHub) and gitee (mirror)
    5. Create GitHub Release from the tag
    6. Upload built packages to PyPI
    7. Bump version in VERSION file, update-sources.sh, and nix config
    8. Commit the version bump changes
    9. Verify new build compiles successfully
    10. Push the version bump to both remotes\n
All steps use hard-fail error handling: any failure causes the script to exit
with a non-zero status. The script is fully automated with no interactive prompts.\n
Usage:
    python3 release.py\n
Requirements:
    - Script must be run from the project root (same directory as VERSION file)
    - Git working tree must be clean (no uncommitted changes)
    - ./VERSION file must exist and contain version string (e.g., "v0.90")
    - Remote "origin" (GitHub) and "gitee" (mirror) must be configured
    - Build dependencies: nix, twine, git
    - PyPI credentials configured via ~/.pypirc or environment variables\n
Design goals:
    - Prevent releasing from wrong directory or with uncommitted changes
    - Handle race conditions where remote commits arrive during 15-40 min build
    - Mark release commit with git tag for traceability
    - Retry unreliable gitee pushes up to 3 times with 30s delays
    - Safe re-runs via twine --skip-existing
"""

from pathlib import Path
import subprocess
import glob
import sys
import re
import time
import traceback

# Global constant: path to the nix build result symlink
RESULT_LINK = Path.home() / "qlat-build" / "nix" / "core" / "result-3"

# Global constant: directory inside the build result holding the PyPI artifacts
PYPI_DIR = "qlat-pypi"

# Global constant: the PyPI sdists this release publishes, in upload order.
# The names are the distribution names normalized the way meson-python names
# the sdist files (``name-<version>.tar.gz``).  qlat-ref is the fifth package:
# it is listed explicitly so a build that silently stops producing it fails the
# release instead of uploading four packages and reporting success.
EXPECTED_PACKAGES = (
    "qlat_utils",
    "qlat_ref",
    "qlat",
    "qlat_grid",
    "qlat_cps",
)

# Global constant: command that builds the core packages into RESULT_LINK
BUILD_CORE_CMD = [
    "./nixpkgs/build-many-qlat-pkgs.py",
    "--group",
    "core",
    "-j",
    "4",
    "--cores",
    "16",
]

def get_sdist_version() -> str:
    """Return the VERSION file content without the leading "v".\n
    The sdist file names use the package version, i.e. ``qlat_ref-1.21.tar.gz``
    for the tag ``v1.21``.
    """
    version = Path("VERSION").read_text().strip()
    return version[1:] if version.startswith("v") else version

def get_expected_sdists(result_link=RESULT_LINK):
    """Return the expected sdist paths, in upload order.\n
    The list is explicit (EXPECTED_PACKAGES), not a glob: a missing package must
    be a hard error, and qlat-ref must be published together with the others.
    """
    version = get_sdist_version()
    pypi_dir = result_link / "share" / PYPI_DIR
    return [pypi_dir / f"{name}-{version}.tar.gz" for name in EXPECTED_PACKAGES]

def check_expected_sdists(result_link=RESULT_LINK) -> None:
    """Exit with a clear message unless every expected sdist exists.\n
    Also reports sdists present in the directory but not in EXPECTED_PACKAGES,
    since an unexpected name means the packaging changed under the release.
    """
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
        - Required remotes (origin, gitee) are configured\n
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
    for required in ["origin", "gitee"]:
        if required not in remotes:
            print(f"ERROR: Required remote '{required}' not configured.")
            sys.exit(1)
    #
    print("Environment checks passed.")

def build_pull_loop() -> None:
    """Step 2: Build tarballs with pull-to-rebuild loop.\n
    Runs the build script, verifies artifacts exist, then pulls from remote.
    If new commits arrived during the build, rebuilds to include them.
    Repeats until no new commits are pulled (converges to stable state).\n
    This handles the race condition where someone pushes to the repo during
    the 15-40 minute build — ensures the release always contains the latest code.\n
    Exits on build failure, missing artifacts, or merge conflicts.
    """
    result_link = RESULT_LINK
    print_step(2, "Build loop: build tarballs, verify, pull and re-build on updates")
    while True:
        # Record symlink ltime before build (lstat to get symlink's own mtime, not target's)
        mtime_before = result_link.lstat().st_mtime if result_link.exists() else 0
        #
        # Step A: build
        try:
            subprocess.run(BUILD_CORE_CMD, check=True)
        except subprocess.CalledProcessError:
            print("ERROR: Build script failed.")
            sys.exit(1)
        #
        # Step B: verify build script actually recreated the artifact
        if not result_link.exists():
            print(f"ERROR: {result_link} does not exist after build.")
            sys.exit(1)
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
            ["git", "pull", "origin"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if pull.returncode != 0:
            out = pull.stdout or ""
            if "CONFLICT" in out or "conflict" in out:
                subprocess.run(["git", "merge", "--abort"], check=False)
                print("ERROR: Merge conflict during git pull. Aborting release.")
                sys.exit(1)
            else:
                print("ERROR: git pull failed.")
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
    Pushes branch contents and git tags to origin (GitHub) and gitee (mirror).
    Includes retry logic for gitee which can be unreliable:
        - Up to 3 attempts per push operation
        - 30 second sleep between attempts
    """
    print_step(4, "Push contents and tags to remotes (origin, gitee)")
    subprocess.run(["git", "push", "origin"], check=True)
    subprocess.run(["git", "push", "origin", "--tags"], check=True)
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
    print("Pushes to origins completed.")

def create_github_release() -> None:
    """Step 5: Create a GitHub Release from the new tag using `gh` CLI.\n
    Non-fatal: any Exception causes release creation to be skipped,
    script continues to remaining steps. Retries 3 times with 30s delays.
    """
    print_step(5, "Create GitHub Release using gh CLI (non-fatal, 3 retries)")
    version = Path("VERSION").read_text().strip()
    #
    try:
        for attempt in range(3):
            try:
                subprocess.run(
                    ["gh", "release", "create", version, "--notes", ""],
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

def upload_pypi() -> None:
    """Step 6: Upload built packages to PyPI.\n
    Uploads the five expected sdists (qlat-utils, qlat-ref, qlat, qlat-grid,
    qlat-cps) in that fixed order, after validating their metadata with
    ``twine check``.  Uses twine with --skip-existing to safely handle re-runs
    without failing on already-uploaded versions.
    """
    print_step(6, "Upload tarballs to PyPI (twine)")
    # Fail early and explicitly if a package is missing; never upload a partial
    # release that silently leaves qlat-ref out.
    check_expected_sdists()
    tarballs = [str(path) for path in get_expected_sdists()]
    print("PyPI sdists in upload order:")
    for path in tarballs:
        print(f"    {path}")
    # Check the metadata and README rendering before touching PyPI.
    subprocess.run(["twine", "check"] + tarballs, check=True)
    cmd = ["twine", "upload", "--skip-existing"] + tarballs
    subprocess.run(cmd, check=True)
    print("PyPI upload completed.")

def bump_version() -> None:
    """Step 7: Bump version for next development cycle.\n
    Increments the minor version with a cap at 99; when minor wraps from 99→0, increment major:
    v0.99 → v1.00, v1.99 → v2.00, etc.
        - ./VERSION file (format: vX.Y)
        - Source files via ./scripts/update-sources.sh
        - version-pypi in nixpkgs/options.nix (format: X.Y, no 'v' prefix)\n
    Exits with error if VERSION format is not recognized.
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
    Path("VERSION").write_text(new_version + "\n")
    #
    # Update sources
    subprocess.run(["./scripts/update-sources.sh"], check=True)
    #
    # Update version-pypi in options.nix (bare number, no 'v')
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
    options_nix.write_text(text_new)
    print(
        f"Version bumped to {new_version}, version-pypi updated to {new_pypi_version}."
    )

def verify_new_build() -> None:
    """Step 9: Verify the new version builds successfully.\n
    Re-runs the build script with the bumped version.
    Catches version-related build breakage after committing.
    """
    result_link = RESULT_LINK
    print_step(9, "Verify new build by rebuilding packages")
    mtime_before = result_link.lstat().st_mtime if result_link.exists() else 0
    subprocess.run(BUILD_CORE_CMD, check=True)
    if not result_link.exists():
        print(f"ERROR: {result_link} does not exist after build.")
        sys.exit(1)
    target = result_link.resolve()
    if not target.exists():
        print(f"ERROR: {result_link} symlink target {target} does not exist.")
        sys.exit(1)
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
    Pushes the version bump commit to origin (GitHub) and gitee (mirror).
    Includes retry logic for gitee (up to 3 attempts, 30s sleep).
    """
    print_step(10, "Push the bump to remotes (origin and gitee)")
    subprocess.run(["git", "push", "origin"], check=True)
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
    time.sleep(60)
    verify_new_build()
    push_bump()
    print("SUCCESS")

if __name__ == "__main__":
    main()

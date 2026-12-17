import argparse
import sys

import qlat_utils as q

def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Display contents of lat data files (legacy .lat format; "
            "old pickles are not supported)."
        )
    )
    parser.add_argument(
        "filenames",
        nargs="+",
        help="Lat data files to display",
    )
    args, _ = parser.parse_known_args()
    return args

def main():
    sys_args = parse_args()
    for fn in sys_args.filenames:
        try:
            ld = q.load_lat_data(fn)
        except (OSError, ValueError, TypeError, RuntimeError) as exc:
            sys.stderr.write(f"lat-io-glimpse: cannot load '{fn}': {exc}\n")
            return 1
        sys.stdout.write(f"# '{fn}'\n")
        sys.stdout.write(ld.show())
    return 0

if __name__ == "__main__":
    sys.exit(main())

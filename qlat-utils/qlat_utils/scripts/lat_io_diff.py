import argparse
import sys

import qlat_utils as q

def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Compare two lat data files and show differences "
            "(legacy .lat format; old pickles are not supported)."
        )
    )
    parser.add_argument(
        "filenames",
        nargs=2,
        help="Two lat data files to compare",
    )
    args, _ = parser.parse_known_args()
    return args

def load_lat_data_for_diff(fn):
    try:
        return q.load_lat_data(fn)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        sys.stderr.write(f"lat-io-diff: cannot load '{fn}': {exc}\n")
        return None

def main():
    sys_args = parse_args()
    filenames = sys_args.filenames
    ld1 = load_lat_data_for_diff(filenames[0])
    if ld1 is None:
        return 1
    ld2 = load_lat_data_for_diff(filenames[1])
    if ld2 is None:
        return 1
    if ld1.dtype != ld2.dtype:
        sys.stderr.write(
            "lat-io-diff: inferred dtypes differ: "
            f"'{filenames[0]}' is {ld1.dtype.to_str()}, "
            f"'{filenames[1]}' is {ld2.dtype.to_str()}; "
            "convert one file explicitly with astype(dtype) before comparing\n"
        )
        return 1
    try:
        diff = ld1 - ld2
    except (TypeError, ValueError) as exc:
        sys.stderr.write(f"lat-io-diff: cannot compare files: {exc}\n")
        return 1
    print(f"{q.qnorm(diff)}")
    print(f"{q.qnorm(ld1)}")
    print(f"{q.qnorm(ld2)}")
    return 0

if __name__ == "__main__":
    sys.exit(main())

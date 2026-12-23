#!/usr/bin/env python3

import argparse
import glob
import pickle
import sys

from qlat_scripts.v1 import (
    is_test,
    make_psel_from_weight,
)

import qlat as q

usage = f"""
{__file__} --test
# Generate some test data and then perform the conversion.
{__file__} --usage
# Show this message.
{""}
{__file__} --grid XX.XX.XX.XX --src PATH_SRC --dst PATH_DST
# Convert all "*.txt" point-selection files in ``PATH_SRC'' to "*.lati" files in ``PATH_DST'' with ``total_site'' given by ``--grid''.
# E.g.: {__file__} --grid 4.4.4.8 --src results/test-4nt8/point-selection --dst results/test-4nt8/points-selection
"""

@q.timer
def mk_psel(total_site, rate, rs):
    geo = q.Geometry(total_site)
    f_weight = q.Field(q.DataType.RealD, geo, 1)
    f_weight.set_unit()
    f_rand_01 = q.Field(q.DataType.RealD, geo, 1)
    f_rand_01.set_rand(rs, 1.0, 0.0)
    psel = make_psel_from_weight(f_weight, f_rand_01, rate)
    return psel

@q.timer(is_timer_fork=True)
def gen_test_data():
    total_site_str = "4.4.4.8"
    total_site = q.parse_grid_coordinate_str(total_site_str)
    path_src = "results/test-4nt8/point-selection"
    path_dst = "results/test-4nt8/points-selection"
    rate = 0.2
    traj_list = list(range(1000, 2000, 100))
    for traj in traj_list:
        rs = q.RngState(f"test-4nt8-{traj}")
        psel = mk_psel(total_site, rate, rs)
        psel.save(f"{path_src}/traj-{traj}.txt")
    return total_site_str, path_src, path_dst

@q.timer(is_timer_fork=True)
def run_conversion(total_site, path_dst, path_src):
    geo = q.Geometry(total_site)
    fn_list = glob.glob("*.txt", root_dir=path_src)
    fn_list.sort()
    for fn in fn_list:
        name = fn.removesuffix(".txt")
        fn_src = f"{path_src}/{name}.txt"
        fn_dst = f"{path_dst}/{name}.lati"
        psel = q.PointsSelection()
        psel.load(fn_src, geo=geo)
        psel.save(fn_dst)
        if is_test():
            psel_load = q.PointsSelection()
            psel_load.load(fn_dst)
            assert pickle.dumps(psel_load) == pickle.dumps(psel)
            q.json_results_append(f"fn_src={fn_src}")
            q.json_results_append(f"fn_dst={fn_dst}")
            q.json_results_append(f"hash(psel)={q.hash_sha256(psel)}")
            psel_str = f"{psel.total_site} {psel[:].tolist()}"
            q.displayln_info(f"psel: {psel_str}")

@q.timer(is_timer_fork=True)
def run(sys_args):
    total_site_str = sys_args.grid
    path_src = sys_args.src
    path_dst = sys_args.dst
    if is_test():
        assert total_site_str is None
        assert path_src is None
        assert path_dst is None
        q.displayln_info(f"Usage:{usage}")
        q.displayln_info("Will now generate test data and run conversion.")
        total_site_str, path_src, path_dst = gen_test_data()
    else:
        assert isinstance(total_site_str, str)
        assert path_src is not None
        assert path_dst is not None
    total_site = q.parse_grid_coordinate_str(total_site_str)
    run_conversion(total_site, path_dst, path_src)

def parse_args():
    parser = argparse.ArgumentParser(description="Convert psel txt to lati.")
    parser.add_argument(
        "--usage",
        action="store_true",
        default=False,
        help="Show usage",
    )
    parser.add_argument(
        "--grid",
        type=str,
        default=None,
        help="Grid size (e.g. '4.4.4.8')",
    )
    parser.add_argument(
        "--src",
        type=str,
        default=None,
        help="Source directory for psel txt files",
    )
    parser.add_argument(
        "--dst",
        type=str,
        default=None,
        help="Destination directory for psel lati files",
    )
    args, _ = parser.parse_known_args()
    return args

if __name__ == "__main__":
    sys_args = parse_args()
    if sys_args.usage:
        q.displayln_info(f"Usage:{usage}")
        sys.exit()
    q.begin_with_mpi()
    run(sys_args)
    q.timer_display()
    if is_test():
        q.check_log_json(__file__, check_eps=1e-10)
    q.end_with_mpi()
    q.displayln_info("CHECK: finished successfully.")

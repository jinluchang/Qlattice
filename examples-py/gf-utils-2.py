#!/usr/bin/env python3

import numpy as np

import qlat as q

def check_input_preserved(gf, sig_before):
    assert np.all(q.get_data_sig_arr(gf, q.RngState(), 3) == sig_before)

size_node_list = [
    [1, 1, 1, 1],
    [1, 1, 1, 2],
    [1, 1, 1, 4],
    [1, 1, 1, 8],
    [2, 2, 2, 2],
    [2, 2, 2, 4],
]

q.begin_with_mpi(size_node_list)

rs = q.RngState("seed")

total_site = q.Coordinate(
    [
        4,
        4,
        4,
        8,
    ]
)
geo = q.Geometry(total_site)
gf = q.GaugeField(geo)
gf.set_rand(rs.split("gf-init"), 0.5, 10)
q.json_results_append("gf-init plaq", gf.plaq(), 1e-8)
q.json_results_append("gf-init", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8)
gf0 = gf.copy()

gf.assign(gf0)
sig_before = q.get_data_sig_arr(gf, q.RngState(), 3)
gf_bs = q.gf_stout_smear_block(gf, q.Coordinate(), 0.1)
check_input_preserved(gf, sig_before)
q.json_results_append("gf_block_stout_smear after plaq", gf_bs.plaq(), 1e-8)
q.json_results_append(
    "gf_block_stout_smear after", q.get_data_sig_arr(gf_bs, q.RngState(), 3), 1e-8
)

gf.assign(gf0)
gf_bs = q.gf_stout_smear_block(
    gf,
    q.Coordinate(
        [
            2,
            2,
            2,
            2,
        ]
    ),
    0.1,
)
q.json_results_append("gf_block_stout_smear after block plaq", gf_bs.plaq(), 1e-8)
q.json_results_append(
    "gf_block_stout_smear after block", q.get_data_sig_arr(gf_bs, q.RngState(), 3), 1e-8
)

gf.assign(gf0)
gf_bs = q.gf_stout_smear_block(
    gf,
    q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    0.1,
)
q.json_results_append("gf_block_stout_smear after block 4 plaq", gf_bs.plaq(), 1e-8)
q.json_results_append(
    "gf_block_stout_smear after block 4",
    q.get_data_sig_arr(gf_bs, q.RngState(), 3),
    1e-8,
)

gf.assign(gf0)
sig_before = q.get_data_sig_arr(gf, q.RngState(), 3)
gf_stout = q.gf_stout_smear(gf, 0.1, 3)
check_input_preserved(gf, sig_before)
q.json_results_append("gf_stout_smear plaq", gf_stout.plaq(), 1e-8)
q.json_results_append(
    "gf_stout_smear", q.get_data_sig_arr(gf_stout, q.RngState(), 3), 1e-8
)

gf.assign(gf0)
gf_stout = q.gf_stout_smear(gf, 0.1, 5)
q.json_results_append("gf_stout_smear steps=5 plaq", gf_stout.plaq(), 1e-8)
q.json_results_append(
    "gf_stout_smear steps=5", q.get_data_sig_arr(gf_stout, q.RngState(), 3), 1e-8
)

gf.assign(gf0)
sig_before = q.get_data_sig_arr(gf, q.RngState(), 3)
gf_hyp = q.gf_hyp_smear(gf, 0.75, 0.6, 0.3, num_step=2)
check_input_preserved(gf, sig_before)
q.json_results_append("gf_hyp_smear num_step=2 plaq", gf_hyp.plaq(), 1e-8)

gf.assign(gf0)
gf = gf.shift(
    q.Coordinate(
        [
            1,
            2,
            3,
            4,
        ]
    ),
)
q.json_results_append("field_shift plaq", gf.plaq(), 1e-8)
q.json_results_append("field_shift", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8)

gf.assign(gf0)
gf_sig_before = q.get_data_sig_arr(gf, q.RngState(), 3)
gf_shifted = gf.shift(
    q.Coordinate(
        [
            1,
            2,
            3,
            4,
        ]
    ),
)
gf_sig_after = q.get_data_sig_arr(gf, q.RngState(), 3)
q.json_results_append(
    "field_shift preserves input",
    np.array(
        [
            gf_sig_before,
            gf_sig_after,
        ]
    ),
)
assert np.all(gf_sig_before == gf_sig_after)

gf.assign(gf0)
sig_before = q.get_data_sig_arr(gf, q.RngState(), 3)
gf_ls = q.gf_stout_smear_local(
    gf,
    q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    0.1,
)
check_input_preserved(gf, sig_before)
q.json_results_append("gf_local_stout_smear after block 4 plaq", gf_ls.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear after block 4",
    q.get_data_sig_arr(gf_ls, q.RngState(), 3),
    1e-8,
)

gf.assign(gf0)
gf_ls = q.gf_stout_smear_local(
    gf,
    q.Coordinate(
        [
            2,
            2,
            2,
            2,
        ]
    ),
    0.1,
)
q.json_results_append("gf_local_stout_smear after block 2 plaq", gf_ls.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear after block 2",
    q.get_data_sig_arr(gf_ls, q.RngState(), 3),
    1e-8,
)

fc = q.Field(q.DataType.Char, geo, 1)
fc[:] = np.arange(len(fc[:]))[:, None]
fc_init = fc[:].copy()
fc_list = q.shuffle_field_char(
    fc,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
q.json_results_append(f"shuffle_field_char {len(fc_list)}")
fc[:] = 0
q.shuffle_field_char_back(
    fc,
    fc_list,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
assert np.all(fc[:] == fc_init)

gf.assign(gf0)
gf_list = q.shuffle_field(
    gf,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
q.json_results_append(f"shuffle_field {len(gf_list)}")
gf_list = [
    q.gf_stout_smear_local(
        gf_local,
        q.Coordinate(
            [
                2,
                2,
                2,
                2,
            ]
        ),
        0.1,
    )
    for gf_local in gf_list
]
q.shuffle_field_back(
    gf,
    gf_list,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
q.json_results_append("gf_local_stout_smear plaq", gf.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gt = q.GaugeTransform(geo)
gt.set_rand(rs.split("gt-init"), 0.5, 2)
q.json_results_append("gt-init", q.get_data_sig_arr(gt, q.RngState(), 3), 1e-8)
gt_inv = gt.inv()
q.json_results_append("gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8)

gf_gt = gt * gf
q.json_results_append("gf_gt", q.get_data_sig_arr(gf_gt, q.RngState(), 3), 1e-8)

gt1 = gt * gt_inv
q.json_results_append("gt1", q.get_data_sig_arr(gt1, q.RngState(), 3), 1e-8)

prop = q.Prop(geo)
prop.set_rand_g(rs.split("prop-init"), 0.0, 0.5)
q.json_results_append("prop", q.get_data_sig_arr(prop, q.RngState(), 3), 1e-8)

prop_gt = gt * prop
q.json_results_append("prop_gt", q.get_data_sig_arr(prop_gt, q.RngState(), 3), 1e-8)

psel = q.PointsSelection()
psel.set_rand(geo.total_site, 16, rs.split("psel"))
sp_prop = q.PselProp(psel)
sp_prop.assign(prop)
q.json_results_append("sp_prop", q.get_data_sig_arr(sp_prop, q.RngState(), 3), 1e-8)

sp_prop_gt = gt * sp_prop
q.json_results_append(
    "sp_prop_gt", q.get_data_sig_arr(sp_prop_gt, q.RngState(), 3), 1e-8
)
sp_prop_gt.set_zero()
sp_prop_gt.assign(prop_gt)
q.json_results_append(
    "sp_prop_gt 2", q.get_data_sig_arr(sp_prop_gt, q.RngState(), 3), 1e-8
)

fsel = q.FieldSelection(psel)
s_prop = q.SelProp(fsel)
s_prop.assign(prop)
q.json_results_append("s_prop", q.get_data_sig_arr(s_prop, q.RngState(), 3), 1e-8)

s_prop_gt = gt * s_prop
q.json_results_append("s_prop_gt", q.get_data_sig_arr(s_prop_gt, q.RngState(), 3), 1e-8)

s_prop_gt.set_zero()
s_prop_gt.assign(prop_gt)
q.json_results_append(
    "s_prop_gt 2", q.get_data_sig_arr(s_prop_gt, q.RngState(), 3), 1e-8
)

ff4d = q.FermionField4d(geo)
ff4d.set_rand_g(rs.split("ff-init"), 0.0, 1.0)
q.json_results_append("ff4d", q.get_data_sig_arr(ff4d, q.RngState(), 3), 1e-8)

ff4d_gt = gt * ff4d
q.json_results_append("ff4d_gt", q.get_data_sig_arr(ff4d_gt, q.RngState(), 3), 1e-8)

gf.assign(gf0)
gf_list = q.shuffle_field(
    gf,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
geo_list = [gf_local.geo for gf_local in gf_list]
rs_gt_tree = rs.split("gt_tree")
f_dir_list = [
    q.mk_local_tree_gauge_f_dir(
        geo,
        q.Coordinate(
            [
                2,
                2,
                2,
                2,
            ]
        ),
        False,
        rs_gt_tree,
    )
    for geo in geo_list
]
gt_inv_list = []
q.json_results_append(f"shuffle_field {len(gf_list)}")
for index, (gf_local, f_dir) in enumerate(zip(gf_list, f_dir_list)):
    for step in range(1):
        gf_local = q.gf_stout_smear_local(
            gf_local,
            q.Coordinate(
                [
                    2,
                    2,
                    2,
                    2,
                ]
            ),
            0.1,
        )
    gf_list[index] = gf_local
    gt_inv = q.gt_local_tree_gauge(gf_local, f_dir, 4)
    gt_inv_list.append(gt_inv)
q.shuffle_field_back(
    gf,
    gf_list,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
q.json_results_append("gf_local_stout_smear plaq", gf.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)
q.json_results_append("gf_local_stout_smear trace", gf.link_trace(), 1e-8)

gt_inv = q.GaugeTransform(geo)
q.shuffle_field_back(
    gt_inv,
    gt_inv_list,
    q.Coordinate(
        [
            2,
            2,
            2,
            4,
        ]
    ),
)
q.json_results_append("gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8)

gt = gt_inv.inv()
gf.assign(gt * gf)
q.json_results_append("gf_local_stout_smear gt plaq", gf.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear gt", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)
q.json_results_append("gf_local_stout_smear gt trace", gf.link_trace(), 1e-8)

gf.assign(gf0)
f_dir_list = None
gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            2,
            2,
            2,
            2,
        ]
    ),
    is_uniform=False,
    stout_smear_step_size=0.1,
    num_smear_step=1,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8
)
q.json_results_append("gf", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8)

gf.assign(gf0)
f_dir_list = None
gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            2,
            2,
            2,
            2,
        ]
    ),
    new_size_node=q.Coordinate(
        [
            1,
            1,
            1,
            2,
        ]
    ),
    is_uniform=False,
    stout_smear_step_size=0.1,
    num_smear_step=1,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8
)
q.json_results_append("gf", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8)

gt = gt_inv.inv()
gf.assign(gt * gf)
q.json_results_append("gf_local_stout_smear gt_block_tree_gauge plaq", gf.plaq(), 1e-8)
q.json_results_append(
    "gf_local_stout_smear gt_block_tree_gauge",
    q.get_data_sig_arr(gf, q.RngState(), 3),
    1e-8,
)
q.json_results_append(
    "gf_local_stout_smear gt_block_tree_gauge trace", gf.link_trace(), 1e-8
)

gf.assign(gf0)

f_dir_list = None
gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    is_uniform=False,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge 4 gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8
)
q.json_results_append(
    "gf after gt_block_tree_gauge", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gf = gt_inv.inv() * gf
q.json_results_append(
    "gf gt transformed", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    is_uniform=False,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge 4 gt_inv 2nd",
    q.get_data_sig_arr(gt_inv, q.RngState(), 3),
    1e-8,
)
q.json_results_append(
    "gf after gt_block_tree_gauge 2nd", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gf = gt_inv.inv() * gf
q.json_results_append(
    "gf gt transformed 2nd", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

q.json_results_append("test gt_block_tree_gauge again with is_uniform=True")

gf.assign(gf0)

f_dir_list = None
gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    is_uniform=True,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge 4 gt_inv", q.get_data_sig_arr(gt_inv, q.RngState(), 3), 1e-8
)
q.json_results_append(
    "gf after gt_block_tree_gauge", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gf = gt_inv.inv() * gf
q.json_results_append(
    "gf gt transformed", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gt_inv, f_dir_list = q.gt_block_tree_gauge(
    gf,
    block_site=q.Coordinate(
        [
            4,
            4,
            4,
            4,
        ]
    ),
    is_uniform=True,
    f_dir_list=f_dir_list,
    rs_f_dir=rs.split("gt_tree"),
)
q.json_results_append(
    "gt_block_tree_gauge 4 gt_inv 2nd",
    q.get_data_sig_arr(gt_inv, q.RngState(), 3),
    1e-8,
)
q.json_results_append(
    "gf after gt_block_tree_gauge 2nd", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gf = gt_inv.inv() * gf
q.json_results_append(
    "gf gt transformed 2nd", q.get_data_sig_arr(gf, q.RngState(), 3), 1e-8
)

gm = q.GaugeMomentum(geo)
gm.set_rand(rs.split("gm-init"), 1.0)
q.json_results_append("gm", q.get_data_sig_arr(gm, q.RngState(), 3), 1e-8)

gm = q.GaugeMomentum(geo)
gm.set_rand(rs.split("gm-init"), 1.0)
q.json_results_append("gm", q.get_data_sig_arr(gm, q.RngState(), 3), 1e-8)

basis = q.Field(q.DataType.RealD)
q.set_basis_from_anti_hermitian_matrix(basis, gm)
q.json_results_append("basis", q.get_data_sig_arr(basis, q.RngState(), 3), 1e-8)

gm.set_unit()
q.set_anti_hermitian_matrix_from_basis(gm, basis)
q.json_results_append("gm", q.get_data_sig_arr(gm, q.RngState(), 3), 1e-8)

q.timer_display()
if q.is_test():
    q.check_log_json(__file__, check_eps=1e-5)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")

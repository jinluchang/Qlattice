#!/usr/bin/env python3

check_eps = 1e-12

import qlat as q

q.begin_with_mpi()

total_site = q.Coordinate(
    [
        4,
        4,
        4,
        8,
    ]
)
geo = q.Geometry(total_site)
multiplicity = 3

rs = q.RngState("seed")

rsi = rs.split(f"{geo.id_node}")

n_points = 16
psel = q.PointsSelection()
psel.set_rand(total_site, n_points, rs)

n_per_tslice = 4
fsel = q.FieldSelection(geo)
fsel.set_rand(total_site, n_per_tslice, rs)
fsel.add_psel(psel)

q.json_results_append(f"selected-convert-io: geo.show()={geo.show()}")
q.json_results_append(
    f"selected-convert-io: psel.points_dist_type={psel.points_dist_type}"
)
q.json_results_append(f"fsel.n_elems = {fsel.n_elems}")

f1 = q.Field(q.DataType.ComplexD, geo, multiplicity)
f2 = q.Field(q.DataType.ComplexF, geo, multiplicity)
f3 = q.Field(q.DataType.RealD, geo, multiplicity)
f4 = q.Field(q.DataType.RealF, geo, multiplicity)

sf1 = q.SelectedField(q.DataType.ComplexD, fsel, multiplicity)
sf2 = q.SelectedField(q.DataType.ComplexF, fsel, multiplicity)
sf3 = q.SelectedField(q.DataType.RealD, fsel, multiplicity)
sf4 = q.SelectedField(q.DataType.RealF, fsel, multiplicity)

sp1 = q.SelectedPoints(q.DataType.ComplexD, psel, multiplicity)
sp2 = q.SelectedPoints(q.DataType.ComplexF, psel, multiplicity)
sp3 = q.SelectedPoints(q.DataType.RealD, psel, multiplicity)
sp4 = q.SelectedPoints(q.DataType.RealF, psel, multiplicity)

f1.set_zero()
f2.set_zero()
f3.set_zero()
f4.set_zero()

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

sf1.set_zero()
sf2.set_zero()
sf3.set_zero()
sf4.set_zero()

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

sp1.set_zero()
sp2.set_zero()
sp3.set_zero()
sp4.set_zero()

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

f1.set_rand(rs)
f2.set_rand(rs)
f3.set_rand(rs)
f4.set_rand(rs)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

q.json_results_append(
    "q.glb_sum(q.get_data_sig(f1[:], rs))",
    q.glb_sum(q.get_data_sig(f1[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(f2[:], rs))",
    q.glb_sum(q.get_data_sig(f2[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(f3[:], rs))",
    q.glb_sum(q.get_data_sig(f3[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(f4[:], rs))",
    q.glb_sum(q.get_data_sig(f4[:], rsi)),
    check_eps,
)

sf1.set_rand(rs)
sf2.set_rand(rs)
sf3.set_rand(rs)
sf4.set_rand(rs)

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

q.json_results_append(
    "q.glb_sum(q.get_data_sig(sf1[:], rs))",
    q.glb_sum(q.get_data_sig(sf1[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sf2[:], rs))",
    q.glb_sum(q.get_data_sig(sf2[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sf3[:], rs))",
    q.glb_sum(q.get_data_sig(sf3[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sf4[:], rs))",
    q.glb_sum(q.get_data_sig(sf4[:], rsi)),
    check_eps,
)

sp1.set_rand(rs)
sp2.set_rand(rs)
sp3.set_rand(rs)
sp4.set_rand(rs)

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

q.json_results_append(
    "q.glb_sum(q.get_data_sig(sp1[:], rs))",
    q.glb_sum(q.get_data_sig(sp1[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sp2[:], rs))",
    q.glb_sum(q.get_data_sig(sp2[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sp3[:], rs))",
    q.glb_sum(q.get_data_sig(sp3[:], rsi)),
    check_eps,
)
q.json_results_append(
    "q.glb_sum(q.get_data_sig(sp4[:], rs))",
    q.glb_sum(q.get_data_sig(sp4[:], rsi)),
    check_eps,
)

f1.set_rand_g(rs)
f2.set_rand_g(rs)
f3.set_rand_g(rs)
f4.set_rand_g(rs)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

sf1.set_rand_g(rs)
sf2.set_rand_g(rs)
sf3.set_rand_g(rs)
sf4.set_rand_g(rs)

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

sp1.set_rand_g(rs)
sp2.set_rand_g(rs)
sp3.set_rand_g(rs)
sp4.set_rand_g(rs)

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

q.json_results_append(f"f1[:].shape={f1[:].shape}")
q.json_results_append(f"f1[:].dtype={f1[:].dtype}")

q.json_results_append(f"f2[:].shape={f2[:].shape}")
q.json_results_append(f"f2[:].dtype={f2[:].dtype}")

q.json_results_append(f"f3[:].shape={f3[:].shape}")
q.json_results_append(f"f3[:].dtype={f3[:].dtype}")

q.json_results_append(f"f4[:].shape={f4[:].shape}")
q.json_results_append(f"f4[:].dtype={f4[:].dtype}")

q.json_results_append(f"sf1[:].shape={sf1[:].shape}")
q.json_results_append(f"sf1[:].dtype={sf1[:].dtype}")

q.json_results_append(f"sf2[:].shape={sf2[:].shape}")
q.json_results_append(f"sf2[:].dtype={sf2[:].dtype}")

q.json_results_append(f"sf3[:].shape={sf3[:].shape}")
q.json_results_append(f"sf3[:].dtype={sf3[:].dtype}")

q.json_results_append(f"sf4[:].shape={sf4[:].shape}")
q.json_results_append(f"sf4[:].dtype={sf4[:].dtype}")

q.json_results_append(f"sp1[:].shape={sp1[:].shape}")
q.json_results_append(f"sp1[:].dtype={sp1[:].dtype}")

q.json_results_append(f"sp2[:].shape={sp2[:].shape}")
q.json_results_append(f"sp2[:].dtype={sp2[:].dtype}")

q.json_results_append(f"sp3[:].shape={sp3[:].shape}")
q.json_results_append(f"sp3[:].dtype={sp3[:].dtype}")

q.json_results_append(f"sp4[:].shape={sp4[:].shape}")
q.json_results_append(f"sp4[:].dtype={sp4[:].dtype}")

f1.save("results/f1.field")
f1r = q.Field(q.DataType.ComplexD)
f1r.load("results/f1.field")
f1r -= f1
q.json_results_append("f1r.qnorm()", f1r.qnorm(), check_eps)

f3.save("results/f3.field")
f3r = q.Field(q.DataType.RealD)
f3r.load("results/f3.field")
f3r -= f3
q.json_results_append("f3r.qnorm()", f3r.qnorm(), check_eps)

sf1.save("results/sf1.sfield")
sf1r = q.SelectedField(q.DataType.ComplexD, fsel)
sf1r.load("results/sf1.sfield")
sf1r -= sf1
q.json_results_append("sf1r.qnorm()", sf1r.qnorm(), check_eps)

sf3.save("results/sf3.sfield")
sf3r = q.SelectedField(q.DataType.RealD, fsel)
sf3r.load("results/sf3.sfield")
sf3r -= sf3
q.json_results_append("sf3r.qnorm()", sf3r.qnorm(), check_eps)

sp1.save("results/sp1.lat")
sp1r = q.SelectedPoints(q.DataType.ComplexD, psel)
sp1r.load("results/sp1.lat")
sp1r -= sp1
q.json_results_append("sp1r.qnorm()", sp1r.qnorm(), check_eps)

sp2.save("results/sp2.latf")
sp2r = q.SelectedPoints(q.DataType.ComplexF, psel)
sp2r.load("results/sp2.latf")
sp2r -= sp2
q.json_results_append("sp2r.qnorm()", sp2r.qnorm(), check_eps)

sp3.save("results/sp3.lat")
sp3r = q.SelectedPoints(q.DataType.RealD, psel)
sp3r.load("results/sp3.lat")
sp3r -= sp3
q.json_results_append("sp3r.qnorm()", sp3r.qnorm(), check_eps)

sp4.save("results/sp4.latf")
sp4r = q.SelectedPoints(q.DataType.RealF, psel)
sp4r.load("results/sp4.latf")
sp4r -= sp4
q.json_results_append("sp4r.qnorm()", sp4r.qnorm(), check_eps)

sf1.assign(f1)
sf2.assign(f2)
sf3.assign(f3)
sf4.assign(f4)

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

sp1.assign(f1)
sp2.assign(f2)
sp3.assign(f3)
sp4.assign(f4)

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

sp1.set_zero()
sp2.set_zero()
sp3.set_zero()
sp4.set_zero()

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

sp1.assign(sf1)
sp2.assign(sf2)
sp3.assign(sf3)
sp4.assign(sf4)

q.json_results_append("q.get_data_sig(sp1, rs)", q.get_data_sig(sp1, rs), check_eps)
q.json_results_append("q.get_data_sig(sp2, rs)", q.get_data_sig(sp2, rs), check_eps)
q.json_results_append("q.get_data_sig(sp3, rs)", q.get_data_sig(sp3, rs), check_eps)
q.json_results_append("q.get_data_sig(sp4, rs)", q.get_data_sig(sp4, rs), check_eps)

# Keep other values in field unchanged

f1.assign(sf1)
f2.assign(sf2)
f3.assign(sf3)
f4.assign(sf4)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

# Keep other values in field unchanged

f1.assign(sp1)
f2.assign(sp2)
f3.assign(sp3)
f4.assign(sp4)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

# Keep other values in selected field unchanged

sf1.assign(sp1)
sf2.assign(sp2)
sf3.assign(sp3)
sf4.assign(sp4)

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

f1.set_zero()
f2.set_zero()
f3.set_zero()
f4.set_zero()

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

f1.assign(sf1)
f2.assign(sf2)
f3.assign(sf3)
f4.assign(sf4)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

f1.set_zero()
f2.set_zero()
f3.set_zero()
f4.set_zero()

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

f1.assign(sp1)
f2.assign(sp2)
f3.assign(sp3)
f4.assign(sp4)

q.json_results_append("q.get_data_sig(f1, rs)", q.get_data_sig(f1, rs), check_eps)
q.json_results_append("q.get_data_sig(f2, rs)", q.get_data_sig(f2, rs), check_eps)
q.json_results_append("q.get_data_sig(f3, rs)", q.get_data_sig(f3, rs), check_eps)
q.json_results_append("q.get_data_sig(f4, rs)", q.get_data_sig(f4, rs), check_eps)

sf1.set_zero()
sf2.set_zero()
sf3.set_zero()
sf4.set_zero()

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

sf1.assign(sp1)
sf2.assign(sp2)
sf3.assign(sp3)
sf4.assign(sp4)

q.json_results_append("q.get_data_sig(sf1, rs)", q.get_data_sig(sf1, rs), check_eps)
q.json_results_append("q.get_data_sig(sf2, rs)", q.get_data_sig(sf2, rs), check_eps)
q.json_results_append("q.get_data_sig(sf3, rs)", q.get_data_sig(sf3, rs), check_eps)
q.json_results_append("q.get_data_sig(sf4, rs)", q.get_data_sig(sf4, rs), check_eps)

q.check_all_files_crc32_info("results")
q.timer_display()
if q.is_test():
    q.check_log_json(__file__)
q.end_with_mpi()
q.displayln_info("CHECK: finished successfully.")

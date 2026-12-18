# C++ declarations of the gauge-fixing implementation.

from qlat_utils.everything cimport *

from . cimport everything as cc

cdef extern from "qlat/gauge-fixing.h" namespace "qlat":

    cdef cppclass GaugeFixingInfo:
        Bool converged
        Int n_iter
        Int max_iter
        RealD eps
        RealD alpha
        RealD functional
        RealD divergence
        std_vector[RealD] functional_list
        std_vector[RealD] divergence_list

    RealD gf_gauge_functional(const cc.GaugeField& gf, const std_vector[Int]& dirs) except +qlat_latdata_handler

    RealD gf_gauge_divergence(const cc.GaugeField& gf, const std_vector[Int]& dirs) except +qlat_latdata_handler

    RealD gf_gauge_unitarity_error(const cc.Field[cc.ColorMatrix]& f) except +qlat_latdata_handler

    GaugeFixingInfo gf_fix_gauge(cc.GaugeTransform& gt, const cc.GaugeField& gf, const std_vector[Int]& dirs, const Int max_iter, const RealD eps, const RealD alpha, const Bool verbose, const Int check_every) except +qlat_latdata_handler

    GaugeFixingInfo gf_fix_landau_gauge(cc.GaugeTransform& gt, const cc.GaugeField& gf, const Int max_iter, const RealD eps, const RealD alpha, const Bool verbose, const Int check_every) except +qlat_latdata_handler

    GaugeFixingInfo gf_fix_coulomb_gauge(cc.GaugeTransform& gt, const cc.GaugeField& gf, const Int max_iter, const RealD eps, const RealD alpha, const Bool verbose, const Int check_every) except +qlat_latdata_handler

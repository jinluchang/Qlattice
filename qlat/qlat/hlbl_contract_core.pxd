from . cimport everything as cc

cdef class CurrentMomentsCore:
    cdef cc.CurrentMomentsWilsonMatrix xx

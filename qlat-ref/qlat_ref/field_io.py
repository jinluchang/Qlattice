"""
Module ``qlat_ref.field_io``
============================\n
Pure-NumPy reference implementation of qlat's field and selection I/O
formats.  It covers the frozen local field format, the distributed/QAR
field directory (``new_size_node``), the shuffled archive format and its QAR
index, selected fields (local and sparse archive), :class:`FieldSelection` /
:class:`PointsSelection` / :class:`SelectedPoints`, and LatData-backed
selected-point formats.\n
The public API mirrors the new qlat clean I/O surface::\n
    Field.save(target, field_name=None, *, precision=None, endian="auto",
               new_size_node=None, skip_if_exists=False) -> int
    Field.load(source, field_name=None, *, precision=None, endian="auto",
               new_size_node=None) -> int\n
and the analogous :class:`SelectedField` methods.  ``precision`` is
``None`` / ``"double"`` / ``"float"``; ``endian`` is ``"auto"`` /
``"native"`` / ``"little"`` / ``"big"``.  Local-file ``endian="auto"`` is
big-endian, shuffled-archive ``endian="auto"`` is little-endian, and the
endian word width follows the stored precision.  All twenty-three canonical field
element types are supported; :class:`SelectedPoints` uses its own LatData
format for all twenty-three types as well (Char via LatData Char, and every
field type mapped generically with m=multiplicity and
v=sizeof(element)/itemsize(base): e.g. Coordinate via Int v=4, CoordinateD via
RealD v=4, AdjointColorMatrix via RealD v=64, and the single-precision matrix/
vector types via ComplexF with their component counts).\n
The format itself is unchanged from the old qlat C++ implementation; writes
for the pre-existing formats are byte-identical to the fixture corpus.\n
Documentation: ``docs/qlat-ref/qlat_ref_overview.md``\\n
.. note:: Update the documentation when updating this source file.
"""

import hashlib
import os
import struct
import sys
import time
import zlib

import numpy as np

from .base import Coordinate, Geometry
from .data_type import DataType, get_dtype
from .lat_data import (
    LatData,
    LatDim,
    _parse_lat_bytes,
    load_lat_data,
    save_lat_data,
)

__all__ = [
    "Field",
    "FieldSelection",
    "PointsSelection",
    "SelectedField",
    "SelectedPoints",
    "ShuffledFieldsReader",
    "ShuffledFieldsWriter",
    "fields_build_index",
    "fields_has_duplicates",
    "is_matching_fsel",
    "lat_data_from_points_selection",
    "list_fields",
    "load_cps_prop_double",
    "load_fields",
    "load_grid_prop_double",
    "load_grid_prop_float",
    "load_lat_data",
    "load_points_selection",
    "open_fields",
    "points_selection_from_lat_data",
    "save_cps_prop_double",
    "save_fields",
    "save_grid_prop_double",
    "save_grid_prop_float",
    "save_lat_data",
    "save_points_selection",
]

_NATIVE_BIG = sys.byteorder == "big"
_RANK_PSEL_DEFAULT = 1024 * 1024 * 1024 * 1024 * 1024  # 1024**5
_QAR_HEADER = "#!/usr/bin/env qar-glimpse\n\n".encode("ascii")
_QAR_IDX_HEADER = "#!/usr/bin/env qar-idx-glimpse\n\n".encode("ascii")

# ---------------------------------------------------------------------------
# Small coordinate/geometry helpers
# ---------------------------------------------------------------------------

def _coord(value):
    if isinstance(value, Coordinate):
        return value
    return Coordinate([int(x) for x in value])

def _coord_tuple(value):
    return tuple(int(x) for x in _coord(value))

def _product(values):
    out = 1
    for value in values:
        out *= int(value)
    return out

def _volume(value):
    return _product(_coord_tuple(value))

def _default_psel_coordinate():
    return Coordinate([0, 0, 0, 0])

def _validate_endian(endian):
    if endian not in ("auto", "native", "little", "big"):
        raise ValueError(
            "field_io: endian must be one of 'auto', 'native', 'little', 'big'"
        )

def _validate_precision(precision):
    if precision not in (None, "double", "float"):
        raise ValueError("field_io: precision must be None, 'double', or 'float'")

def _stored_big_for(endian, is_archive):
    """Return whether payload words are stored big-endian."""
    _validate_endian(endian)
    if endian == "auto":
        return not is_archive
    if endian == "little":
        return False
    if endian == "big":
        return True
    return _NATIVE_BIG  # native

def _precision_plan(dtype, precision):
    """
    Return ``(converted, word_size, stored_sizeof)`` for writing one element.
    ``converted`` is True when the stored element is a scalar float/double
    word sequence (the old raw-precision kernels); ``word_size`` is the word
    width swapped by endianness and ``stored_sizeof`` the header ``sizeof(M)``
    (meaningful only when ``converted`` is False).
    """
    _validate_precision(precision)
    if precision is None:
        return False, dtype.storage_word_size, dtype.byte_size
    if not dtype.supports_precision_io:
        raise ValueError(
            f"field_io: precision conversion is not supported for '{dtype.to_str()}'"
        )
    if precision == "float":
        if dtype.storage_word_size == 4:
            return False, 4, dtype.byte_size
        return True, 4, 4
    # precision == "double"
    if dtype.storage_word_size == 8:
        return False, 8, dtype.byte_size
    return True, 8, 8

def _leaf_numpy_dtype(dtype, stored_big):
    """Canonical leaf dtype with the requested byte order."""
    base = dtype.to_numpy()
    return base.newbyteorder(">" if stored_big else "<")

def _to_components(arr, dtype):
    """Flatten an array to the old raw numeric word sequence."""
    arr = np.ascontiguousarray(arr)
    if dtype.is_complex:
        return arr.view(np.float64 if arr.dtype.itemsize == 16 else np.float32).reshape(
            -1
        )
    return arr.reshape(-1)

def _swap_words_bytes(raw, word_size):
    """Byte-swap each word in a bytes-like buffer (or swap to native)."""
    if word_size == 1 or not raw:
        return bytes(raw)
    n = len(raw)
    if n % word_size != 0:
        raise ValueError("field_io: payload length is not a multiple of word size")
    arr = np.frombuffer(raw, dtype=np.uint8).reshape(-1, word_size)
    return np.ascontiguousarray(arr[:, ::-1]).tobytes()

def _from_storage_endian(blocks, word_size, stored_big):
    """Convert raw stored bytes (2-D blocks) to native word order."""
    blocks = np.ascontiguousarray(blocks, dtype=np.uint8)
    if word_size == 1 or stored_big == _NATIVE_BIG:
        return blocks
    n_blocks, nbytes = blocks.shape
    swapped = np.ascontiguousarray(blocks.reshape(-1, word_size)[:, ::-1]).reshape(
        n_blocks, nbytes
    )
    return swapped

def _stored_blocks(data_arr, dtype, precision, stored_big):
    """
    Encode an array of ``(n_blocks, multiplicity, *elem_shape)`` into stored
    payload blocks.\n
    Returns ``(blocks, stored_mult, stored_sizeof, word_size, converted)``
    where ``blocks`` has shape ``(n_blocks, block_bytes)`` and already carries
    the requested storage endianness.
    """
    data_arr = np.ascontiguousarray(data_arr)
    n_blocks = data_arr.shape[0]
    converted, word_size, _stored_sizeof_unused = _precision_plan(dtype, precision)
    if n_blocks == 0:
        if not converted:
            block_bytes = data_arr.shape[1] * dtype.byte_size
            return (
                np.zeros((0, block_bytes), dtype=np.uint8),
                data_arr.shape[1],
                dtype.byte_size,
                word_size,
                False,
            )
        src_words = dtype.byte_size // (8 if precision == "float" else 4)
        words_per_block = data_arr.shape[1] * src_words
        stored_sizeof = 4 if precision == "float" else 8
        return (
            np.zeros((0, words_per_block * stored_sizeof), dtype=np.uint8),
            words_per_block,
            stored_sizeof,
            word_size,
            True,
        )
    if not converted:
        leaf = _leaf_numpy_dtype(dtype, stored_big)
        raw = data_arr.astype(leaf, copy=False).tobytes()
        block_bytes = data_arr.shape[1] * dtype.byte_size
        blocks = (
            np.frombuffer(raw, dtype=np.uint8).reshape(n_blocks, block_bytes).copy()
        )
        return blocks, data_arr.shape[1], dtype.byte_size, word_size, False
    # Raw numeric-word conversion: a scalar RealF/RealD word sequence.
    comp = _to_components(data_arr, dtype)
    if comp.size % n_blocks != 0:
        raise ValueError("field_io: element word count is not uniform")
    words_per_block = comp.size // n_blocks
    target_scalar = np.dtype("<f4") if precision == "float" else np.dtype("<f8")
    native_scalar = np.dtype("f4") if precision == "float" else np.dtype("f8")
    cast = comp.astype(native_scalar, copy=False)
    stored = cast.astype(target_scalar.newbyteorder(">" if stored_big else "<"))
    stored_sizeof = 4 if precision == "float" else 8
    blocks = stored.tobytes()
    blocks = (
        np.frombuffer(blocks, dtype=np.uint8)
        .reshape(n_blocks, words_per_block * stored_sizeof)
        .copy()
    )
    return blocks, words_per_block, stored_sizeof, word_size, True

def _decode_blocks(
    blocks,
    dtype,
    precision,
    stored_big,
    *,
    stored_mult=None,
    stored_sizeof=None,
    require_sizeof_match=False,
):
    """
    Decode stored payload blocks ``(n_blocks, block_bytes)`` into canonical
    field data of shape ``(n_blocks, out_mult, *elem_shape)``.\n
    ``blocks`` are in storage byte order.  For local/header-based formats
    ``stored_mult`` and ``stored_sizeof`` may be supplied; for archive formats
    they are inferred from the block size.  Returns ``(out_arr, out_mult)``.
    """
    blocks = np.ascontiguousarray(blocks, dtype=np.uint8)
    n_blocks = blocks.shape[0]
    block_bytes = blocks.shape[1]
    converted, word_size, _ = _precision_plan(dtype, precision)
    if precision is None:
        if require_sizeof_match and stored_sizeof is not None:
            if stored_sizeof != dtype.byte_size:
                raise ValueError(
                    "field_io: stored precision/sizeof(M)=%d does not match "
                    "the receiver native precision (sizeof(M)=%d); pass an "
                    "explicit precision selector or the matching field type"
                    % (stored_sizeof, dtype.byte_size)
                )
        if stored_mult is not None:
            expected = stored_mult * (
                stored_sizeof if stored_sizeof is not None else dtype.byte_size
            )
            if expected != block_bytes:
                raise ValueError(
                    "field_io: payload block size does not match header "
                    "multiplicity and sizeof(M)"
                )
        if block_bytes % dtype.byte_size != 0:
            raise ValueError(
                "field_io: payload size is not divisible by the receiver element size"
            )
        out_mult = block_bytes // dtype.byte_size
        if stored_mult is not None and out_mult != stored_mult:
            # This only happens when stored sizeof differs and was not caught
            # above; the raw resize convention is only allowed without a
            # strict size check.
            out_mult = stored_mult
        native = _from_storage_endian(blocks, word_size, stored_big)
        arr = (
            np.frombuffer(
                np.ascontiguousarray(native).tobytes(), dtype=dtype.to_numpy()
            )
            .reshape((n_blocks, out_mult) + dtype.element_shape)
            .copy()
        )
        return arr, out_mult
    # Explicit stored precision: raw numeric words.
    if block_bytes % word_size != 0:
        raise ValueError(
            "field_io: payload size is not divisible by the stored word width %d"
            % word_size
        )
    if precision == "float" and not converted:
        # Target also uses 4-byte words: the old raw reader reinterprets the
        # payload as the receiver type (rescaling multiplicity when needed).
        native = _from_storage_endian(blocks, 4, stored_big)
        if block_bytes % dtype.byte_size != 0:
            raise ValueError(
                "field_io: payload size is not divisible by the receiver element size"
            )
        out_mult = block_bytes // dtype.byte_size
        arr = (
            np.frombuffer(
                np.ascontiguousarray(native).tobytes(), dtype=dtype.to_numpy()
            )
            .reshape((n_blocks, out_mult) + dtype.element_shape)
            .copy()
        )
        return arr, out_mult
    if precision == "double" and not converted:
        native = _from_storage_endian(blocks, 8, stored_big)
        if block_bytes % dtype.byte_size != 0:
            raise ValueError(
                "field_io: payload size is not divisible by the receiver element size"
            )
        out_mult = block_bytes // dtype.byte_size
        arr = (
            np.frombuffer(
                np.ascontiguousarray(native).tobytes(), dtype=dtype.to_numpy()
            )
            .reshape((n_blocks, out_mult) + dtype.element_shape)
            .copy()
        )
        return arr, out_mult
    # True word-precision conversion (float<->double).
    native = _from_storage_endian(blocks, word_size, stored_big)
    n_words = block_bytes // word_size
    target_word_size = dtype.storage_word_size
    target_bytes = n_words * target_word_size
    if target_bytes % dtype.byte_size != 0:
        raise ValueError(
            "field_io: converted payload size is not divisible by receiver element size"
        )
    out_mult = target_bytes // dtype.byte_size
    if precision == "float":
        src = np.frombuffer(
            np.ascontiguousarray(native).tobytes(), dtype=np.dtype("<f4")
        )
        conv = src.astype(np.dtype("<f8")).tobytes()
    else:
        src = np.frombuffer(
            np.ascontiguousarray(native).tobytes(), dtype=np.dtype("<f8")
        )
        conv = src.astype(np.dtype("<f4")).tobytes()
    arr = (
        np.frombuffer(conv, dtype=dtype.to_numpy())
        .reshape((n_blocks, out_mult) + dtype.element_shape)
        .copy()
    )
    return arr, out_mult

# ---------------------------------------------------------------------------
# Local field header helpers
# ---------------------------------------------------------------------------

def _make_field_header(dtype, total_site, multiplicity, sizeof_m, crc):
    total_site = _coord_tuple(total_site)
    return (
        "BEGIN_FIELD_HEADER\n"
        "field_version = 1.0\n"
        f"total_site[0] = {total_site[0]}\n"
        f"total_site[1] = {total_site[1]}\n"
        f"total_site[2] = {total_site[2]}\n"
        f"total_site[3] = {total_site[3]}\n"
        f"multiplicity = {int(multiplicity)}\n"
        f"sizeof(M) = {int(sizeof_m)}\n"
        f"field_crc32 = {crc & 0xFFFFFFFF:08X}\n"
        "END_HEADER\n"
    ).encode("ascii")

def _parse_field_header(raw, path="<memory>"):
    """Parse a local field header; return ``(total_site, mult, sizeof_m, crc, offset)``."""
    end_marker = b"END_HEADER\n"
    end = raw.find(end_marker)
    if not raw.startswith(b"BEGIN_FIELD_HEADER\n") or end < 0:
        raise ValueError(f"field_io: not a qlat local field file: '{path}'")
    header = raw[: end + len(end_marker)].decode("ascii")
    info = {}
    lines = header.splitlines()
    if lines[0] != "BEGIN_FIELD_HEADER" or lines[-1] != "END_HEADER":
        raise ValueError(f"field_io: malformed field header: '{path}'")
    for line in lines[1:-1]:
        if " = " not in line:
            continue
        key, value = line.split(" = ", 1)
        info[key.strip()] = value.strip()
    try:
        total_site = tuple(int(info[f"total_site[{i}]"]) for i in range(4))
        multiplicity = int(info["multiplicity"])
        sizeof_m = int(info["sizeof(M)"])
        crc = int(info["field_crc32"], 16)
    except (KeyError, ValueError):
        raise ValueError(f"field_io: malformed field header: '{path}'") from None
    return total_site, multiplicity, sizeof_m, crc, end + len(end_marker)

def _make_selected_field_header(total_site, multiplicity, sizeof_m, crc):
    total_site = _coord_tuple(total_site)
    return (
        "BEGIN_SELECTED_FIELD_HEADER\n"
        "selected_field_version = 1.0\n"
        f"total_site[0] = {total_site[0]}\n"
        f"total_site[1] = {total_site[1]}\n"
        f"total_site[2] = {total_site[2]}\n"
        f"total_site[3] = {total_site[3]}\n"
        f"multiplicity = {int(multiplicity)}\n"
        f"sizeof(M) = {int(sizeof_m)}\n"
        f"selected_field_crc32 = {crc & 0xFFFFFFFF:08X}\n"
        "END_HEADER\n"
    ).encode("ascii")

def _parse_selected_field_header(raw, path="<memory>"):
    end_marker = b"END_HEADER\n"
    end = raw.find(end_marker)
    if not raw.startswith(b"BEGIN_SELECTED_FIELD_HEADER\n") or end < 0:
        raise ValueError(f"field_io: not a qlat selected-field file: '{path}'")
    header = raw[: end + len(end_marker)].decode("ascii")
    info = {}
    lines = header.splitlines()
    if lines[0] != "BEGIN_SELECTED_FIELD_HEADER" or lines[-1] != "END_HEADER":
        raise ValueError(f"field_io: malformed selected-field header: '{path}'")
    for line in lines[1:-1]:
        if " = " not in line:
            continue
        key, value = line.split(" = ", 1)
        info[key.strip()] = value.strip()
    try:
        total_site = tuple(int(info[f"total_site[{i}]"]) for i in range(4))
        multiplicity = int(info["multiplicity"])
        sizeof_m = int(info["sizeof(M)"])
        crc = int(info["selected_field_crc32"], 16)
    except (KeyError, ValueError):
        raise ValueError(
            f"field_io: malformed selected-field header: '{path}'"
        ) from None
    return total_site, multiplicity, sizeof_m, crc, end + len(end_marker)

# ---------------------------------------------------------------------------
# Shuffle helpers for new_size_node
# ---------------------------------------------------------------------------

def _split_blocks_by_new_node(blocks, total_site, new_size_node):
    """Split full-lattice site blocks into new-node blocks (new_id order)."""
    total_site = _coord_tuple(total_site)
    new_size_node = _coord_tuple(new_size_node)
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError(
                "field_io: new_size_node must be a positive divisor of total_site"
            )
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    n_blocks = blocks.shape[0]
    block_bytes = blocks.shape[1]
    if n_blocks != _product(total_site):
        raise ValueError("field_io: site block count does not match total_site")
    arr = blocks.reshape(
        total_site[3], total_site[2], total_site[1], total_site[0], block_bytes
    )
    out = []
    num_node = _product(new_size_node)
    for new_id in range(num_node):
        coor = _coordinate_from_index(new_id, new_size_node)
        nt, nz, ny, nx = (node_site[3], node_site[2], node_site[1], node_site[0])
        ct, cz, cy, cx = coor[3], coor[2], coor[1], coor[0]
        sub = arr[
            ct * nt : (ct + 1) * nt,
            cz * nz : (cz + 1) * nz,
            cy * ny : (cy + 1) * ny,
            cx * nx : (cx + 1) * nx,
            :,
        ]
        out.append(np.ascontiguousarray(sub).reshape(-1, block_bytes))
    return out, node_site

def _join_blocks_from_new_node(node_blocks, total_site, new_size_node):
    """Inverse of :func:`_split_blocks_by_new_node`."""
    total_site = _coord_tuple(total_site)
    new_size_node = _coord_tuple(new_size_node)
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError(
                "field_io: new_size_node must be a positive divisor of total_site"
            )
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    num_node = _product(new_size_node)
    if len(node_blocks) != num_node:
        raise ValueError("field_io: number of node chunks does not match new_size_node")
    block_bytes = node_blocks[0].shape[1] if num_node else 0
    arr = np.zeros(
        (total_site[3], total_site[2], total_site[1], total_site[0], block_bytes),
        dtype=np.uint8,
    )
    for new_id in range(num_node):
        coor = _coordinate_from_index(new_id, new_size_node)
        nt, nz, ny, nx = (node_site[3], node_site[2], node_site[1], node_site[0])
        ct, cz, cy, cx = coor[3], coor[2], coor[1], coor[0]
        chunk = np.asarray(node_blocks[new_id], dtype=np.uint8)
        if chunk.shape != (nt * nz * ny * nx, block_bytes):
            raise ValueError(
                "field_io: node chunk shape mismatch for new_size_node split"
            )
        arr[
            ct * nt : (ct + 1) * nt,
            cz * nz : (cz + 1) * nz,
            cy * ny : (cy + 1) * ny,
            cx * nx : (cx + 1) * nx,
            :,
        ] = chunk.reshape(nt, nz, ny, nx, block_bytes)
    return arr.reshape(-1, block_bytes)

def _coordinate_from_index(index, size):
    size = _coord_tuple(size)
    index = int(index)
    out = []
    for mu in range(4):
        out.append(index % size[mu] if size[mu] else 0)
        index //= size[mu] if size[mu] else 1
    return tuple(out)

def _index_from_coordinate(x, size):
    size = _coord_tuple(size)
    index = 0
    for mu in range(3, -1, -1):
        index = index * size[mu] + int(x[mu])
    return index

def _new_node_geometry(total_site, new_size_node, new_id):
    total_site = _coord_tuple(total_site)
    new_size_node = _coord_tuple(new_size_node)
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    coor = _coordinate_from_index(new_id, new_size_node)
    return node_site, coor

def _site_full_index_from_node_local(new_id, local_index, total_site, new_size_node):
    node_site, coor = _new_node_geometry(total_site, new_size_node, new_id)
    local_coord = _coordinate_from_index(local_index, node_site)
    xg = tuple(local_coord[mu] + coor[mu] * node_site[mu] for mu in range(4))
    return _index_from_coordinate(xg, total_site), xg

def _node_local_index_from_xg(xg, total_site, new_size_node, new_id):
    node_site, coor = _new_node_geometry(total_site, new_size_node, new_id)
    local_coord = tuple(xg[mu] - coor[mu] * node_site[mu] for mu in range(4))
    if any(local_coord[mu] < 0 or local_coord[mu] >= node_site[mu] for mu in range(4)):
        return None
    return _index_from_coordinate(local_coord, node_site)

# ---------------------------------------------------------------------------
# FieldSelection / PointsSelection
# ---------------------------------------------------------------------------

class PointsSelection:
    """
    An ordered list of global lattice points together with ``total_site``.\n
    ``PointsSelection(total_site, points)`` stores the points as an
    ``(n_points, 4)`` ``int32`` array; ``PointsSelection(total_site)`` is
    empty.  Saving writes the frozen LatData ``Int`` format with dimensions
    ``idx`` (first label ``"total_site"``) and ``mu``.
    """

    def __init__(self, total_site=None, xg_arr=None, points_dist_type=None):
        self._points_dist_type = points_dist_type
        if isinstance(total_site, PointsSelection):
            self._total_site = Coordinate(total_site._total_site)
            self._points = total_site._points.copy()
            self._points_dist_type = total_site._points_dist_type
            return
        if isinstance(total_site, FieldSelection):
            fsel = total_site
            self._total_site = Coordinate(fsel.total_site)
            pts = []
            if fsel.initialized:
                for idx in range(fsel.n_elems):
                    xg = fsel.coordinate_from_idx(idx)
                    pts.append([int(xg[mu]) for mu in range(4)])
            self._points = np.asarray(pts, dtype=np.int32).reshape(-1, 4)
            self._points_dist_type = "g"
            return
        if isinstance(total_site, Geometry):
            geo = total_site
            self._total_site = Coordinate(geo.total_site)
            pts = []
            for idx in range(geo.local_volume):
                xl = geo.coordinate_from_index(idx)
                xg = geo.coordinate_g_from_l(xl)
                pts.append([int(xg[mu]) for mu in range(4)])
            self._points = np.asarray(pts, dtype=np.int32).reshape(-1, 4)
            self._points_dist_type = "f"
            return
        if total_site is None:
            self._total_site = _default_psel_coordinate()
            self._points = np.zeros((0, 4), dtype=np.int32)
            return
        self._total_site = _coord(total_site)
        if xg_arr is None:
            self._points = np.zeros((0, 4), dtype=np.int32)
        elif isinstance(xg_arr, (int, np.integer)):
            n = int(xg_arr)
            self._points = np.zeros((n, 4), dtype=np.int32)
        else:
            arr = np.asarray(xg_arr, dtype=np.int32)
            if arr.ndim == 1 and arr.size == 4:
                arr = arr.reshape(1, 4)
            if arr.ndim != 2 or arr.shape[1] != 4:
                raise ValueError(
                    "PointsSelection: points must have shape (n_points, 4)"
                )
            self._points = np.ascontiguousarray(arr)

    @property
    def geo(self):
        return Geometry(Coordinate(self._total_site))

    @property
    def points(self):
        return self._points

    @property
    def n_points(self):
        return self.size()

    @property
    def xg_arr(self):
        return np.asarray(self._points, dtype=np.int32)

    @xg_arr.setter
    def xg_arr(self, value):
        self.init_from_total_site(self.total_site, value, self.points_dist_type)

    @property
    def points_dist_type(self):
        return self._points_dist_type or "g"

    @points_dist_type.setter
    def points_dist_type(self, value):
        if not isinstance(value, str):
            raise TypeError("PointsSelection: points_dist_type must be a str")
        self._points_dist_type = value

    def init_from_total_site(self, total_site, xg_arr=None, points_dist_type=None):
        if not isinstance(total_site, Coordinate):
            raise TypeError(
                "PointsSelection: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        pdt = "g" if points_dist_type is None else points_dist_type
        if not isinstance(pdt, str):
            raise TypeError("PointsSelection: points_dist_type must be a str or None")
        other = PointsSelection(total_site, xg_arr, pdt)
        self._total_site = other._total_site
        self._points = other._points
        self._points_dist_type = pdt
        return self

    def init_from_geo(self, geo):
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"PointsSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        other = PointsSelection(geo)
        self._total_site = other._total_site
        self._points = other._points
        self._points_dist_type = other._points_dist_type
        return self

    def init_from_psel(self, psel, ssp=None, is_reverse=False):
        if ssp is not None:
            raise NotImplementedError(
                "PointsSelection.init_from_psel: SelectedShufflePlan is not ported yet"
            )
        if not isinstance(psel, PointsSelection):
            raise TypeError(
                "PointsSelection: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        self._total_site = Coordinate(psel._total_site)
        self._points = psel._points.copy()
        self._points_dist_type = psel._points_dist_type
        return self

    def init_from_fsel(self, fsel, ssp=None):
        if ssp is not None:
            raise NotImplementedError(
                "PointsSelection.init_from_fsel: SelectedShufflePlan is not ported yet"
            )
        if not isinstance(fsel, FieldSelection):
            raise TypeError(
                "PointsSelection: fsel must be a FieldSelection, got "
                f"{type(fsel).__name__}"
            )
        other = PointsSelection(fsel)
        self._total_site = other._total_site
        self._points = other._points
        self._points_dist_type = "g"
        return self

    def size(self):
        return int(self._points.shape[0])

    def set_rand(self, total_site, n_points, rs):
        """Initialize with n_points distinct random global points."""
        if not isinstance(total_site, Coordinate):
            raise TypeError(
                "PointsSelection.set_rand: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        if not hasattr(rs, "rand_gen"):
            raise TypeError(
                "PointsSelection.set_rand: rs must be an RngState, got "
                f"{type(rs).__name__}"
            )
        num = int(n_points)
        if num < 0:
            raise ValueError("PointsSelection.set_rand: n_points must be non-negative")
        if num == 0:
            self._total_site = Coordinate(total_site)
            self._points = np.zeros((0, 4), dtype=np.int32)
            self._points_dist_type = "g"
            return
        ts = total_site.to_tuple()
        pool_factor = 2
        for _ in range(8):
            out = []
            seen = set()
            pool_size = pool_factor * num
            for i in range(pool_size):
                # A per-entry stream, as in mk_random_points_selection.
                rsi = _rng_split_long(rs, i)
                xg = []
                for mu in range(4):
                    val = rsi.rand_gen()
                    xg.append(int(val) % int(ts[mu]) if int(ts[mu]) else 0)
                key = tuple(xg)
                if key in seen:
                    continue
                seen.add(key)
                out.append(xg)
                if len(out) >= num:
                    break
            if len(out) >= num:
                self._total_site = Coordinate(total_site)
                self._points = np.asarray(out[:num], dtype=np.int32).reshape(-1, 4)
                self._points_dist_type = "g"
                return
            pool_factor += 2
        raise RuntimeError(
            "PointsSelection.set_rand: could not draw enough distinct points"
        )

    def __len__(self):
        return self.size()

    def __getitem__(self, idx):
        if isinstance(idx, (int, np.integer)):
            return Coordinate([int(x) for x in self._points[int(idx)]])
        arr = self._points[idx]
        if arr.ndim == 1:
            return Coordinate([int(x) for x in arr])
        return np.asarray(arr)

    def __setitem__(self, idx, val):
        self._points[idx] = val

    def __iter__(self):
        for i in range(self.size()):
            yield self[i]

    def __array__(self, dtype=None, copy=None):
        arr = self._points
        if dtype is not None:
            arr = arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    @property
    def total_site(self):
        return Coordinate(self._total_site)

    @total_site.setter
    def total_site(self, value):
        if not isinstance(value, Coordinate):
            raise TypeError("PointsSelection: total_site must be a Coordinate")
        self._total_site = Coordinate(value)

    def coordinate_from_idx(self, idx):
        return self[int(idx)]

    def intersect(self, fsel):
        if not isinstance(fsel, FieldSelection):
            raise TypeError("PointsSelection.intersect: expected FieldSelection")
        fset = {int(x) for x in fsel.indices}
        pts = []
        for idx in range(self.size()):
            xg = self[idx]
            xl = fsel.geo.coordinate_l_from_g(xg)
            if fsel.geo.is_local(xl):
                li = fsel.geo.index_from_coordinate(xl)
                if li in fset:
                    pts.append(xg.to_list())
        return PointsSelection(self.total_site, pts)

    def is_containing_psel(self, psel_small):
        if not isinstance(psel_small, PointsSelection):
            raise TypeError(
                "PointsSelection.is_containing_psel: expected PointsSelection"
            )
        own = {(int(p[0]), int(p[1]), int(p[2]), int(p[3])) for p in self._points}
        small = {
            (int(p[0]), int(p[1]), int(p[2]), int(p[3])) for p in psel_small._points
        }
        return small <= own

    def is_containing_fsel(self, fsel_small):
        if not isinstance(fsel_small, FieldSelection):
            raise TypeError(
                "PointsSelection.is_containing_fsel: expected FieldSelection"
            )
        psel = PointsSelection(fsel_small)
        return self.is_containing_psel(psel)

    def is_containing(self, sel_small):
        if isinstance(sel_small, PointsSelection):
            return self.is_containing_psel(sel_small)
        if isinstance(sel_small, FieldSelection):
            return self.is_containing_fsel(sel_small)
        raise TypeError("PointsSelection: expected PointsSelection or FieldSelection")

    def save_str(self):
        return self.to_lat_data().save_str()

    def load_str(self, content):
        ld = _parse_lat_bytes(bytes(content), dtype=DataType.Int)
        other = points_selection_from_lat_data(ld)
        self._total_site = other._total_site
        self._points = other._points.copy()
        return self

    def __eq__(self, other):
        if not isinstance(other, PointsSelection):
            return NotImplemented
        return tuple(self._total_site.to_tuple()) == tuple(
            other._total_site.to_tuple()
        ) and np.array_equal(self._points, other._points)

    def to_lat_data(self):
        """Return the LatData Int representation (frozen old format)."""
        n_points = self.size()
        dim_idx = LatDim("idx", n_points + 1, ["total_site"])
        dim_mu = LatDim("mu", 4, [])
        arr = np.zeros((n_points + 1, 4), dtype=np.int32)
        arr[0, :] = [int(self._total_site[mu]) for mu in range(4)]
        if n_points:
            arr[1:, :] = self._points
        ld = LatData(dtype=DataType.Int)
        ld._set_dims_array([dim_idx, dim_mu], arr)
        return ld

    def from_lat_data(self, ld):
        """Replace this selection from its LatData ``Int`` representation."""
        other = points_selection_from_lat_data(ld)
        self._total_site = Coordinate(other._total_site)
        self._points = other._points.copy()
        self._points_dist_type = other._points_dist_type
        return self

    def bcast(self, root=0):
        return self

    def bcast_via_ld(self, root=0):
        return self

    def __getstate__(self):
        return (self.total_site, self.points.copy(), self.points_dist_type)

    def __setstate__(self, state):
        total_site, points, pdt = state
        self._total_site = Coordinate(total_site)
        self._points = np.asarray(points, dtype=np.int32).reshape(-1, 4).copy()
        self._points_dist_type = pdt

    def save(self, path, is_sync_node=True):
        """Write the LatData ``.lati`` representation to ``path``."""
        return self.to_lat_data().save(path)

    def to_bytes(self):
        """Return the ``.lati`` file bytes."""
        return self.to_lat_data().save_str()

    def from_bytes(self, content):
        """Load the ``.lati`` bytes into ``self``."""
        ld = _parse_lat_bytes(bytes(content), dtype=DataType.Int)
        other = points_selection_from_lat_data(ld)
        self._total_site = other._total_site
        self._points = other._points.copy()
        return self

    def load(self, path, geo=None, *, is_sync_node=True):
        """Load a ``.lati`` file into ``self`` and return ``self``."""
        with open(path, "rb") as f:
            content = f.read()
        ld = _parse_lat_bytes(content, dtype=DataType.Int)
        other = points_selection_from_lat_data(ld, geo=geo)
        self._total_site = other._total_site
        self._points = other._points.copy()
        return self

    def copy(self):
        return PointsSelection(self)

    def hash_sha256(self):
        """Return an MPI-consistent SHA256 hash of the selection."""
        value = _hash_sha256(
            (
                "PointsSelection:",
                self.xg_arr,
                self.total_site,
                self.points_dist_type,
            )
        )
        # Single process: allgather returns [value]; global selections return
        # the local-consistent value, local/full selections hash the list.
        if self.points_dist_type == "g":
            return value
        return _hash_sha256([value])

    def __repr__(self):
        return (
            f"PointsSelection(total_site={self._total_site.to_list()},"
            f" n_points={self.size()})"
        )

def lat_data_from_points_selection(ld_or_psel=None, psel=None):
    """
    Return the LatData ``Int`` object of a :class:`PointsSelection`.\n
    Accepts either ``lat_data_from_points_selection(psel)`` or, for
    compatibility with qlat's C++-style call, an existing LatData object as
    first argument plus ``psel``.
    """
    if psel is None:
        psel = ld_or_psel
        return psel.to_lat_data()
    if isinstance(ld_or_psel, LatData):
        tmp = psel.to_lat_data()
        ld_or_psel._dtype = tmp._dtype
        ld_or_psel._dims = tmp._dims
        ld_or_psel._arr = tmp._arr
        return ld_or_psel
    return psel.to_lat_data()

def points_selection_from_lat_data(ld, geo=None):
    """Construct a :class:`PointsSelection` from a LatData ``Int`` object."""
    if not isinstance(ld, LatData):
        raise TypeError("points_selection_from_lat_data: expected LatData")
    if ld.dtype != DataType.Int:
        raise ValueError("points_selection_from_lat_data: expected Int LatData")
    info = ld.info()
    if len(info) != 2 or info[0][0] != "idx" or info[1][0] != "mu":
        raise ValueError("points_selection_from_lat_data: expected dims idx and mu")
    if info[0][1] < 1 or info[1][1] != 4:
        raise ValueError("points_selection_from_lat_data: invalid dim sizes")
    if not info[0][2] or info[0][2][0] != "total_site":
        raise ValueError(
            "points_selection_from_lat_data: idx must be labelled total_site"
        )
    arr = np.asarray(ld, dtype=np.int32)
    total_site = Coordinate([int(x) for x in arr[0]])
    points = arr[1:].copy()
    if geo is not None:
        # Optional geometry validity check used by the old load path.
        pass
    return PointsSelection(total_site, points)

def get_psel_single(total_site, xg=None):
    """Return a one-point PointsSelection (global distribution type)."""
    if not isinstance(total_site, Coordinate):
        raise TypeError(
            f"get_psel_single: total_site must be a Coordinate, got "
            f"{type(total_site).__name__}"
        )
    return _single_points_selection(total_site, xg)

def get_psel_tslice(total_site, *, t_dir=3):
    """Return the t-slice point selection with wildcard spatial points."""
    if not isinstance(total_site, Coordinate):
        raise TypeError(
            f"get_psel_tslice: total_site must be a Coordinate, got "
            f"{type(total_site).__name__}"
        )
    return _tslice_points_selection(total_site, t_dir=int(t_dir))

class FieldSelection:
    """
    Selection of local lattice sites with per-site ranks.\n
    ``FieldSelection(psel)`` selects the points of a :class:`PointsSelection`
    with rank ``1024**5``; ``FieldSelection(Geometry, rank)`` selects all
    (``rank >= 0``) or no (``rank == -1``) sites; ``FieldSelection()`` is
    uninitialized.  ``np.asarray(fsel)`` is a writable view of the rank array
    with shape ``(local_volume, 1)`` (``int64``); call :meth:`update` after
    modifying it.  Saving writes a generic ``Long`` field of ranks.
    """

    def __init__(self, *args, **kwargs):
        self._geo = None
        self._rank = None
        self._indices = np.zeros((0,), dtype=np.int64)
        self._ranks = np.zeros((0,), dtype=np.int64)
        if not args:
            if "geo" in kwargs:
                self.set_uniform(kwargs.pop("geo"), kwargs.pop("rank", -1))
            if kwargs:
                raise TypeError("FieldSelection: unexpected keyword arguments")
            return
        if isinstance(args[0], PointsSelection):
            psel = args[0]
            geo = kwargs.pop("geo", None)
            if len(args) > 1 and geo is None:
                geo = args[1]
            rank_psel = kwargs.pop("rank_psel", None)
            if len(args) > 2 and rank_psel is None:
                rank_psel = args[2]
            if kwargs:
                raise TypeError("FieldSelection: unexpected keyword arguments")
            if rank_psel is None:
                rank_psel = _RANK_PSEL_DEFAULT
            if geo is None:
                geo = Geometry(Coordinate(psel.total_site))
            self._init_from_psel(psel, geo, int(rank_psel))
            return
        if isinstance(args[0], Geometry):
            geo = args[0]
            rank = kwargs.pop("rank", None)
            if len(args) > 1 and rank is None:
                rank = args[1]
            if kwargs:
                raise TypeError("FieldSelection: unexpected keyword arguments")
            if rank is None:
                rank = -1
            self.set_uniform(geo, int(rank))
            return
        if isinstance(args[0], FieldSelection):
            if kwargs:
                raise TypeError("FieldSelection: unexpected keyword arguments")
            self._geo = args[0]._geo
            self._rank = args[0]._rank.copy() if args[0]._rank is not None else None
            self.update()
            return
        if isinstance(args[0], Field):
            f = args[0]
            if f.dtype != DataType.Long:
                raise TypeError("FieldSelection: Field must have dtype Long")
            if kwargs:
                raise TypeError("FieldSelection: unexpected keyword arguments")
            self._geo = f.geo
            arr = np.asarray(f)
            self._rank = (arr[:, 0] if arr.ndim > 1 else arr).astype(np.int64).copy()
            self.update()
            return
        raise TypeError(
            "FieldSelection: expected PointsSelection, Geometry, FieldSelection, "
            "or a Long Field"
        )

    def init_from_geo(self, geo, rank=-1):
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"FieldSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        self.set_uniform(geo, int(rank))
        return self

    def init_from_psel(self, psel, geo=None, rank_psel=_RANK_PSEL_DEFAULT):
        if not isinstance(psel, PointsSelection):
            raise TypeError(
                f"FieldSelection: psel must be a PointsSelection, got "
                f"{type(psel).__name__}"
            )
        if geo is None:
            geo = Geometry(psel.total_site)
        if not isinstance(geo, Geometry):
            raise TypeError(
                f"FieldSelection: geo must be a Geometry, got {type(geo).__name__}"
            )
        self._init_from_psel(psel, geo, int(rank_psel))
        return self

    def to_psel_local(self):
        return self.to_psel(local=True)

    def intersect_with(self, fsel):
        if not isinstance(fsel, FieldSelection):
            raise TypeError("FieldSelection.intersect_with: expected FieldSelection")
        if not self.initialized or not fsel.initialized:
            return self
        mask = (self._rank >= 0) & (fsel._rank >= 0)
        self._rank[~mask] = -1
        self.update()
        return self

    def intersect(self, fsel):
        out = self.copy()
        out.intersect_with(fsel)
        return out

    def is_containing_psel(self, psel_small):
        if not isinstance(psel_small, PointsSelection):
            raise TypeError(
                "FieldSelection.is_containing_psel: expected PointsSelection"
            )
        return self.is_containing(PointsSelection(psel_small))

    def is_containing_fsel(self, fsel_small):
        if not isinstance(fsel_small, FieldSelection):
            raise TypeError(
                "FieldSelection.is_containing_fsel: expected FieldSelection"
            )
        if not self.initialized or not fsel_small.initialized:
            return False
        own = {int(x) for x in self._indices}
        small = {int(x) for x in fsel_small._indices}
        return small <= own

    def is_containing(self, sel_small):
        if isinstance(sel_small, PointsSelection):
            for idx in range(sel_small.size()):
                xg = sel_small[idx]
                xl = self._geo.coordinate_l_from_g(xg)
                if not self._geo.is_local(xl):
                    return False
                li = self._geo.index_from_coordinate(xl)
                if self._rank[li] < 0:
                    return False
            return True
        if isinstance(sel_small, FieldSelection):
            return self.is_containing_fsel(sel_small)
        raise TypeError("FieldSelection: expected PointsSelection or FieldSelection")

    def __iter__(self):
        for idx in range(self.n_elems):
            yield self.coordinate_from_idx(idx)

    def __len__(self):
        return self.n_elems

    def __getstate__(self):
        return [np.asarray(self)[:].copy(), self.geo]

    def __setstate__(self, state):
        fsel_arr, geo = state
        self.set_uniform(geo, -1)
        arr = np.asarray(self)
        arr[:, 0] = np.asarray(fsel_arr).reshape(-1)
        self.update()

    def _init_from_psel(self, psel, geo, rank_psel):
        total_site = geo.total_site.to_tuple()
        if tuple(psel.total_site.to_tuple()) != tuple(total_site):
            raise ValueError("FieldSelection: total_site mismatch with PointsSelection")
        self._geo = geo
        self._rank = np.full(geo.local_volume, -1, dtype=np.int64)
        for idx in range(psel.size()):
            xg = Coordinate(
                psel[idx].to_list()
                if hasattr(psel[idx], "to_list")
                else list(psel[idx])
            )
            xl = geo.coordinate_l_from_g(xg)
            if not geo.is_local(xl):
                continue
            local_index = geo.index_from_coordinate(xl)
            self._rank[local_index] = rank_psel
        self.update()

    @property
    def geo(self):
        return self._geo

    @property
    def total_site(self):
        if self._geo is None:
            return _default_psel_coordinate()
        return Coordinate(self._geo.total_site)

    @property
    def n_elems(self):
        return int(self._indices.shape[0])

    def size(self):
        return self.n_elems

    @property
    def indices(self):
        return self._indices

    @property
    def ranks(self):
        return self._ranks

    @property
    def initialized(self):
        return self._rank is not None and self._geo is not None

    def update(self):
        """Recompute ``indices`` and ``ranks`` from the rank array."""
        if self._rank is None:
            self._indices = np.zeros((0,), dtype=np.int64)
            self._ranks = np.zeros((0,), dtype=np.int64)
            return
        selected = np.nonzero(self._rank >= 0)[0].astype(np.int64)
        self._indices = selected
        self._ranks = self._rank[selected].astype(np.int64)
        return self

    def set_empty(self, geo):
        self.set_uniform(geo, -1)

    def set_uniform(self, geo, val=0):
        if not isinstance(geo, Geometry):
            raise TypeError("FieldSelection.set_uniform: expected a Geometry")
        self._geo = geo
        self._rank = np.full(geo.local_volume, int(val), dtype=np.int64)
        self.update()

    def set_rand(self, total_site, n_per_tslice, rs):
        """Initialize with random rank selections per time slice."""
        if not isinstance(total_site, Coordinate):
            raise TypeError(
                "FieldSelection.set_rand: total_site must be a Coordinate, got "
                f"{type(total_site).__name__}"
            )
        if not hasattr(rs, "rand_gen"):
            raise TypeError(
                "FieldSelection.set_rand: rng must be an RngState, got "
                f"{type(rs).__name__}"
            )
        if not isinstance(n_per_tslice, int):
            raise TypeError(
                "FieldSelection.set_rand: n_per_tslice must be an int, got "
                f"{type(n_per_tslice).__name__}"
            )
        ts = [int(x) for x in total_site.to_tuple()]
        spatial_vol = ts[0] * ts[1] * ts[2]
        n = int(n_per_tslice)
        if n == -1:
            n = spatial_vol
        if n < 0 or n > spatial_vol:
            raise ValueError(
                "FieldSelection.set_rand: n_per_tslice must be in [-1, spatial_vol]"
            )
        geo = Geometry(Coordinate(ts))
        rank = np.full(int(geo.local_volume), -1, dtype=np.int64)
        for t in range(ts[3]):
            rst = _rng_split_long(rs, t)
            perm = list(range(spatial_vol))
            for k in range(spatial_vol):
                kk = int(rst.rand_gen()) % (spatial_vol - k)
                perm[k], perm[k + kk] = perm[k + kk], perm[k]
            pos = 0
            for index in range(int(geo.local_volume)):
                xl = geo.coordinate_from_index(index)
                if int(xl[3]) != t:
                    continue
                r = perm[pos]
                pos += 1
                rank[index] = r if r < n else -1
        self._geo = geo
        self._rank = rank
        self.update()

    def set_rand_psel(self, total_site, n_per_tslice, rs, psel=None):
        """Initialize randomly and additionally select the points of ``psel``."""
        self.set_rand(total_site, n_per_tslice, rs)
        if psel is not None:
            self.add_psel(psel)
        self.update()

    def add_psel(self, psel, rank_psel=_RANK_PSEL_DEFAULT):
        if self._geo is None:
            raise ValueError("FieldSelection.add_psel: selection is uninitialized")
        geo = self._geo
        for idx in range(psel.size()):
            xg = psel[idx]
            xl = geo.coordinate_l_from_g(xg)
            if not geo.is_local(xl):
                continue
            li = geo.index_from_coordinate(xl)
            if self._rank[li] < 0 or self._rank[li] > int(rank_psel):
                self._rank[li] = int(rank_psel)
        self.update()
        return self

    def add_fsel(self, fsel):
        for idx, full_index in enumerate(fsel.indices):
            rank = fsel.ranks[idx]
            if self._rank[full_index] < 0 or self._rank[full_index] > rank:
                self._rank[full_index] = rank
        self.update()
        return self

    def copy(self):
        out = FieldSelection()
        out._geo = self._geo
        out._rank = self._rank.copy() if self._rank is not None else None
        out.update()
        return out

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def __array__(self, dtype=None, copy=None):
        if self._rank is None:
            arr = np.zeros((0, 1), dtype=np.int64)
        else:
            arr = self._rank.reshape(-1, 1)
        if dtype is not None:
            arr = arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    def __getitem__(self, idx):
        return np.asarray(self)[idx]

    def __setitem__(self, idx, val):
        np.asarray(self)[idx] = val

    def __iter__(self):
        for idx in range(self.n_elems):
            yield self.coordinate_from_idx(idx)

    def coordinate_from_idx(self, idx):
        index = int(self.indices[int(idx)])
        xl = self._geo.coordinate_from_index(index)
        return self._geo.coordinate_g_from_l(xl)

    def idx_from_coordinate(self, xg):
        xl = self._geo.coordinate_l_from_g(xg)
        index = self._geo.index_from_coordinate(xl)
        matches = np.nonzero(self._indices == index)[0]
        return int(matches[0]) if matches.size else -1

    def to_psel(self, local=False):
        """Return the selected points as a :class:`PointsSelection`."""
        total_site = self.total_site
        if local:
            pts = []
            for idx in range(self.n_elems):
                xl = self._geo.coordinate_from_index(int(self.indices[idx]))
                pts.append([int(xl[mu]) for mu in range(4)])
            return PointsSelection(total_site, pts)
        pts = []
        for idx in range(self.n_elems):
            xg = self.coordinate_from_idx(idx)
            pts.append([int(xg[mu]) for mu in range(4)])
        return PointsSelection(total_site, pts)

    def save(self, path):
        """Write the generic ``Long`` field representation of ranks to ``path``."""
        if self._geo is None:
            raise ValueError("FieldSelection.save: selection is uninitialized")
        f = Field(DataType.Long, geo=self._geo, multiplicity=1)
        arr = np.asarray(f)
        arr[:, 0] = self._rank
        return f.save(path)

    def load(self, path):
        """Load a generic ``Long`` field file into ``self``."""
        f = Field(DataType.Long)
        n = f.load(path)
        self._geo = f.geo
        arr = np.asarray(f)
        self._rank = (arr[:, 0] if arr.ndim > 1 else arr).astype(np.int64).copy()
        self.update()
        return n

    def __repr__(self):
        return (
            f"FieldSelection(total_site={self.total_site.to_list()},"
            f" n_elems={self.n_elems})"
        )

def is_matching_fsel(fsel1, fsel2):
    """Return whether two selections contain exactly the same sites."""
    if not isinstance(fsel1, FieldSelection) or not isinstance(fsel2, FieldSelection):
        raise TypeError("is_matching_fsel: expected two FieldSelection objects")
    if fsel1.n_elems != fsel2.n_elems:
        return False
    return bool(np.array_equal(fsel1.indices, fsel2.indices))

def load_points_selection(path):
    """Load a :class:`PointsSelection` from a ``.lati`` file."""
    with open(path, "rb") as f:
        content = f.read()
    ld = _parse_lat_bytes(content, dtype=DataType.Int)
    return points_selection_from_lat_data(ld)

def save_points_selection(psel, path):
    """Save a :class:`PointsSelection` to a ``.lati`` file."""
    if not isinstance(psel, PointsSelection):
        raise TypeError("save_points_selection: expected a PointsSelection")
    return psel.save(path)

# ---------------------------------------------------------------------------
# Generic Field and SelectedField
# ---------------------------------------------------------------------------

_ASTYPE_SCALAR_NAMES = ("ComplexD", "ComplexF", "RealD", "RealF")

def _coordinate_from_index(index, size):
    out = []
    idx = int(index)
    for mu in range(4):
        out.append(idx % int(size[mu]) if int(size[mu]) else 0)
        idx //= int(size[mu]) if int(size[mu]) else 1
    return tuple(out)

def _index_from_coordinate(x, size):
    idx = 0
    for mu in range(3, -1, -1):
        idx = idx * int(size[mu]) + int(x[mu])
    return idx

def q_is_same_indices(fsel1, fsel2):
    if fsel1 is None or fsel2 is None:
        return False
    a = fsel1.indices
    b = fsel2.indices
    return a.shape == b.shape and np.array_equal(a, b)

def _hash_sha256(value):
    """Mirror qlat_utils.hash_sha256 for the selection hash helpers."""
    if isinstance(value, (str, bytes)):
        m = hashlib.sha256()
        if isinstance(value, str):
            value = value.encode("utf8")
        m.update(value)
        return m.hexdigest()
    if hasattr(value, "hash_sha256"):
        return value.hash_sha256()
    if isinstance(value, (tuple, list)):
        m = hashlib.sha256()
        m.update(b"tuple:" if isinstance(value, tuple) else b"list:")
        for item in value:
            m.update(_hash_sha256(item).encode("utf8"))
        return m.hexdigest()
    if isinstance(value, np.ndarray):
        m = hashlib.sha256()
        m.update(b"np.ndarray:")
        m.update(repr(value.tolist()).encode("utf8"))
        return m.hexdigest()
    m = hashlib.sha256()
    m.update(b"repr:")
    m.update(repr(value).encode("utf8"))
    return m.hexdigest()

def _rng_split_long(rs, index):
    """Split ``rs`` by a C++ Long index (decimal label), as selection code does."""
    index_str = str(int(index))
    if hasattr(rs, "split"):
        try:
            return rs.split(index_str)
        except TypeError:
            pass
    if hasattr(rs, "split_inplace"):
        out = rs.copy()
        out.split_inplace(index_str)
        return out
    if hasattr(rs, "newtype"):
        return rs.newtype(int(index))
    return rs

_DATA_SIG_VIEW_DTYPE_NAMES = {
    "ColorMatrixF": "ComplexF",
    "WilsonMatrixF": "ComplexF",
    "NonRelWilsonMatrixF": "ComplexF",
    "IsospinMatrixF": "ComplexF",
    "SpinMatrixF": "ComplexF",
    "WilsonVectorF": "ComplexF",
    "AdjointColorMatrix": "RealD",
    "AdjointColorMatrixF": "RealF",
    "ComplexF": "ComplexF",
    "RealF": "RealF",
    "RealD": "RealD",
    "CoordinateD": "RealD",
    "Long": "Long",
    "Coordinate": "Int",
    "Int": "Int",
    "Char": "Char",
}

def _data_sig_view_dtype(dtype):
    name = dtype.to_str()
    return DataType.from_str(_DATA_SIG_VIEW_DTYPE_NAMES.get(name, "ComplexD"))

def _object_get_data_sig(obj, rng):
    """Project the field onto a deterministic random RealD weight field.\n
    This mirrors qlat's hybrid implementation: reinterpret the payload as its
    canonical data-signature view dtype, fill a matching RealD weight field
    with ``set_rand(rng, 1.0, -1.0)``, then sum the elementwise product.  The
    view dtype depends only on the element type (e.g. ComplexF/ComplexD for
    complex types, RealD/RealF for the real types and adjoint types, Int for
    Coordinate and Long/Int/Char for the integer scalars).
    """
    if not getattr(obj, "initialized", True):
        raise ValueError("get_data_sig: field is not initialized")
    view_dtype = _data_sig_view_dtype(obj._dtype)
    v = obj.reinterpret(view_dtype)
    if isinstance(obj, Field):
        weights = Field(DataType.RealD, geo=obj.geo, multiplicity=v.multiplicity)
    elif isinstance(obj, SelectedField):
        weights = SelectedField(
            DataType.RealD, fsel=v.fsel, multiplicity=v.multiplicity
        )
    else:
        weights = SelectedPoints(
            DataType.RealD, psel=v.psel, multiplicity=v.multiplicity
        )
    weights.set_rand(rng, 1.0, -1.0)
    sig = np.sum(np.asarray(v) * np.asarray(weights))
    if isinstance(obj, SelectedPoints) and obj.points_dist_type == "g":
        geo = obj.geo
        sig = sig / (geo.num_node if geo is not None else 1)
    if np.iscomplexobj(np.asarray(sig)):
        return complex(sig)
    return float(np.real(sig))

def _object_crc32(obj):
    """CRC32 of the local field payload bytes (single-node semantics)."""
    arr = np.ascontiguousarray(np.asarray(obj))
    if arr.nbytes <= 0:
        return 0
    return zlib.crc32(arr.tobytes()) & 0xFFFFFFFF

def _dtype_components(dtype):
    shape = tuple(dtype.element_shape)
    if not shape:
        return 1
    out = 1
    for value in shape:
        out *= int(value)
    return out

def _site_global_index(geo, local_index):
    return int(geo.index_from_g_coordinate(geo.g_coordinate_from_index(local_index)))

def _object_site_gindices(obj):
    """Global RNG site indices for Field/SelectedField/SelectedPoints rows."""
    if isinstance(obj, Field):
        geo = obj.geo
        return [_site_global_index(geo, i) for i in range(int(geo.local_volume))]
    if isinstance(obj, SelectedField):
        geo = obj.geo
        if geo is None:
            return list(range(obj.n_elems))
        return [_site_global_index(geo, int(i)) for i in obj.fsel.indices]
    if isinstance(obj, SelectedPoints):
        psel = obj.psel
        if psel is None:
            return list(range(obj.n_points))
        total_site = psel.total_site
        geo = obj.geo
        out = []
        for i in range(obj.n_points):
            xg = psel[i]
            if geo is not None and geo.is_local_xg(xg):
                out.append(int(geo.index_from_g_coordinate(xg)))
            else:
                out.append(
                    int(_index_from_coordinate(xg.to_list(), total_site.to_tuple()))
                )
        return out
    raise TypeError("qlat_ref: unknown field object")

def _rand_draw_values(rs, dtype, mult, *, upper, lower, gaussian, center, sigma):
    ncomp = mult * _dtype_components(dtype)
    if dtype.is_complex:
        shape = (2 * ncomp,)
    else:
        shape = (ncomp,)
    if gaussian:
        raw = rs.g_rand_arr(shape) * sigma + center
    else:
        raw = rs.u_rand_arr(shape) * (upper - lower) + lower
    if dtype.is_complex:
        if dtype.to_numpy() == np.complex64:
            vals = raw.astype(np.float32).view(np.complex64)
        else:
            vals = raw.astype(np.float64).view(np.complex128)
    else:
        vals = raw.astype(dtype.to_numpy())
    return vals.reshape((mult,) + tuple(dtype.element_shape))

def _object_rand_fill(
    obj, rng, *, upper=1.0, lower=0.0, gaussian=False, center=0.0, sigma=1.0
):
    if not hasattr(rng, "newtype"):
        raise TypeError(f"set_rand: rng must be an RngState, got {type(rng).__name__}")
    if isinstance(obj, SelectedPoints):
        if obj._psel is None or obj._psel.size() <= 0:
            raise ValueError("set_rand: field is not initialized")
    elif not obj.initialized:
        raise ValueError("set_rand: field is not initialized")
    arr = np.asarray(obj)
    gindices = _object_site_gindices(obj)
    dtype = obj._dtype
    mult = obj._multiplicity
    for row, gindex in enumerate(gindices):
        rs = rng.newtype(int(gindex))
        arr[row] = _rand_draw_values(
            rs,
            dtype,
            mult,
            upper=upper,
            lower=lower,
            gaussian=gaussian,
            center=center,
            sigma=sigma,
        )

def _qnorm_field_array(obj):
    arr = np.asarray(obj)
    mult = obj._multiplicity
    comps = _dtype_components(obj._dtype)
    flat = arr.reshape((arr.shape[0], mult * comps))
    if np.iscomplexobj(flat):
        vals = flat.real.astype(np.float64) ** 2 + flat.imag.astype(np.float64) ** 2
    else:
        vals = flat.astype(np.float64) ** 2
    return np.sum(vals, axis=1, keepdims=True)

def _make_real_selected(obj, values):
    """Create the RealD selected object matching Field/SelectedField/Points."""
    if isinstance(obj, Field):
        out = Field(DataType.RealD, geo=obj.geo, multiplicity=1)
    elif isinstance(obj, SelectedField):
        fsel = obj.fsel.copy() if obj.fsel is not None else None
        out = SelectedField(DataType.RealD, fsel=fsel, multiplicity=1)
    elif isinstance(obj, SelectedPoints):
        psel = obj._psel.copy() if obj._psel is not None else None
        out = SelectedPoints(DataType.RealD, psel=psel, multiplicity=1)
        out.points_dist_type = obj.points_dist_type
    else:
        raise TypeError("qlat_ref: unknown field object")
    np.asarray(out)[...] = values.reshape((values.shape[0], 1))
    return out

def _single_points_selection(total_site, xg=None):
    if xg is None:
        xg = Coordinate()
    return PointsSelection(total_site, [xg])

def _tslice_points_selection(total_site, t_dir=3):
    ts = total_site.to_tuple()
    t_size = int(ts[int(t_dir)])
    pts = []
    for t in range(t_size):
        xg = [-1, -1, -1, -1]
        xg[int(t_dir)] = t
        pts.append(xg)
    return PointsSelection(total_site, pts)

def _field_global_coordinates(geo):
    arr = geo.xg_arr()
    return [[int(arr[i, mu]) for mu in range(4)] for i in range(arr.shape[0])]

def _glb_sum_values(obj):
    arr = np.asarray(obj)
    if isinstance(obj, SelectedField):
        if obj.fsel is None or obj.n_elems < 0:
            raise ValueError("glb_sum: field selection is not initialized")
        if obj.n_elems == 0:
            return np.zeros(
                (obj._multiplicity,) + tuple(obj._dtype.element_shape),
                dtype=obj._dtype.to_numpy(),
            )
    if arr.shape[0] == 0:
        return np.zeros(
            (obj._multiplicity,) + tuple(obj._dtype.element_shape),
            dtype=obj._dtype.to_numpy(),
        )
    vals = np.sum(arr, axis=0)
    return vals.astype(obj._dtype.to_numpy(), copy=False)

def _glb_tslice_values(obj, t_dir):
    total_site = obj.total_site
    ts = total_site.to_tuple()
    t_dir = int(t_dir)
    t_size = int(ts[t_dir])
    dtype = obj._dtype
    mult = obj._multiplicity
    arr = np.asarray(obj)
    shape = (mult,) + tuple(dtype.element_shape)
    out = np.zeros((t_size,) + shape, dtype=dtype.to_numpy())
    if isinstance(obj, Field):
        coords = _field_global_coordinates(obj.geo)
    elif isinstance(obj, SelectedField):
        geo = obj.geo
        coords = [
            geo.g_coordinate_from_index(int(i)).to_list() for i in obj.fsel.indices
        ]
    elif isinstance(obj, SelectedPoints):
        psel = obj.psel
        coords = [psel[i].to_list() for i in range(obj.n_points)]
    else:
        coords = []
    for row, xg in enumerate(coords):
        t = int(xg[t_dir]) % t_size
        out[t] = out[t] + arr[row]
    return out.astype(dtype.to_numpy(), copy=False)

def _glb_maxmin_values(obj, is_max):
    if obj._dtype.to_str() not in ("RealD", "RealF", "Long", "Int"):
        raise ValueError("glb_max/glb_min: unsupported Field element type")
    arr = np.asarray(obj)
    shape = (obj._multiplicity,) + tuple(obj._dtype.element_shape)
    if arr.shape[0] == 0:
        raise ValueError("glb_max/glb_min: empty field")
    flat = arr.reshape((arr.shape[0], -1))
    vals = np.max(flat, axis=0) if is_max else np.min(flat, axis=0)
    return vals.reshape(shape).astype(obj._dtype.to_numpy(), copy=False)

def _has_expansion(geo):
    return geo.expansion_left.to_tuple() != (
        0,
        0,
        0,
        0,
    ) or geo.expansion_right.to_tuple() != (0, 0, 0, 0)

def _field_volume_for_geo(geo):
    if geo is None:
        return 0
    if _has_expansion(geo):
        return int(geo.local_volume_expanded)
    return int(geo.local_volume)

def _expanded_extent(geo):
    el = geo.expansion_left.to_tuple()
    ns = geo.node_site.to_tuple()
    er = geo.expansion_right.to_tuple()
    return el, tuple(int(ns[mu]) + int(el[mu]) + int(er[mu]) for mu in range(4))

def _expanded_coord_from_index(geo, index):
    el, ext = _expanded_extent(geo)
    x = _coordinate_from_index(int(index), ext)
    return tuple(int(x[mu]) - int(el[mu]) for mu in range(4))

def _expanded_index_from_coord(geo, xl):
    el, ext = _expanded_extent(geo)
    x = [int(xl[mu]) + int(el[mu]) for mu in range(4)]
    return int(_index_from_coordinate(x, ext))

def _make_expanded_geometry(geo, left, right):
    def _as_expansion(value):
        if value is None:
            return Coordinate()
        if isinstance(value, Coordinate):
            return value.copy()
        if isinstance(value, (list, tuple)):
            return Coordinate([int(x) for x in value])
        v = int(value)
        return Coordinate([v, v, v, v])
    #
    el = _as_expansion(left)
    er = _as_expansion(right)
    out = Geometry(geo.total_site)
    out._expansion_left = el
    out._expansion_right = er
    return out

def _field_compact_to_expanded_index(geo):
    """Map compact local site indices to expanded-array row indices."""
    out = []
    for i in range(int(geo.local_volume)):
        xl = geo.coordinate_from_index(i).to_tuple()
        out.append(_expanded_index_from_coord(geo, xl))
    return out

def _field_shift_impl(obj, shift, is_reflect):
    if not isinstance(obj, (Field, SelectedField)):
        raise TypeError("shift: expected Field or SelectedField")
    if shift is not None and not isinstance(shift, Coordinate):
        raise TypeError(
            f"Field.shift: shift must be a Coordinate or None, got "
            f"{type(shift).__name__}"
        )
    if obj.initialized is False:
        raise ValueError("shift: field is not initialized")
    if shift is None and not is_reflect:
        return obj.copy()
    shift_t = [0, 0, 0, 0] if shift is None else [int(x) for x in shift.to_tuple()]
    total_site = obj.total_site.to_tuple()
    if isinstance(obj, Field):
        out = type(obj).__new__(type(obj))
        out._dtype = obj._dtype
        out._geo = obj._geo
        out._multiplicity = obj._multiplicity
        out._arr = np.zeros_like(obj._arr)
        src = np.asarray(obj)
        dst = np.asarray(out)
        geo = obj.geo
        coords = _field_global_coordinates(geo)
        for src_i, xg in enumerate(coords):
            y = []
            for mu in range(4):
                v = int(xg[mu]) + shift_t[mu]
                if is_reflect:
                    v = -v
                y.append(v % int(total_site[mu]) if int(total_site[mu]) else 0)
            dst_i = int(geo.index_from_g_coordinate(Coordinate(y)))
            dst[dst_i] = src[src_i]
        return out
    # SelectedField: the selected coordinates are shifted with the data.
    old_psel = obj.fsel.to_psel()
    new_pts = []
    for p in old_psel.points:
        y = []
        for mu in range(4):
            v = int(p[mu]) + shift_t[mu]
            if is_reflect:
                v = -v
            y.append(v % int(total_site[mu]) if int(total_site[mu]) else 0)
        new_pts.append(y)
    new_psel = PointsSelection(total_site, new_pts)
    new_fsel = FieldSelection(new_psel, geo=obj.geo)
    out = SelectedField(obj._dtype, fsel=new_fsel, multiplicity=obj._multiplicity)
    np.asarray(out)[...] = np.asarray(obj)
    return out

def _object_is_initialized(obj):
    if isinstance(obj, Field):
        return bool(obj.initialized)
    if isinstance(obj, SelectedField):
        return bool(obj.initialized)
    if isinstance(obj, SelectedPoints):
        return obj._multiplicity > 0 and obj._arr.shape[0] > 0
    return False

def _assign_impl(obj, other):
    if not isinstance(other, (Field, SelectedField, SelectedPoints)):
        raise TypeError(f"assign: expected a field, got {type(other).__name__}")
    if obj._dtype.to_str() != other._dtype.to_str():
        raise ValueError("assign: dtype mismatch")
    if obj._multiplicity > 0 and other._multiplicity > 0:
        if obj._multiplicity != other._multiplicity:
            raise ValueError("assign: multiplicity mismatch")
    # Determine whether this is an initializing assignment.
    if not _object_is_initialized(obj) or obj._multiplicity == 0:
        if not _object_is_initialized(other) or other._multiplicity == 0:
            return
        if isinstance(obj, Field):
            if (
                isinstance(other, Field)
                and other.geo is not None
                or other.geo is not None
            ):
                obj._geo = other.geo
            elif obj._geo is None:
                raise ValueError("assign: cannot infer geometry from source")
            obj._multiplicity = other._multiplicity
            n = _field_volume_for_geo(obj._geo)
            obj._arr = np.zeros(
                (n, obj._multiplicity) + tuple(obj._dtype.element_shape),
                dtype=obj._dtype.to_numpy(),
            )
        elif isinstance(obj, SelectedField):
            if obj._fsel is None:
                if isinstance(other, SelectedField):
                    obj._fsel = other.fsel.copy()
                else:
                    raise ValueError("assign: cannot infer field selection")
            obj._multiplicity = other._multiplicity
            obj._arr = np.zeros(
                (obj._fsel.n_elems, obj._multiplicity)
                + tuple(obj._dtype.element_shape),
                dtype=obj._dtype.to_numpy(),
            )
        elif isinstance(obj, SelectedPoints):
            if obj._psel is None:
                if isinstance(other, SelectedPoints):
                    obj._psel = other._psel.copy() if other._psel is not None else None
                else:
                    raise ValueError("assign: cannot infer point selection")
            if isinstance(other, SelectedPoints):
                obj._points_dist_type = other.points_dist_type
            obj._multiplicity = other._multiplicity
            n = obj._psel.size() if obj._psel is not None else 0
            obj._arr = np.zeros(
                (n, obj._multiplicity) + tuple(obj._dtype.element_shape),
                dtype=obj._dtype.to_numpy(),
            )
        # fall through to copy values into the freshly allocated target
    # Copy values, supporting cross-family assign.
    dst_arr = np.asarray(obj)
    src_arr = np.asarray(other)
    if isinstance(obj, Field) and isinstance(other, Field):
        if dst_arr.shape == src_arr.shape:
            dst_arr[...] = src_arr
        else:
            obj_expanded = _has_expansion(obj.geo)
            other_expanded = _has_expansion(other.geo)
            if (
                obj_expanded
                and not other_expanded
                and obj.geo.total_site == other.geo.total_site
            ):
                for i in range(int(other.geo.local_volume)):
                    xl = other.geo.coordinate_from_index(i).to_tuple()
                    j = _expanded_index_from_coord(obj.geo, xl)
                    dst_arr[j] = src_arr[i]
            elif (
                other_expanded
                and not obj_expanded
                and obj.geo.total_site == other.geo.total_site
            ):
                for i in range(int(obj.geo.local_volume)):
                    xl = obj.geo.coordinate_from_index(i).to_tuple()
                    j = _expanded_index_from_coord(other.geo, xl)
                    dst_arr[i] = src_arr[j]
            else:
                raise ValueError("assign: shape mismatch")
    elif isinstance(obj, Field) and isinstance(other, SelectedField):
        if other.fsel is None:
            raise ValueError("assign: source field selection is not initialized")
        geo = obj.geo
        for i, local_idx in enumerate(other.fsel.indices):
            dst_arr[int(local_idx)] = src_arr[i]
    elif isinstance(obj, Field) and isinstance(other, SelectedPoints):
        psel = other.psel
        if psel is None:
            raise ValueError("assign: source point selection is not initialized")
        geo = obj.geo
        for i in range(other.n_points):
            xg = psel[i]
            if geo.is_local_xg(xg):
                dst_arr[int(geo.index_from_g_coordinate(xg))] = src_arr[i]
    elif isinstance(obj, SelectedField) and isinstance(other, Field):
        fsel = obj.fsel
        if fsel is None:
            raise ValueError("assign: destination field selection is not initialized")
        for i, local_idx in enumerate(fsel.indices):
            dst_arr[i] = src_arr[int(local_idx)]
    elif isinstance(obj, SelectedField) and isinstance(other, SelectedField):
        if obj.fsel is None or other.fsel is None:
            raise ValueError("assign: field selection is not initialized")
        if obj.n_elems == other.n_elems and q_is_same_indices(obj.fsel, other.fsel):
            if dst_arr.shape != src_arr.shape:
                raise ValueError("assign: shape mismatch")
            dst_arr[...] = src_arr
        else:
            # map by local index
            pos = {int(idx): i for i, idx in enumerate(obj.fsel.indices)}
            for j, local_idx in enumerate(other.fsel.indices):
                if int(local_idx) in pos:
                    dst_arr[pos[int(local_idx)]] = src_arr[j]
    elif isinstance(obj, SelectedField) and isinstance(other, SelectedPoints):
        if obj.fsel is None or other.psel is None:
            raise ValueError("assign: selection is not initialized")
        geo = obj.geo
        pos = {int(idx): i for i, idx in enumerate(obj.fsel.indices)}
        for j in range(other.n_points):
            xg = other.psel[j]
            if geo.is_local_xg(xg):
                li = int(geo.index_from_g_coordinate(xg))
                if li in pos:
                    dst_arr[pos[li]] = src_arr[j]
    elif isinstance(obj, SelectedPoints) and isinstance(other, Field):
        psel = obj.psel
        if psel is None:
            raise ValueError("assign: destination point selection is not initialized")
        geo = other.geo
        for i in range(obj.n_points):
            xg = psel[i]
            if geo is not None and geo.is_local_xg(xg):
                dst_arr[i] = src_arr[int(geo.index_from_g_coordinate(xg))]
    elif isinstance(obj, SelectedPoints) and isinstance(other, SelectedField):
        psel = obj.psel
        if psel is None or other.fsel is None:
            raise ValueError("assign: selection is not initialized")
        geo = other.geo
        pos = {int(idx): i for i, idx in enumerate(other.fsel.indices)}
        for i in range(obj.n_points):
            xg = psel[i]
            if geo is not None and geo.is_local_xg(xg):
                li = int(geo.index_from_g_coordinate(xg))
                if li in pos:
                    dst_arr[i] = src_arr[pos[li]]
    elif isinstance(obj, SelectedPoints) and isinstance(other, SelectedPoints):
        if obj.psel is None or other.psel is None:
            raise ValueError("assign: point selection is not initialized")
        if obj.n_points == other.n_points and obj.psel == other.psel:
            if dst_arr.shape != src_arr.shape:
                raise ValueError("assign: shape mismatch")
            dst_arr[...] = src_arr
        else:
            pos = {tuple(int(x) for x in p): i for i, p in enumerate(obj.psel.points)}
            for j in range(other.n_points):
                key = tuple(int(x) for x in other.psel[j])
                if key in pos:
                    dst_arr[pos[key]] = src_arr[j]
    else:
        raise TypeError("assign: unsupported source/target pair")
    return

def _clone_with_dtype_shape(obj, dtype, multiplicity):
    """Create a fresh object of the same class/selection and target dtype."""
    if isinstance(obj, Field):
        return Field(dtype, geo=obj._geo, multiplicity=multiplicity)
    if isinstance(obj, SelectedField):
        fsel = obj._fsel.copy() if obj._fsel is not None else None
        return SelectedField(dtype, fsel=fsel, multiplicity=multiplicity)
    if isinstance(obj, SelectedPoints):
        psel = obj._psel.copy() if obj._psel is not None else None
        return SelectedPoints(dtype, psel=psel, multiplicity=multiplicity)
    raise TypeError("field_io: unknown field object")

def _reinterpret_impl(obj, dtype):
    new_dtype = get_dtype(dtype)
    per_site_bytes = obj._multiplicity * obj._dtype.byte_size
    if per_site_bytes % new_dtype.byte_size != 0:
        raise ValueError(
            "field_reinterpret: byte size is not divisible by the target dtype"
        )
    new_mult = per_site_bytes // new_dtype.byte_size
    out = _clone_with_dtype_shape(obj, new_dtype, new_mult)
    src_arr = np.ascontiguousarray(np.asarray(obj))
    dst_arr = np.ascontiguousarray(np.asarray(out))
    dst_bytes = dst_arr.view(np.uint8).reshape(-1)
    src_bytes = src_arr.view(np.uint8).reshape(-1)
    if dst_bytes.size != src_bytes.size:
        raise ValueError("field_reinterpret: byte size mismatch")
    dst_bytes[...] = src_bytes
    return out

def _astype_impl(obj, dtype):
    new_dtype = get_dtype(dtype)
    src_name = obj._dtype.to_str()
    dst_name = new_dtype.to_str()
    if src_name == dst_name:
        return obj.copy()
    if src_name not in _ASTYPE_SCALAR_NAMES or dst_name not in _ASTYPE_SCALAR_NAMES:
        raise ValueError(
            f"field_astype: invalid conversion from {src_name} to {dst_name}"
        )
    if obj._dtype.is_complex and not new_dtype.is_complex:
        raise ValueError(
            f"field_astype: invalid conversion from {src_name} to {dst_name}"
        )
    out = _clone_with_dtype_shape(obj, new_dtype, obj._multiplicity)
    arr = np.asarray(obj)
    if new_dtype.is_complex:
        vals = arr.astype(new_dtype.to_numpy())
    else:
        vals = arr.real.astype(new_dtype.to_numpy())
    np.asarray(out)[...] = vals
    return out

def _sqrt_impl(obj):
    if obj._dtype.to_str() != "RealD":
        raise ValueError("field_sqrt: sqrt is supported only for RealD fields")
    out = _clone_with_dtype_shape(obj, DataType.RealD, obj._multiplicity)
    np.asarray(out)[...] = np.sqrt(np.asarray(obj))
    return out

class CommPlan:
    """Single-node communication plan for halo expansion refresh."""

    def __init__(self):
        self._marks = None

    def _init_from_marks(self, marks):
        if not isinstance(marks, Field):
            raise TypeError(
                f"CommPlan: marks must be a Field, got {type(marks).__name__}"
            )
        if marks.dtype is not DataType.Char:
            raise TypeError("CommPlan: marks must be a Char Field")
        self._marks = marks.copy()

    def copy(self):
        out = CommPlan()
        out._marks = self._marks.copy() if self._marks is not None else None
        return out

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def assign(self, other):
        if not isinstance(other, CommPlan):
            raise TypeError(
                f"CommPlan.assign: expected CommPlan, got {type(other).__name__}"
            )
        self._marks = other._marks.copy() if other._marks is not None else None

    def _apply_refresh_expanded_core(self, field):
        if not isinstance(field, Field):
            raise TypeError(
                f"CommPlan: field must be a Field, got {type(field).__name__}"
            )
        field._refresh_expanded_impl(self)

class Field:
    """
    Generic lattice field with any of the twenty-three canonical element types.\n
    The data is a writable NumPy array of shape
    ``(local_volume, multiplicity, *element_shape)`` (``element_shape`` is
    ``()`` for scalar types and ``(4,)`` for Coordinate/CoordinateD).  Axis 0
    is the flat local site index with the first coordinate varying fastest.
    """

    def __init__(self, dtype, geo=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"Field: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if geo is not None and not isinstance(geo, Geometry):
            raise TypeError(
                f"Field: geo must be a Geometry or None, got {type(geo).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                f"Field: multiplicity must be an int, got {type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("Field: multiplicity must be non-negative")
        self._dtype = get_dtype(dtype)
        self._geo = None
        self._multiplicity = 0
        self._arr = np.zeros(
            (0, 0) + self._dtype.element_shape, dtype=self._dtype.to_numpy()
        )
        if geo is not None:
            self._reinit_from_geo(geo, multiplicity)

    def _reinit_from_geo(self, geo, multiplicity=None):
        """Internal reinitialization; not part of the clean public API."""
        if geo is not None and not isinstance(geo, Geometry):
            raise TypeError("Field: geo must be a Geometry or None")
        if multiplicity is None:
            multiplicity = self._multiplicity
        self._geo = geo
        self._multiplicity = int(multiplicity)
        if geo is None:
            self._arr = np.zeros(
                (0, max(self._multiplicity, 0)) + self._dtype.element_shape,
                dtype=self._dtype.to_numpy(),
            )
            return self
        shape = (
            _field_volume_for_geo(geo),
            max(self._multiplicity, 0),
        ) + self._dtype.element_shape
        self._arr = np.zeros(shape, dtype=self._dtype.to_numpy())
        return self

    @property
    def dtype(self):
        return self._dtype

    @property
    def geo(self):
        return self._geo

    @property
    def multiplicity(self):
        return self._multiplicity

    @property
    def total_site(self):
        if self._geo is None:
            return _default_psel_coordinate()
        return Coordinate(self._geo.total_site)

    @property
    def initialized(self):
        return self._geo is not None and self._multiplicity > 0

    @property
    def sizeof_m(self):
        return self._dtype.byte_size

    @property
    def view_count(self):
        return 0

    @property
    def n_sites(self):
        if self._multiplicity <= 0 or self._geo is None:
            return 0
        return _field_volume_for_geo(self._geo)

    @property
    def local_volume(self):
        return self._geo.local_volume if self._geo is not None else 0

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def zeros_like(self):
        out = type(self).__new__(type(self))
        out._dtype = self._dtype
        out._geo = self._geo
        out._multiplicity = self._multiplicity
        out._arr = np.zeros_like(self._arr)
        return out

    def reinterpret(self, dtype):
        return _reinterpret_impl(self, dtype)

    def astype(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"Field.astype: dtype must be a DataType, got {type(dtype).__name__}"
            )
        return _astype_impl(self, dtype)

    def assign(self, other):
        return _assign_impl(self, other)

    def sqrt(self):
        return _sqrt_impl(self)

    def is_initialized(self):
        return self.initialized

    def _is_initialized(self):
        return self.initialized

    def __array__(self, dtype=None, copy=None):
        arr = self._arr
        if dtype is not None:
            arr = arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    def __getitem__(self, idx):
        return self._arr[idx]

    def __setitem__(self, idx, val):
        self._arr[idx] = val

    def __len__(self):
        return self._arr.shape[0]

    def copy(self):
        out = type(self).__new__(type(self))
        out._dtype = self._dtype
        out._geo = self._geo
        out._multiplicity = self._multiplicity
        out._arr = self._arr.copy()
        return out

    def set_zero(self):
        self._arr[...] = 0

    def qnorm(self):
        arr = np.asarray(self._arr)
        if np.iscomplexobj(arr):
            return float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        return float(np.sum(arr.astype(np.float64) ** 2))

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        return _object_get_data_sig(self, rng)

    def crc32(self):
        """Return the decomposition-independent CRC32 checksum."""
        return _object_crc32(self)

    def set_unit(self, coef=1.0):
        if not self.initialized:
            raise ValueError("set_unit: field is not initialized")
        arr = np.asarray(self)
        shape = tuple(self._dtype.element_shape)
        if len(shape) == 2 and shape[0] == shape[1]:
            arr[...] = 0
            for i in range(shape[0]):
                arr[(slice(None), slice(None)) + (i, i)] = coef
        else:
            arr[...] = coef

    def set_rand(self, rng, upper=1.0, lower=0.0):
        _object_rand_fill(self, rng, upper=float(upper), lower=float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        _object_rand_fill(
            self,
            rng,
            gaussian=True,
            center=float(center),
            sigma=float(sigma),
        )

    def qnorm_field(self):
        return _make_real_selected(self, _qnorm_field_array(self))

    def glb_sum(self):
        psel = _single_points_selection(self.total_site)
        sp = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        np.asarray(sp)[0] = _glb_sum_values(self)
        return sp

    def glb_sum_tslice(self, *, t_dir=3):
        psel = _tslice_points_selection(self.total_site, t_dir=int(t_dir))
        sp = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        np.asarray(sp)[...] = _glb_tslice_values(self, int(t_dir))
        return sp

    def glb_max(self):
        psel = _single_points_selection(self.total_site)
        sp = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        np.asarray(sp)[0] = _glb_maxmin_values(self, True)
        return sp

    def glb_min(self):
        psel = _single_points_selection(self.total_site)
        sp = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        np.asarray(sp)[0] = _glb_maxmin_values(self, False)
        return sp

    def shift(self, shift=None, is_reflect=False):
        return _field_shift_impl(self, shift, bool(is_reflect))

    def expanded(self, left, right):
        geo_e = _make_expanded_geometry(self.geo, left, right)
        try:
            out = type(self)(self._dtype, geo_e, self._multiplicity)
        except TypeError:
            out = type(self)(geo_e)
        out.assign(self)
        return out

    def _refresh_expanded_impl(self, comm_plan=None):
        if comm_plan is not None and not isinstance(comm_plan, CommPlan):
            raise TypeError(
                "Field.refresh_expanded: comm_plan must be a CommPlan or None, "
                f"got {type(comm_plan).__name__}"
            )
        geo = self.geo
        if geo is None or not _has_expansion(geo):
            return
        arr = np.asarray(self)
        node_site = geo.node_site.to_tuple()
        total_site = geo.total_site.to_tuple()
        # Copy periodic halo values from the compact region when available.
        for i in range(_field_volume_for_geo(geo)):
            xl = _expanded_coord_from_index(geo, i)
            if all(0 <= int(xl[mu]) < int(node_site[mu]) for mu in range(4)):
                continue
            xg = [
                int(xl[mu]) % int(total_site[mu]) if int(total_site[mu]) else 0
                for mu in range(4)
            ]
            # The compact data lives at the shifted interior positions of the
            # expanded array, not at the compact row index.
            j = _expanded_index_from_coord(geo, xg)
            if 0 <= j < arr.shape[0]:
                arr[i] = arr[j]

    def refresh_expanded(self, comm_plan=None):
        self._refresh_expanded_impl(comm_plan)

    def refresh_expanded_1(self):
        self._refresh_expanded_impl(None)

    def get_xg(self, xg, m=None):
        if isinstance(xg, Coordinate):
            pts = [xg]
        else:
            pts = xg
        psel = PointsSelection(self.total_site, pts)
        mult = self._multiplicity if m is None else 1
        sp = SelectedPoints(self._dtype, psel, mult)
        out = np.asarray(sp)
        geo = self.geo
        src = np.asarray(self)
        for i in range(psel.size()):
            xg_i = psel[i]
            if geo.is_local_xg(xg_i):
                li = int(geo.index_from_g_coordinate(xg_i))
                if m is None:
                    out[i] = src[li]
                else:
                    out[i, 0] = src[li, int(m)]
        return sp

    def set_xg(self, xg, value, m=None):
        if isinstance(xg, Coordinate):
            pts = [xg]
        else:
            pts = xg
        psel = PointsSelection(self.total_site, pts)
        mult = self._multiplicity if m is None else 1
        sp = SelectedPoints(self._dtype, psel, mult)
        val = np.asarray(value)
        target = np.asarray(sp)
        # Mirror qlat: assign the flattened value array into the flattened
        # selected-points buffer, so a scalar broadcasts over every entry and a
        # size mismatch still raises instead of being silently reshaped.
        target.ravel()[:] = val.ravel()
        geo = self.geo
        src = np.asarray(self)
        for i in range(psel.size()):
            xg_i = psel[i]
            if geo.is_local_xg(xg_i):
                li = int(geo.index_from_g_coordinate(xg_i))
                if m is None:
                    src[li] = target[i]
                else:
                    src[li, int(m)] = target[i, 0]

    def _require_field_arg(self, other, name, dtype):
        if not isinstance(other, Field):
            raise TypeError(
                f"Field.{name}: expected a Field, got {type(other).__name__}"
            )
        if other._dtype is not dtype:
            raise TypeError(
                f"Field.{name}: expected {dtype.to_str()} Field, got "
                f"{other._dtype.to_str()}"
            )

    def _require_dtype(self, name, dtype):
        if self._dtype is not dtype:
            raise TypeError(
                f"Field.{name}: expected {dtype.to_str()} Field, got "
                f"{self._dtype.to_str()}"
            )

    def assign_real_part(self, cf):
        self._require_dtype("assign_real_part", DataType.RealD)
        self._require_field_arg(cf, "assign_real_part", DataType.ComplexD)
        np.asarray(self)[...] = np.asarray(cf).real

    def assign_complex_from_real(self, sf):
        self._require_dtype("assign_complex_from_real", DataType.ComplexD)
        self._require_field_arg(sf, "assign_complex_from_real", DataType.RealD)
        np.asarray(self)[...] = np.asarray(sf).astype(np.complex128)

    def assign_abs(self, cf):
        self._require_dtype("assign_abs", DataType.RealD)
        self._require_field_arg(cf, "assign_abs", DataType.ComplexD)
        np.asarray(self)[...] = np.abs(np.asarray(cf))

    def assign_ratio(self, sf1, sf2):
        self._require_dtype("assign_ratio", DataType.RealD)
        self._require_field_arg(sf1, "assign_ratio", DataType.RealD)
        self._require_field_arg(sf2, "assign_ratio", DataType.RealD)
        with np.errstate(divide="ignore", invalid="ignore"):
            np.asarray(self)[...] = np.asarray(sf1) / np.asarray(sf2)

    def assign_less_than(self, field, sf2):
        self._require_dtype("assign_less_than", DataType.RealD)
        self._require_field_arg(field, "assign_less_than", DataType.RealD)
        self._require_field_arg(sf2, "assign_less_than", DataType.RealD)
        np.asarray(self)[...] = np.asarray(field) < np.asarray(sf2)

    def reciprocal(self):
        self._require_dtype("reciprocal", DataType.RealD)
        arr = np.asarray(self)
        with np.errstate(divide="ignore", invalid="ignore"):
            arr[...] = 1.0 / arr

    def multiply(self, factor):
        self._require_dtype("multiply", DataType.RealD)
        self._require_field_arg(factor, "multiply", DataType.RealD)
        np.asarray(self)[...] = np.asarray(self) * np.asarray(factor)

    def __imul__(self, factor):
        arr = np.asarray(self)
        if isinstance(factor, (int, float)):
            arr[...] = arr * float(factor)
        elif isinstance(factor, complex):
            if self._dtype.is_complex:
                arr[...] = arr * complex(factor)
            elif factor.imag == 0.0:
                arr[...] = arr * float(factor.real)
            else:
                raise ValueError(
                    f"Field.__imul__: cannot multiply {self._dtype.to_str()} "
                    f"by complex factor {factor}"
                )
        elif isinstance(factor, Field):
            if factor._dtype is not DataType.RealD and not factor._dtype.is_complex:
                raise TypeError(
                    "Field.__imul__: field factor must be RealD or ComplexD"
                )
            if self._dtype.is_complex:
                arr[...] = arr * np.asarray(factor)
            elif factor._dtype.is_complex:
                raise ValueError(
                    "Field.__imul__: cannot multiply real field by complex field"
                )
            else:
                arr[...] = arr * np.asarray(factor)
        else:
            raise TypeError(
                f"Field.__imul__: unsupported factor type {type(factor).__name__}"
            )
        return self

    def __iadd__(self, other):
        if isinstance(other, Field):
            np.asarray(self)[...] = np.asarray(self) + np.asarray(other)
        elif isinstance(other, SelectedField):
            if other.fsel is None:
                raise ValueError("Field.__iadd__: field selection is not initialized")
            arr = np.asarray(self)
            src = np.asarray(other)
            for i, li in enumerate(other.fsel.indices):
                arr[int(li)] = arr[int(li)] + src[i]
        elif isinstance(other, SelectedPoints):
            if other.psel is None:
                raise ValueError("Field.__iadd__: point selection is not initialized")
            arr = np.asarray(self)
            src = np.asarray(other)
            geo = self.geo
            for i in range(other.n_points):
                xg = other.psel[i]
                if geo.is_local_xg(xg):
                    li = int(geo.index_from_g_coordinate(xg))
                    arr[li] = arr[li] + src[i]
        else:
            raise TypeError(
                f"Field.__iadd__: unsupported operand {type(other).__name__}"
            )
        return self

    def __isub__(self, other):
        if isinstance(other, Field):
            np.asarray(self)[...] = np.asarray(self) - np.asarray(other)
        elif isinstance(other, SelectedField):
            if other.fsel is None:
                raise ValueError("Field.__isub__: field selection is not initialized")
            arr = np.asarray(self)
            src = np.asarray(other)
            for i, li in enumerate(other.fsel.indices):
                arr[int(li)] = arr[int(li)] - src[i]
        elif isinstance(other, SelectedPoints):
            if other.psel is None:
                raise ValueError("Field.__isub__: point selection is not initialized")
            arr = np.asarray(self)
            src = np.asarray(other)
            geo = self.geo
            for i in range(other.n_points):
                xg = other.psel[i]
                if geo.is_local_xg(xg):
                    li = int(geo.index_from_g_coordinate(xg))
                    arr[li] = arr[li] - src[i]
        else:
            raise TypeError(
                f"Field.__isub__: unsupported operand {type(other).__name__}"
            )
        return self

    def _apply_loaded(self, total_site, multiplicity, arr):
        geo = Geometry(Coordinate(list(total_site)))
        self._geo = geo
        self._multiplicity = int(multiplicity)
        self._arr = np.ascontiguousarray(arr)
        return self

    def save(
        self,
        target,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
        skip_if_exists=False,
    ):
        """Save the field to a local path, distributed directory, or archive."""
        _validate_precision(precision)
        _validate_endian(endian)
        if isinstance(target, ShuffledFieldsWriter):
            if new_size_node is not None:
                raise ValueError(
                    "Field.save: new_size_node is not allowed for archive targets"
                )
            if field_name is None:
                raise ValueError("Field.save: field_name is required for archives")
            return _archive_save_field(
                self, target, str(field_name), precision, endian, bool(skip_if_exists)
            )
        if isinstance(target, (str, os.PathLike)):
            if field_name is not None:
                raise ValueError("Field.save: field_name is only valid for archives")
            if skip_if_exists:
                raise ValueError(
                    "Field.save: skip_if_exists is only valid for archive targets"
                )
            path = os.fspath(target)
            if new_size_node is not None:
                return _dist_save_field(self, path, precision, endian, new_size_node)
            return _local_save_field(self, path, precision, endian)
        raise TypeError(
            f"Field.save: target must be a path or a ShuffledFieldsWriter, got {type(target).__name__}"
        )

    def load(
        self,
        source,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
    ):
        """Load the field from a local path, distributed directory, or archive."""
        _validate_precision(precision)
        _validate_endian(endian)
        if isinstance(source, ShuffledFieldsReader):
            if new_size_node is not None:
                raise ValueError(
                    "Field.load: new_size_node is not allowed for archive sources"
                )
            if field_name is None:
                raise ValueError("Field.load: field_name is required for archives")
            return _archive_load_field(self, source, str(field_name), precision, endian)
        if isinstance(source, (str, os.PathLike)):
            if field_name is not None:
                raise ValueError("Field.load: field_name is only valid for archives")
            path = os.fspath(source)
            dist_root = _dist_root_for_path(path)
            if dist_root is not None:
                return _dist_load_field(
                    self, dist_root, precision, endian, new_size_node
                )
            if new_size_node is not None:
                raise ValueError(
                    "Field.load: new_size_node was given but the path is not a "
                    "distributed/QAR field directory"
                )
            return _local_load_field(self, path, precision, endian)
        raise TypeError(
            f"Field.load: source must be a path or a ShuffledFieldsReader, got {type(source).__name__}"
        )

    def __repr__(self):
        return (
            f"Field(dtype={self._dtype.to_str()},"
            f" total_site={self.total_site.to_list() if self._geo is not None else None},"
            f" multiplicity={self._multiplicity})"
        )

def _local_save_field(field, path, precision, endian):
    if not field.initialized:
        raise ValueError("Field.save: field is not initialized")
    if path.endswith("/") or os.path.isdir(path):
        raise ValueError(
            "Field.save: local file target must be a file path (use "
            "new_size_node for a distributed directory)"
        )
    stored_big = _stored_big_for(endian, is_archive=False)
    blocks, stored_mult, stored_sizeof, _word_size, _converted = _stored_blocks(
        field._arr, field._dtype, precision, stored_big
    )
    payload = blocks.tobytes()
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    header = _make_field_header(
        field._dtype,
        field.total_site,
        stored_mult,
        stored_sizeof,
        crc,
    )
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    partial = path + ".partial"
    with open(partial, "wb") as f:
        f.write(header)
        f.write(payload)
    os.replace(partial, path)
    return len(payload)

def _local_load_field(field, path, precision, endian):
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Field.load: file does not exist: '{path}'")
    with open(path, "rb") as f:
        raw = f.read()
    total_site, stored_mult, stored_sizeof, crc, offset = _parse_field_header(raw, path)
    payload = raw[offset:]
    calc_crc = zlib.crc32(payload) & 0xFFFFFFFF
    if calc_crc != crc:
        raise ValueError(
            f"Field.load: '{path}': field_crc32 mismatch "
            f"(header {crc:08X}, data {calc_crc:08X})"
        )
    total_volume = _product(total_site)
    block_bytes = stored_mult * stored_sizeof
    if len(payload) != total_volume * block_bytes:
        raise ValueError(
            f"Field.load: '{path}': payload size {len(payload)} does not match "
            f"header ({total_volume} sites * {block_bytes} bytes/site)"
        )
    blocks = np.frombuffer(payload, dtype=np.uint8).reshape(total_volume, block_bytes)
    stored_big = _stored_big_for(endian, is_archive=False)
    arr, out_mult = _decode_blocks(
        blocks,
        field._dtype,
        precision,
        stored_big,
        stored_mult=stored_mult,
        stored_sizeof=stored_sizeof,
        require_sizeof_match=True,
    )
    field._apply_loaded(total_site, out_mult, arr)
    return len(payload)

def _dist_file_parts(num_nodes, id_node):
    ndir = min(int(num_nodes), 32)
    dir_size = (int(num_nodes) - 1) // ndir + 1
    id_dir = int(id_node) // dir_size
    return id_dir, int(id_node)

def _dist_file_name(path, num_nodes, id_node):
    id_dir, ident = _dist_file_parts(num_nodes, id_node)
    return os.path.join(path, f"{id_dir:02d}", f"{ident:010d}")

def _write_dist_geo_info(path, total_site, new_size_node, stored_mult, stored_sizeof):
    total_site = _coord_tuple(total_site)
    new_size_node = _coord_tuple(new_size_node)
    num_node = _product(new_size_node)
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    local_volume = _product(node_site)
    node_file_size = stored_sizeof * stored_mult * local_volume
    pi = float(np.pi)
    pi_bytes = np.array([pi], dtype=np.float64).tobytes()
    pif_bytes = np.array([pi], dtype=np.float32).tobytes()
    text = (
        f"node_file_size = {node_file_size}\n"
        f"multiplicity = {stored_mult}\n"
        f"sizeof(M) = {stored_sizeof}\n"
        f"geo.geon.num_node = {num_node}\n"
        f"geo.geon.size_node[0] = {new_size_node[0]}\n"
        f"geo.geon.size_node[1] = {new_size_node[1]}\n"
        f"geo.geon.size_node[2] = {new_size_node[2]}\n"
        f"geo.geon.size_node[3] = {new_size_node[3]}\n"
        f"geo.local_volume() = {local_volume}\n"
        f"geo.node_site[0] = {node_site[0]}\n"
        f"geo.node_site[1] = {node_site[1]}\n"
        f"geo.node_site[2] = {node_site[2]}\n"
        f"geo.node_site[3] = {node_site[3]}\n"
        f"PI = {pi:.20f}\n"
        f"PI_double = {' '.join(format(b, 'x') for b in pi_bytes)}\n"
        f"PI_float = {' '.join(format(b, 'x') for b in pif_bytes)}\n"
    )
    with open(os.path.join(path, "geo-info.txt"), "w") as f:
        f.write(text)

def _read_dist_geo_info(path):
    fn = os.path.join(path, "geo-info.txt")
    if not os.path.isfile(fn):
        raise FileNotFoundError(f"field_io: missing geo-info.txt in '{path}'")
    values = {}
    with open(fn, "r") as f:
        for line in f:
            if " = " in line:
                key, value = line.rstrip("\n").split(" = ", 1)
                values[key.strip()] = value.strip()
    try:
        stored_mult = int(values["multiplicity"])
        stored_sizeof = int(values["sizeof(M)"])
        num_node = int(values["geo.geon.num_node"])
        size_node = tuple(int(values[f"geo.geon.size_node[{i}]"]) for i in range(4))
        local_volume = int(values["geo.local_volume()"])
        node_site = tuple(int(values[f"geo.node_site[{i}]"]) for i in range(4))
        node_file_size = int(values["node_file_size"])
    except (KeyError, ValueError):
        raise ValueError(f"field_io: malformed geo-info.txt in '{path}'") from None
    total_site = tuple(size_node[mu] * node_site[mu] for mu in range(4))
    if num_node != _product(size_node):
        raise ValueError("field_io: geo-info num_node/size_node mismatch")
    if local_volume != _product(node_site):
        raise ValueError("field_io: geo-info local_volume/node_site mismatch")
    if node_file_size != local_volume * stored_mult * stored_sizeof:
        raise ValueError("field_io: geo-info node_file_size mismatch")
    return {
        "total_site": total_site,
        "stored_mult": stored_mult,
        "stored_sizeof": stored_sizeof,
        "new_size_node": size_node,
        "num_node": num_node,
        "local_volume": local_volume,
        "node_site": node_site,
        "node_file_size": node_file_size,
    }

def _dist_save_field(field, path, precision, endian, new_size_node):
    if not field.initialized:
        raise ValueError("Field.save: field is not initialized")
    new_size_node = _coord_tuple(new_size_node)
    total_site = _coord_tuple(field.total_site)
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError(
                "Field.save: new_size_node must be a positive divisor of total_site"
            )
    stored_big = _stored_big_for(endian, is_archive=False)
    blocks, stored_mult, stored_sizeof, _word_size, _converted = _stored_blocks(
        field._arr, field._dtype, precision, stored_big
    )
    node_blocks, _node_site = _split_blocks_by_new_node(
        blocks, total_site, new_size_node
    )
    num_node = _product(new_size_node)
    os.makedirs(path, exist_ok=True)
    for d in range(min(num_node, 32)):
        os.makedirs(os.path.join(path, f"{d:02d}"), exist_ok=True)
    total_bytes = 0
    crcs = []
    for id_node in range(num_node):
        data = node_blocks[id_node].tobytes()
        fn = _dist_file_name(path, num_node, id_node)
        with open(fn, "wb") as f:
            f.write(data)
        total_bytes += len(data)
        crcs.append(zlib.crc32(data) & 0xFFFFFFFF)
    _write_dist_geo_info(path, total_site, new_size_node, stored_mult, stored_sizeof)
    be_crcs = b"".join(struct.pack(">I", c) for c in crcs)
    global_crc = zlib.crc32(be_crcs) & 0xFFFFFFFF
    with open(os.path.join(path, "checksums.txt"), "w") as f:
        f.write(f"{global_crc:08X}\n\n")
        f.writelines(f"{c:08X}\n" for c in crcs)
    with open(os.path.join(path, "checkpoint"), "wb") as f:
        pass
    return total_bytes

def _dist_root_for_path(path):
    """Return the distributed/QAR root directory for a directory or chunk path."""
    if os.path.isdir(path):
        if os.path.isfile(os.path.join(path, "geo-info.txt")):
            return path
        return None
    if not os.path.isfile(path):
        return None
    cur = os.path.dirname(os.path.abspath(path))
    for _ in range(4):
        if os.path.isfile(os.path.join(cur, "geo-info.txt")):
            return cur
        parent = os.path.dirname(cur)
        if parent == cur:
            break
        cur = parent
    return None

def _dist_load_field(field, path, precision, endian, new_size_node_arg):
    info = _read_dist_geo_info(path)
    if new_size_node_arg is not None:
        if _coord_tuple(new_size_node_arg) != info["new_size_node"]:
            raise ValueError(
                "Field.load: new_size_node argument does not match the "
                "distributed directory geo-info.txt"
            )
    total_site = info["total_site"]
    new_size_node = info["new_size_node"]
    num_node = info["num_node"]
    node_local_volume = info["local_volume"]
    node_file_size = info["node_file_size"]
    _product(total_site)
    block_bytes = node_file_size // node_local_volume
    # Verify checksums if present.
    checksum_path = os.path.join(path, "checksums.txt")
    crcs = None
    if os.path.isfile(checksum_path):
        with open(checksum_path, "r") as f:
            lines = [line.strip() for line in f.read().splitlines()]
        if len(lines) >= 2 + num_node:
            try:
                stored_global = int(lines[0], 16)
                crcs = [int(lines[2 + i], 16) for i in range(num_node)]
            except ValueError:
                crcs = None
    node_blocks = []
    total_read = 0
    for id_node in range(num_node):
        fn = _dist_file_name(path, num_node, id_node)
        if not os.path.isfile(fn):
            raise FileNotFoundError(f"Field.load: missing distributed data file '{fn}'")
        with open(fn, "rb") as f:
            data = f.read()
        if len(data) != node_file_size:
            raise ValueError(
                f"Field.load: file '{fn}' has {len(data)} bytes; expected "
                f"{node_file_size}"
            )
        if crcs is not None:
            calc = zlib.crc32(data) & 0xFFFFFFFF
            if calc != crcs[id_node]:
                raise ValueError(
                    f"Field.load: checksum mismatch for distributed file '{fn}'"
                )
        node_blocks.append(
            np.frombuffer(data, dtype=np.uint8).reshape(node_local_volume, block_bytes)
        )
        total_read += len(data)
    if crcs is not None:
        global_crc = (
            zlib.crc32(b"".join(struct.pack(">I", c) for c in crcs)) & 0xFFFFFFFF
        )
        if global_crc != stored_global:
            raise ValueError("Field.load: overall checksum mismatch")
    blocks = _join_blocks_from_new_node(node_blocks, total_site, new_size_node)
    stored_big = _stored_big_for(endian, is_archive=False)
    arr, out_mult = _decode_blocks(
        blocks,
        field._dtype,
        precision,
        stored_big,
        stored_mult=info["stored_mult"],
        stored_sizeof=info["stored_sizeof"],
        require_sizeof_match=True,
    )
    field._apply_loaded(total_site, out_mult, arr)
    return total_read

# ---------------------------------------------------------------------------
# Archive record / QAR helpers
# ---------------------------------------------------------------------------

def _archive_record_bytes(
    name,
    total_site,
    size_node,
    data,
    *,
    sparse,
    crc=None,
):
    name_b = name.encode("utf-8")
    if crc is None:
        crc = zlib.crc32(data) & 0xFFFFFFFF
    gd = [int(total_site[mu]) for mu in range(4)]
    if sparse:
        gd[0] = -gd[0]
    procs = [int(size_node[mu]) for mu in range(4)]
    out = bytearray()
    out += struct.pack("<i", len(name_b) + 1)
    out += name_b + b"\x00"
    out += struct.pack("<I", crc & 0xFFFFFFFF)
    out += struct.pack("<i", 4)
    out += struct.pack("<4i", *gd)
    out += struct.pack("<4i", *procs)
    out += struct.pack("<q", len(data))
    out += data
    return bytes(out)

def _parse_archive_record(raw, offset, path="<archive>"):
    n = len(raw)
    if offset + 4 > n:
        raise ValueError(f"field_io: truncated archive record in '{path}'")
    (tag_len,) = struct.unpack_from("<i", raw, offset)
    if tag_len < 1 or offset + 4 + tag_len + 48 > n:
        raise ValueError(f"field_io: malformed archive tag in '{path}'")
    name = raw[offset + 4 : offset + 4 + tag_len - 1].decode("utf-8")
    if raw[offset + 4 + tag_len - 1] != 0:
        raise ValueError("field_io: archive field name is not NUL terminated")
    pos = offset + 4 + tag_len
    (crc,) = struct.unpack_from("<I", raw, pos)
    (nd,) = struct.unpack_from("<i", raw, pos + 4)
    if nd != 4:
        raise ValueError(f"field_io: unsupported archive nd={nd}")
    gd = struct.unpack_from("<4i", raw, pos + 8)
    procs = struct.unpack_from("<4i", raw, pos + 24)
    (data_len,) = struct.unpack_from("<q", raw, pos + 40)
    data_start = pos + 48
    data_end = data_start + data_len
    if data_end > n:
        raise ValueError(f"field_io: truncated archive data in '{path}'")
    data = raw[data_start:data_end]
    calc_crc = zlib.crc32(data) & 0xFFFFFFFF
    if calc_crc != crc:
        raise ValueError(
            f"field_io: archive CRC mismatch for field '{name}' in '{path}'"
        )
    sparse = gd[0] < 0
    total_site = ((abs(gd[0]) if sparse else gd[0]), gd[1], gd[2], gd[3])
    return {
        "name": name,
        "crc": crc,
        "total_site": tuple(total_site),
        "num_procs": tuple(procs),
        "sparse": sparse,
        "data": data,
        "offset_start": offset,
        "offset_stop": data_end,
        "data_len": data_len,
    }, data_end

def _make_qar(segments):
    """Build a QAR file and segment infos from ``(fn, info, payload)`` items."""
    out = bytearray(_QAR_HEADER)
    infos = []
    for fn, info, payload in segments:
        fn_b = fn.encode("utf-8")
        info_b = info.encode("utf-8")
        offset = len(out)
        header = f"QAR-FILE {len(fn_b)} {len(info_b)} {len(payload)}"
        header_line = header + "\n"
        offset_fn = offset + len(header_line)
        offset_info = offset_fn + len(fn_b) + 1
        offset_data = offset_info + len(info_b) + 1
        offset_end = offset_data + len(payload) + 2
        out += header_line.encode("ascii")
        out += fn_b + b"\n"
        out += info_b + b"\n"
        out += payload
        out += b"\n\n"
        infos.append(
            {
                "fn": fn,
                "fn_len": len(fn_b),
                "info_len": len(info_b),
                "data_len": len(payload),
                "offset": offset,
                "offset_fn": offset_fn,
                "offset_info": offset_info,
                "offset_data": offset_data,
                "offset_end": offset_end,
            }
        )
    return bytes(out), infos

def _make_qar_index(qar_bytes):
    return _make_qar_index_from_infos(_parse_qar(qar_bytes))

def _make_qar_index_from_infos(segments):
    lines = [_QAR_IDX_HEADER.decode("ascii")]
    for j, seg in enumerate(segments):
        lines.append(f"QAR-FILE-IDX 0 {j} {seg['fn_len']}\n")
        lines.append(seg["fn"] + "\n")
        lines.append(
            f"{seg['offset']} {seg['offset_fn']} {seg['offset_info']} "
            f"{seg['offset_data']} {seg['offset_end']} {seg['fn_len']} "
            f"{seg['info_len']} {seg['data_len']}\n"
        )
        lines.append("\n")
    return "".join(lines).encode("utf-8")

def _parse_qar(raw):
    if not raw.startswith(_QAR_HEADER):
        raise ValueError("field_io: not a QAR file")
    off = len(_QAR_HEADER)
    segments = []
    while off < len(raw):
        # Find the end-of-line of the segment header.
        nl = raw.find(b"\n", off)
        if nl < 0:
            raise ValueError("field_io: truncated QAR segment header")
        header = raw[off:nl].decode("ascii")
        if not header.startswith("QAR-FILE "):
            raise ValueError("field_io: malformed QAR segment header")
        try:
            fn_len, info_len, data_len = (
                int(x) for x in header[len("QAR-FILE ") :].split()
            )
        except ValueError:
            raise ValueError("field_io: malformed QAR segment header") from None
        offset = off
        offset_fn = nl + 1
        fn_start = offset_fn
        fn_end = fn_start + fn_len
        if fn_end + 2 > len(raw):
            raise ValueError("field_io: truncated QAR segment")
        fn = raw[fn_start:fn_end].decode("utf-8")
        if raw[fn_end : fn_end + 1] != b"\n":
            raise ValueError("field_io: malformed QAR file name")
        offset_info = fn_end + 1
        info_start = offset_info
        info_end = info_start + info_len
        if info_end + 1 > len(raw):
            raise ValueError("field_io: truncated QAR segment info")
        info = raw[info_start:info_end].decode("utf-8")
        if raw[info_end : info_end + 1] != b"\n":
            raise ValueError("field_io: malformed QAR segment info")
        offset_data = info_end + 1
        data_end = offset_data + data_len
        if data_end + 2 > len(raw):
            raise ValueError("field_io: truncated QAR segment data")
        payload = raw[offset_data:data_end]
        if raw[data_end : data_end + 2] != b"\n\n":
            raise ValueError("field_io: missing QAR segment separator")
        offset_end = data_end + 2
        segments.append(
            {
                "fn": fn,
                "fn_len": fn_len,
                "info": info,
                "info_len": info_len,
                "data_len": data_len,
                "payload": payload,
                "offset": offset,
                "offset_fn": offset_fn,
                "offset_info": offset_info,
                "offset_data": offset_data,
                "offset_end": offset_end,
            }
        )
        off = offset_end
    return segments

def _field_index_text(name, sparse, starts, stops):
    return (
        f"{len(name)}\n{name}\n"
        f"{'sparse' if sparse else 'dense'}\n"
        + " ".join(str(int(x)) for x in starts)
        + "\n"
        + " ".join(str(int(x)) for x in stops)
        + "\n"
    )

def _parse_field_index_text(text):
    lines = text.split("\n")
    pos = 0
    try:
        fn_len = int(lines[pos])
        pos += 1
        name = lines[pos]
        pos += 1
        if len(name) != fn_len:
            raise ValueError("field_io: field index name length mismatch")
        kind = lines[pos]
        pos += 1
        if kind not in ("dense", "sparse"):
            raise ValueError("field_io: malformed field index kind")
        starts = [int(x) for x in lines[pos].split()] if lines[pos] else []
        pos += 1
        stops = [int(x) for x in lines[pos].split()] if lines[pos] else []
        pos += 1
    except (IndexError, ValueError):
        raise ValueError("field_io: malformed field index text") from None
    return name, kind == "sparse", starts, stops

class _ArchiveRecord:
    __slots__ = ("data", "data_len", "name", "num_procs", "raw", "sparse", "total_site")

    def __init__(self, name, sparse, total_site, num_procs, data, raw):
        self.name = name
        self.sparse = sparse
        self.total_site = total_site
        self.num_procs = num_procs
        self.data = data
        self.data_len = len(data)
        self.raw = raw

class ShuffledFieldsWriter:
    """
    Writer for qlat's shuffled archive directory.\n
    ``open_fields(path, "w", Coordinate(new_size_node))`` creates one; fields
    are appended with :meth:`Field.save` / :meth:`SelectedField.save` passing
    the writer as target.  The archive consists of ``geon-info.txt``,
    ``index.qar``, ``index.qar.idx`` and the per-node data files
    ``%02d/%010d``.
    """

    def __init__(self, path, new_size_node=None, is_append=False):
        self.path = os.fspath(path)
        self._closed = False
        self._new_size_node = (
            Coordinate([1, 1, 1, 1]) if new_size_node is None else _coord(new_size_node)
        )
        self._records = []  # list of dicts with per-node raw record bytes
        self._names = set()
        if is_append and os.path.isdir(self.path):
            self._load_existing()
        elif is_append and os.path.isdir(self.path):
            pass

    def _load_existing(self):
        reader = ShuffledFieldsReader(self.path)
        self._new_size_node = Coordinate(reader.new_size_node)
        for name in reader.list():
            recs = reader._entries[name]
            per_node = [r["raw"] for r in recs]
            first = recs[0]
            self._records.append(
                {
                    "name": name,
                    "sparse": first["sparse"],
                    "total_site": first["total_site"],
                    "node_records": per_node,
                    "data_lens": [len(r["data"]) for r in recs],
                }
            )
            self._names.add(name)

    @property
    def new_size_node(self):
        return Coordinate(self._new_size_node)

    def _num_node(self):
        return _volume(self._new_size_node)

    def has(self, fn):
        return str(fn) in self._names

    def __contains__(self, fn):
        return self.has(fn)

    def list(self):
        return [rec["name"] for rec in self._records]

    def _add_record(self, name, sparse, total_site, node_records, data_lens):
        self._records.append(
            {
                "name": name,
                "sparse": sparse,
                "total_site": tuple(int(x) for x in total_site),
                "node_records": list(node_records),
                "data_lens": list(data_lens),
            }
        )
        self._names.add(name)

    def flush(self):
        """Write the current archive state to disk and return ``self``."""
        self._sync_to_disk()
        return self

    def _sync_to_disk(self, write_index=True):
        path = self.path
        num_node = self._num_node()
        os.makedirs(path, exist_ok=True)
        for d in range(min(num_node, 32)):
            os.makedirs(os.path.join(path, f"{d:02d}"), exist_ok=True)
        # geon-info.txt
        size_node = _coord_tuple(self._new_size_node)
        geon_text = f"geon.num_node = {num_node}\n" + "".join(
            f"geon.size_node[{i}] = {size_node[i]}\n" for i in range(4)
        )
        with open(os.path.join(path, "geon-info.txt"), "w") as f:
            f.write(geon_text)
        # Data files and field index offsets.
        node_buffers = [bytearray() for _ in range(num_node)]
        index_payloads = []
        for rec in self._records:
            starts = []
            stops = []
            for id_node in range(num_node):
                raw = rec["node_records"][id_node]
                starts.append(len(node_buffers[id_node]))
                node_buffers[id_node] += raw
                stops.append(len(node_buffers[id_node]))
            index_payloads.append(
                _field_index_text(rec["name"], rec["sparse"], starts, stops)
            )
        for id_node in range(num_node):
            fn = _dist_file_name(path, num_node, id_node)
            with open(fn, "wb") as f:
                f.write(node_buffers[id_node])
        if write_index:
            segments = [
                (str(i), "", text.encode("utf-8"))
                for i, text in enumerate(index_payloads)
            ]
            qar_bytes, infos = _make_qar(segments)
            with open(os.path.join(path, "index.qar"), "wb") as f:
                f.write(qar_bytes)
            idx_bytes = _make_qar_index_from_infos(infos)
            with open(os.path.join(path, "index.qar.idx"), "wb") as f:
                f.write(idx_bytes)

    def close(self):
        if self._closed:
            return
        self._sync_to_disk()
        self._closed = True

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

class ShuffledFieldsReader:
    """
    Reader for a qlat shuffled archive directory.\n
    ``open_fields(path, "r", new_size_node=None)`` returns one; the optional
    ``new_size_node`` is auto-detected from ``geon-info.txt`` when omitted or
    ``Coordinate()``.
    """

    def __init__(self, path, new_size_node=None):
        self.path = os.fspath(path)
        if os.path.basename(self.path) == "geon-info.txt":
            self.path = os.path.dirname(self.path) or "."
        if not os.path.isdir(self.path):
            raise FileNotFoundError(f"field_io: archive directory not found: '{path}'")
        geon_fn = os.path.join(self.path, "geon-info.txt")
        if os.path.isfile(geon_fn):
            values = {}
            with open(geon_fn, "r") as f:
                for line in f:
                    if " = " in line:
                        key, value = line.rstrip("\n").split(" = ", 1)
                        values[key.strip()] = value.strip()
            try:
                num_node = int(values["geon.num_node"])
                size_node = tuple(int(values[f"geon.size_node[{i}]"]) for i in range(4))
            except (KeyError, ValueError):
                raise ValueError(
                    f"field_io: malformed geon-info.txt in '{self.path}'"
                ) from None
            if num_node != _product(size_node):
                raise ValueError("field_io: archive geon-info num_node mismatch")
            self.new_size_node = Coordinate(list(size_node))
        elif new_size_node is None or _coord_tuple(new_size_node) == (0, 0, 0, 0):
            self.new_size_node = Coordinate([1, 1, 1, 1])
        else:
            self.new_size_node = _coord(new_size_node)
        if new_size_node is not None and _coord_tuple(new_size_node) != (0, 0, 0, 0):
            if _coord_tuple(new_size_node) != self.new_size_node.to_tuple():
                raise ValueError(
                    "field_io: archive reader new_size_node does not match "
                    "geon-info.txt"
                )
        self._entries = {}  # name -> list of record dicts per node
        self._order = None
        self._load_all()
        self._closed = False

    @property
    def num_node(self):
        return _volume(self.new_size_node.to_tuple())

    def _load_all(self):
        num_node = self.num_node
        node_records = []
        for id_node in range(num_node):
            fn = _dist_file_name(self.path, num_node, id_node)
            if not os.path.isfile(fn):
                raise FileNotFoundError(f"field_io: missing archive data file '{fn}'")
            with open(fn, "rb") as f:
                raw = f.read()
            records = []
            off = 0
            while off < len(raw):
                rec, new_off = _parse_archive_record(raw, off, fn)
                rec["raw"] = raw[rec["offset_start"] : rec["offset_stop"]]
                records.append(rec)
                off = new_off
            node_records.append(records)
        # Order from index.qar if available, else first-seen order across nodes.
        order = []
        index_qar = os.path.join(self.path, "index.qar")
        if os.path.isfile(index_qar):
            try:
                with open(index_qar, "rb") as f:
                    qar_raw = f.read()
                for seg in _parse_qar(qar_raw):
                    text = seg["payload"].decode("utf-8")
                    name, _sparse, _starts, _stops = _parse_field_index_text(text)
                    if name not in order:
                        order.append(name)
            except Exception:
                order = []
        if not order:
            seen = set()
            for recs in node_records:
                for rec in recs:
                    if rec["name"] not in seen:
                        seen.add(rec["name"])
                        order.append(rec["name"])
        for name in order:
            per_node = []
            for id_node in range(num_node):
                matches = [r for r in node_records[id_node] if r["name"] == name]
                if not matches:
                    raise ValueError(
                        f"field_io: archive field '{name}' missing from node "
                        f"{id_node} file"
                    )
                per_node.append(matches[0])
            self._entries[name] = per_node
        self._order = order

    def list(self):
        return list(self._order)

    def has(self, fn):
        return str(fn) in self._entries

    def __contains__(self, fn):
        return self.has(fn)

    def has_duplicates(self):
        for id_node in range(self.num_node):
            fn = _dist_file_name(self.path, self.num_node, id_node)
            with open(fn, "rb") as f:
                raw = f.read()
            seen = set()
            off = 0
            while off < len(raw):
                rec, off = _parse_archive_record(raw, off, fn)
                if rec["name"] in seen:
                    return True
                seen.add(rec["name"])
        return False

    def is_sparse_field(self, fn):
        if not self.has(fn):
            return False
        return bool(self._entries[str(fn)][0]["sparse"])

    def entry(self, fn):
        if not self.has(fn):
            raise KeyError(f"field_io: archive has no field '{fn}'")
        return self._entries[str(fn)]

    def read_raw(self, fn):
        """Return the stored field as a raw Char Field / SelectedField."""
        if not self.has(fn):
            return None
        sparse = self.is_sparse_field(fn)
        if sparse:
            obj = SelectedField(DataType.Char, fsel=None)
        else:
            obj = Field(DataType.Char)
        obj.load(self, field_name=str(fn), precision=None, endian="auto")
        return obj

    def read(self, fn, obj):
        """Read archive field ``fn`` into ``obj`` and return the byte count."""
        if not isinstance(obj, (Field, SelectedField)):
            raise TypeError("ShuffledFieldsReader.read: expected Field/SelectedField")
        return obj.load(self, field_name=str(fn), precision=None, endian="auto")

    def close(self):
        self._closed = True

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

def open_fields(path, mode="r", new_size_node=None):
    """
    Open a shuffled archive directory.\n
    ``mode`` is ``"r"`` (reader), ``"w"`` (new writer; ``new_size_node`` is
    required) or ``"a"`` (append writer).  ``new_size_node`` may be a
    :class:`Coordinate`, a 4-tuple, or ``None`` for readers/append.
    """
    if mode not in ("r", "w", "a"):
        raise ValueError("open_fields: mode must be 'r', 'w', or 'a'")
    coord = None
    if new_size_node is not None:
        coord = _coord(new_size_node)
    if mode == "r":
        return ShuffledFieldsReader(os.fspath(path), coord)
    if mode == "w":
        if coord is None or coord.to_tuple() == (0, 0, 0, 0):
            raise ValueError("open_fields: new_size_node is required for mode 'w'")
        return ShuffledFieldsWriter(os.fspath(path), coord, is_append=False)
    # append
    if coord is None and os.path.isdir(os.fspath(path)):
        return ShuffledFieldsWriter(os.fspath(path), None, is_append=True)
    if coord is None:
        raise ValueError("open_fields: new_size_node is required for a new archive")
    return ShuffledFieldsWriter(os.fspath(path), coord, is_append=True)

def list_fields(path, new_size_node=None):
    """Return the list of field names in archive ``path``."""
    reader = open_fields(path, "r", new_size_node)
    try:
        return reader.list()
    finally:
        reader.close()

def fields_has_duplicates(path, new_size_node=None):
    """Return whether archive ``path`` contains duplicate field names."""
    reader = open_fields(path, "r", new_size_node)
    try:
        return reader.has_duplicates()
    finally:
        reader.close()

def fields_build_index(path, new_size_node=None):
    """Rebuild ``index.qar``/``index.qar.idx`` for archive ``path``."""
    reader = open_fields(path, "r", new_size_node)
    try:
        records = []
        for name in reader.list():
            per_node = reader.entry(name)
            records.append(
                {
                    "name": name,
                    "sparse": per_node[0]["sparse"],
                    "node_records": [r["raw"] for r in per_node],
                }
            )
        writer = ShuffledFieldsWriter(path, reader.new_size_node, is_append=True)
        writer._records = records
        writer._names = {r["name"] for r in records}
        writer._sync_to_disk()
        return reader.list()
    finally:
        reader.close()

def load_fields(path, new_size_node=None):
    """Open archive ``path`` for reading (alias of ``open_fields(path, "r")``)."""
    return open_fields(path, "r", new_size_node)

def save_fields(path, new_size_node=None):
    """Open archive ``path`` for writing (alias of ``open_fields(path, "w")``)."""
    return open_fields(path, "w", new_size_node)

# ---------------------------------------------------------------------------
# Archive Field / SelectedField save/load
# ---------------------------------------------------------------------------

def _archive_save_field(field, writer, name, precision, endian, skip_if_exists):
    if skip_if_exists and writer.has(name):
        return 0
    if not field.initialized:
        raise ValueError("Field.save: field is not initialized")
    stored_big = _stored_big_for(endian, is_archive=True)
    blocks, _stored_mult, _stored_sizeof, _word_size, _converted = _stored_blocks(
        field._arr, field._dtype, precision, stored_big
    )
    total_site = _coord_tuple(field.total_site)
    new_size_node = writer.new_size_node
    node_blocks, _node_site = _split_blocks_by_new_node(
        blocks, total_site, new_size_node.to_tuple()
    )
    num_node = _volume(new_size_node.to_tuple())
    node_records = []
    data_lens = []
    for id_node in range(num_node):
        data = node_blocks[id_node].tobytes()
        raw = _archive_record_bytes(
            name,
            total_site,
            new_size_node.to_tuple(),
            data,
            sparse=False,
        )
        node_records.append(raw)
        data_lens.append(len(data))
    writer._add_record(name, False, total_site, node_records, data_lens)
    return sum(data_lens)

def _archive_load_field(field, reader, name, precision, endian):
    if not reader.has(name):
        raise ValueError(f"Field.load: archive has no field named '{name}'")
    records = reader.entry(name)
    sparse = bool(records[0]["sparse"])
    if sparse:
        raise ValueError(
            f"Field.load: archive field '{name}' is sparse (SelectedField); "
            "use a SelectedField receiver"
        )
    total_site = records[0]["total_site"]
    new_size_node = reader.new_size_node.to_tuple()
    num_node = reader.num_node
    if len(records) != num_node:
        raise ValueError("Field.load: archive node record count mismatch")
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError("Field.load: invalid archive total_site/new_size_node")
    node_local_volume = _product(node_site)
    block_bytes = None
    for rec in records:
        if rec["total_site"] != total_site:
            raise ValueError("Field.load: inconsistent archive total_site across nodes")
        if rec["num_procs"] != new_size_node:
            raise ValueError(
                "Field.load: archive record size_node does not match archive geon-info"
            )
        if len(rec["data"]) % node_local_volume != 0:
            raise ValueError(
                "Field.load: archive node data size is not divisible by local volume"
            )
        bb = len(rec["data"]) // node_local_volume
        if block_bytes is None:
            block_bytes = bb
        elif bb != block_bytes:
            raise ValueError("Field.load: inconsistent archive node block sizes")
    if block_bytes is None:
        block_bytes = 0
    node_blocks = []
    for rec in records:
        data = rec["data"]
        node_blocks.append(
            np.frombuffer(data, dtype=np.uint8).reshape(node_local_volume, block_bytes)
        )
    blocks = _join_blocks_from_new_node(node_blocks, total_site, new_size_node)
    stored_big = _stored_big_for(endian, is_archive=True)
    arr, out_mult = _decode_blocks(
        blocks,
        field._dtype,
        precision,
        stored_big,
        stored_mult=None,
        stored_sizeof=None,
        require_sizeof_match=False,
    )
    if field.initialized and field._multiplicity > 0:
        if out_mult != field._multiplicity:
            raise ValueError(
                "Field.load: archive multiplicity does not match receiver multiplicity"
            )
    field._apply_loaded(total_site, out_mult, arr)
    return sum(len(rec["data"]) for rec in records)

def _make_selected_bitset(local_volume, local_indices):
    nbytes = 1 + (int(local_volume) - 1) // 8
    bs = bytearray(nbytes)
    for li in local_indices:
        li = int(li)
        bs[li // 8] |= 1 << (li % 8)
    return bytes(bs)

def _bitset_indices(bitset_bytes, local_volume):
    out = []
    lv = int(local_volume)
    for i in range(lv):
        if bitset_bytes[i // 8] & (1 << (i % 8)):
            out.append(i)
    return out

def _archive_save_selected(sf, writer, name, precision, endian, skip_if_exists):
    if skip_if_exists and writer.has(name):
        return 0
    if sf._fsel is None or not sf._fsel.initialized:
        raise ValueError("SelectedField.save: selection is not initialized")
    n_selected = sf._fsel.n_elems
    if sf._arr.shape[0] != n_selected:
        raise ValueError("SelectedField.save: data and selection size mismatch")
    stored_big = _stored_big_for(endian, is_archive=True)
    point_blocks, _stored_mult, _stored_sizeof, _word_size, _converted = _stored_blocks(
        sf._arr, sf._dtype, precision, stored_big
    )
    total_site = _coord_tuple(sf.total_site)
    new_size_node = writer.new_size_node.to_tuple()
    num_node = _volume(new_size_node)
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError("SelectedField.save: invalid new_size_node")
    node_local_volume = _product(node_site)
    node_selected = [[] for _ in range(num_node)]
    indices = sf._fsel.indices
    for row in range(n_selected):
        full_index = int(indices[row])
        xg = _coordinate_from_index(full_index, total_site)
        coor_node = tuple(xg[mu] // node_site[mu] for mu in range(4))
        id_node = _index_from_coordinate(coor_node, new_size_node)
        local_coord = tuple(xg[mu] - coor_node[mu] * node_site[mu] for mu in range(4))
        local_index = _index_from_coordinate(local_coord, node_site)
        node_selected[id_node].append((local_index, row))
    node_records = []
    data_lens = []
    for id_node in range(num_node):
        selected = sorted(node_selected[id_node])
        bitset = _make_selected_bitset(node_local_volume, [li for li, _ in selected])
        chunks = [bitset]
        for _, row in selected:
            chunks.append(point_blocks[row].tobytes())
        data = b"".join(chunks)
        raw = _archive_record_bytes(name, total_site, new_size_node, data, sparse=True)
        node_records.append(raw)
        data_lens.append(len(data))
    writer._add_record(name, True, total_site, node_records, data_lens)
    return sum(data_lens)

def _archive_load_selected(sf, reader, name, precision, endian):
    if not reader.has(name):
        raise ValueError(f"SelectedField.load: archive has no field named '{name}'")
    records = reader.entry(name)
    if not records[0]["sparse"]:
        raise ValueError(
            f"SelectedField.load: archive field '{name}' is dense; use a Field receiver"
        )
    total_site = records[0]["total_site"]
    new_size_node = reader.new_size_node.to_tuple()
    num_node = reader.num_node
    if len(records) != num_node:
        raise ValueError("SelectedField.load: archive node record count mismatch")
    for mu in range(4):
        if new_size_node[mu] <= 0 or total_site[mu] % new_size_node[mu] != 0:
            raise ValueError("SelectedField.load: invalid archive geometry")
    node_site = tuple(total_site[mu] // new_size_node[mu] for mu in range(4))
    node_local_volume = _product(node_site)
    nbytes = 1 + (node_local_volume - 1) // 8
    all_points = []  # (full_index, block bytes)
    per_point_bytes = None
    for id_node, rec in enumerate(records):
        if rec["total_site"] != total_site:
            raise ValueError("SelectedField.load: inconsistent total_site across nodes")
        if rec["num_procs"] != new_size_node:
            raise ValueError(
                "SelectedField.load: archive record size_node does not match geon-info"
            )
        data = rec["data"]
        if len(data) < nbytes:
            raise ValueError("SelectedField.load: truncated sparse record bitset")
        bitset = data[:nbytes]
        local_indices = _bitset_indices(bitset, node_local_volume)
        nsel = len(local_indices)
        rem = data[nbytes:]
        if nsel == 0:
            if rem:
                raise ValueError(
                    "SelectedField.load: nonzero data for empty node selection"
                )
            continue
        if len(rem) % nsel != 0:
            raise ValueError(
                "SelectedField.load: compressed data size is not divisible by "
                "selected count"
            )
        block_bytes = len(rem) // nsel
        if per_point_bytes is None:
            per_point_bytes = block_bytes
        elif block_bytes != per_point_bytes:
            raise ValueError(
                "SelectedField.load: inconsistent per-point data size across nodes"
            )
        for j, local_index in enumerate(local_indices):
            full_index, _ = _site_full_index_from_node_local(
                id_node, local_index, total_site, new_size_node
            )
            block = np.frombuffer(
                rem[j * block_bytes : (j + 1) * block_bytes], dtype=np.uint8
            )
            all_points.append((full_index, block))
    all_points.sort(key=lambda x: x[0])
    recovered_indices = np.asarray([x[0] for x in all_points], dtype=np.int64)
    # Build recovered selection.
    full_geo = Geometry(Coordinate(list(total_site)))
    recovered_rank = np.full(full_geo.local_volume, -1, dtype=np.int64)
    for idx in recovered_indices:
        recovered_rank[int(idx)] = 0
    recovered_fsel = FieldSelection()
    recovered_fsel._geo = full_geo
    recovered_fsel._rank = recovered_rank
    recovered_fsel.update()
    if sf._fsel is not None and sf._fsel.initialized:
        expected = sf._fsel
        if not is_matching_fsel(recovered_fsel, expected):
            raise ValueError(
                "SelectedField.load: receiver selection does not match the "
                "archive sparse record"
            )
        if expected.total_site.to_tuple() != tuple(total_site):
            raise ValueError(
                "SelectedField.load: receiver selection total_site mismatch"
            )
        out_fsel = expected
    else:
        out_fsel = recovered_fsel
    n_selected = len(all_points)
    if n_selected == 0:
        block_bytes = per_point_bytes if per_point_bytes is not None else 0
    else:
        block_bytes = per_point_bytes
    if n_selected == 0:
        # No payload bytes: keep receiver multiplicity when available.
        out_mult = max(0, sf._multiplicity)
        arr = np.zeros(
            (0, out_mult) + sf._dtype.element_shape, dtype=sf._dtype.to_numpy()
        )
    else:
        blocks = np.stack([x[1] for x in all_points], axis=0)
        stored_big = _stored_big_for(endian, is_archive=True)
        arr, out_mult = _decode_blocks(
            blocks,
            sf._dtype,
            precision,
            stored_big,
            stored_mult=None,
            stored_sizeof=None,
            require_sizeof_match=False,
        )
        if sf._fsel is not None and sf._fsel.initialized and sf._multiplicity > 0:
            if out_mult != sf._multiplicity:
                raise ValueError(
                    "SelectedField.load: archive multiplicity does not match "
                    "receiver multiplicity"
                )
    sf._fsel = out_fsel
    sf._multiplicity = out_mult
    sf._arr = np.ascontiguousarray(arr)
    return sum(len(rec["data"]) for rec in records)

# ---------------------------------------------------------------------------
# SelectedField
# ---------------------------------------------------------------------------

class SelectedField:
    """
    A field sampled on selected local sites (a :class:`FieldSelection`).\n
    The data array has shape ``(n_elems, multiplicity, *element_shape)`` with
    rows in the same order as ``fsel.indices`` (ascending local index).  A
    local file does not store the selection, so loading a local selected-field
    file requires a receiver constructed with ``fsel``; shuffled archives store
    the selection as per-node bitsets and can recover it when ``fsel=None``.
    """

    def __init__(self, dtype, fsel=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedField: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if fsel is not None and not isinstance(fsel, FieldSelection):
            raise TypeError(
                "SelectedField: fsel must be a FieldSelection or None, got "
                f"{type(fsel).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                "SelectedField: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedField: multiplicity must be non-negative")
        self._dtype = get_dtype(dtype)
        self._fsel = fsel
        self._multiplicity = int(multiplicity)
        if fsel is not None and fsel.initialized:
            n = fsel.n_elems
        else:
            n = 0
        self._arr = np.zeros(
            (n, max(self._multiplicity, 0)) + self._dtype.element_shape,
            dtype=self._dtype.to_numpy(),
        )

    @property
    def dtype(self):
        return self._dtype

    @property
    def fsel(self):
        return self._fsel

    @property
    def geo(self):
        if self._fsel is None:
            return None
        return self._fsel.geo

    @property
    def multiplicity(self):
        return self._multiplicity

    @property
    def total_site(self):
        if self._fsel is None:
            return _default_psel_coordinate()
        return self._fsel.total_site

    @property
    def n_elems(self):
        return self._arr.shape[0]

    @property
    def initialized(self):
        return (
            self._fsel is not None and self._fsel.initialized and self._multiplicity > 0
        )

    @property
    def sizeof_m(self):
        return self._dtype.byte_size

    @property
    def n_sites(self):
        return self.n_elems

    @property
    def view_count(self):
        return 0

    def _is_initialized(self):
        return self.initialized

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def zeros_like(self):
        fsel = self._fsel.copy() if self._fsel is not None else None
        return SelectedField(self._dtype, fsel=fsel, multiplicity=self._multiplicity)

    def reinterpret(self, dtype):
        return _reinterpret_impl(self, dtype)

    def astype(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedField.astype: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _astype_impl(self, dtype)

    def assign(self, other):
        return _assign_impl(self, other)

    def sqrt(self):
        return _sqrt_impl(self)

    def __array__(self, dtype=None, copy=None):
        arr = self._arr
        if dtype is not None:
            arr = arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    def __getitem__(self, idx):
        return self._arr[idx]

    def __setitem__(self, idx, val):
        self._arr[idx] = val

    def __len__(self):
        return self._arr.shape[0]

    def copy(self):
        out = SelectedField(
            self._dtype,
            fsel=self._fsel.copy() if self._fsel is not None else None,
            multiplicity=self._multiplicity,
        )
        out._arr = self._arr.copy()
        return out

    def set_zero(self):
        self._arr[...] = 0

    def set_rand(self, rng, upper=1.0, lower=0.0):
        _object_rand_fill(self, rng, upper=float(upper), lower=float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        _object_rand_fill(
            self,
            rng,
            gaussian=True,
            center=float(center),
            sigma=float(sigma),
        )

    def qnorm_field(self):
        return _make_real_selected(self, _qnorm_field_array(self))

    def glb_sum_tslice(self, *, t_dir=3):
        psel = _tslice_points_selection(self.total_site, t_dir=int(t_dir))
        sp = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        np.asarray(sp)[...] = _glb_tslice_values(self, int(t_dir))
        return sp

    def shift(self, shift=None, is_reflect=False):
        return _field_shift_impl(self, shift, bool(is_reflect))

    def __iadd__(self, other):
        if not isinstance(other, SelectedField):
            raise TypeError(
                f"SelectedField.__iadd__: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        if self.fsel is None or other.fsel is None:
            raise ValueError("SelectedField.__iadd__: selection is not initialized")
        arr = np.asarray(self)
        src = np.asarray(other)
        if q_is_same_indices(self.fsel, other.fsel) and arr.shape == src.shape:
            arr[...] = arr + src
        else:
            pos = {int(li): i for i, li in enumerate(self.fsel.indices)}
            for j, li in enumerate(other.fsel.indices):
                if int(li) in pos:
                    arr[pos[int(li)]] = arr[pos[int(li)]] + src[j]
        return self

    def __isub__(self, other):
        if not isinstance(other, SelectedField):
            raise TypeError(
                f"SelectedField.__isub__: expected SelectedField, got "
                f"{type(other).__name__}"
            )
        if self.fsel is None or other.fsel is None:
            raise ValueError("SelectedField.__isub__: selection is not initialized")
        arr = np.asarray(self)
        src = np.asarray(other)
        if q_is_same_indices(self.fsel, other.fsel) and arr.shape == src.shape:
            arr[...] = arr - src
        else:
            pos = {int(li): i for i, li in enumerate(self.fsel.indices)}
            for j, li in enumerate(other.fsel.indices):
                if int(li) in pos:
                    arr[pos[int(li)]] = arr[pos[int(li)]] - src[j]
        return self

    def __imul__(self, factor):
        if isinstance(factor, (int, float)):
            np.asarray(self)[...] = np.asarray(self) * float(factor)
        else:
            raise TypeError(
                f"SelectedField.__imul__: expected int or float, got "
                f"{type(factor).__name__}"
            )
        return self

    def qnorm(self):
        arr = np.asarray(self._arr)
        if np.iscomplexobj(arr):
            return float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        return float(np.sum(arr.astype(np.float64) ** 2))

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        return _object_get_data_sig(self, rng)

    def crc32(self):
        """Return the CRC32 checksum of the selected-field payload."""
        return _object_crc32(self)

    def save(
        self,
        target,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
        skip_if_exists=False,
    ):
        """Save to a local selected-field file or a shuffled archive."""
        _validate_precision(precision)
        _validate_endian(endian)
        if isinstance(target, ShuffledFieldsWriter):
            if new_size_node is not None:
                raise ValueError(
                    "SelectedField.save: new_size_node is not allowed for "
                    "archive targets"
                )
            if field_name is None:
                raise ValueError(
                    "SelectedField.save: field_name is required for archives"
                )
            return _archive_save_selected(
                self,
                target,
                str(field_name),
                precision,
                endian,
                bool(skip_if_exists),
            )
        if isinstance(target, (str, os.PathLike)):
            if field_name is not None:
                raise ValueError(
                    "SelectedField.save: field_name is only valid for archives"
                )
            if skip_if_exists:
                raise ValueError(
                    "SelectedField.save: skip_if_exists is only valid for "
                    "archive targets"
                )
            path = os.fspath(target)
            if new_size_node is not None:
                nsn = _coord_tuple(new_size_node)
                if nsn[:3] != (1, 1, 1):
                    raise ValueError(
                        "SelectedField.save: new_size_node must have shape "
                        "(1, 1, 1, N) for a local selected-field file"
                    )
                total_site = _coord_tuple(self.total_site)
                if nsn[3] <= 0 or total_site[3] % nsn[3] != 0:
                    raise ValueError(
                        "SelectedField.save: new_size_node[3] must divide total_site[3]"
                    )
            return _local_save_selected(self, path, precision, endian)
        raise TypeError(
            "SelectedField.save: target must be a path or a "
            f"ShuffledFieldsWriter, got {type(target).__name__}"
        )

    def load(
        self,
        source,
        field_name=None,
        *,
        precision=None,
        endian="auto",
        new_size_node=None,
    ):
        """Load from a local selected-field file or a shuffled archive."""
        _validate_precision(precision)
        _validate_endian(endian)
        if isinstance(source, ShuffledFieldsReader):
            if new_size_node is not None:
                raise ValueError(
                    "SelectedField.load: new_size_node is not allowed for "
                    "archive sources"
                )
            if field_name is None:
                raise ValueError(
                    "SelectedField.load: field_name is required for archives"
                )
            return _archive_load_selected(
                self, source, str(field_name), precision, endian
            )
        if isinstance(source, (str, os.PathLike)):
            if field_name is not None:
                raise ValueError(
                    "SelectedField.load: field_name is only valid for archives"
                )
            path = os.fspath(source)
            if new_size_node is not None:
                nsn = _coord_tuple(new_size_node)
                if nsn[:3] != (1, 1, 1):
                    raise ValueError(
                        "SelectedField.load: new_size_node must have shape "
                        "(1, 1, 1, N) for a local selected-field file"
                    )
            if os.path.isdir(path):
                raise ValueError(
                    "SelectedField.load: local selected-field source must be "
                    "a file path"
                )
            return _local_load_selected(self, path, precision, endian)
        raise TypeError(
            "SelectedField.load: source must be a path or a "
            f"ShuffledFieldsReader, got {type(source).__name__}"
        )

    def __repr__(self):
        return (
            f"SelectedField(dtype={self._dtype.to_str()},"
            f" n_elems={self.n_elems}, multiplicity={self._multiplicity})"
        )

def _local_save_selected(sf, path, precision, endian):
    if sf._fsel is None or not sf._fsel.initialized:
        raise ValueError("SelectedField.save: selection is not initialized")
    if not sf.initialized:
        raise ValueError("SelectedField.save: field is not initialized")
    n_selected = sf._fsel.n_elems
    if sf._arr.shape[0] != n_selected:
        raise ValueError("SelectedField.save: data and selection size mismatch")
    if path.endswith("/") or os.path.isdir(path):
        raise ValueError("SelectedField.save: local target must be a file path")
    stored_big = _stored_big_for(endian, is_archive=False)
    blocks, stored_mult, stored_sizeof, _word_size, _converted = _stored_blocks(
        sf._arr, sf._dtype, precision, stored_big
    )
    payload = blocks.tobytes()
    crc = zlib.crc32(payload) & 0xFFFFFFFF
    header = _make_selected_field_header(sf.total_site, stored_mult, stored_sizeof, crc)
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    partial = path + ".partial"
    with open(partial, "wb") as f:
        f.write(header)
        f.write(payload)
    os.replace(partial, path)
    return len(payload)

def _local_load_selected(sf, path, precision, endian):
    if sf._fsel is None or not sf._fsel.initialized:
        raise ValueError(
            "SelectedField.load: a receiver selection (fsel) is required for "
            "a local selected-field file"
        )
    if not os.path.isfile(path):
        raise FileNotFoundError(f"SelectedField.load: file does not exist: '{path}'")
    with open(path, "rb") as f:
        raw = f.read()
    total_site, stored_mult, stored_sizeof, crc, offset = _parse_selected_field_header(
        raw, path
    )
    if tuple(total_site) != sf._fsel.total_site.to_tuple():
        raise ValueError(
            "SelectedField.load: file total_site does not match receiver selection"
        )
    payload = raw[offset:]
    calc_crc = zlib.crc32(payload) & 0xFFFFFFFF
    if calc_crc != crc:
        raise ValueError(
            f"SelectedField.load: '{path}': selected_field_crc32 mismatch "
            f"(header {crc:08X}, data {calc_crc:08X})"
        )
    n_selected = sf._fsel.n_elems
    block_bytes = stored_mult * stored_sizeof
    if len(payload) != n_selected * block_bytes:
        raise ValueError(
            f"SelectedField.load: '{path}': payload size {len(payload)} "
            f"does not match header ({n_selected} selected * {block_bytes})"
        )
    blocks = np.frombuffer(payload, dtype=np.uint8).reshape(n_selected, block_bytes)
    stored_big = _stored_big_for(endian, is_archive=False)
    arr, out_mult = _decode_blocks(
        blocks,
        sf._dtype,
        precision,
        stored_big,
        stored_mult=stored_mult,
        stored_sizeof=stored_sizeof,
        require_sizeof_match=True,
    )
    if sf._multiplicity > 0 and out_mult != sf._multiplicity:
        raise ValueError(
            "SelectedField.load: multiplicity does not match receiver multiplicity"
        )
    sf._multiplicity = out_mult
    sf._arr = np.ascontiguousarray(arr)
    return len(payload)

# ---------------------------------------------------------------------------
# SelectedPoints
# ---------------------------------------------------------------------------

def _sp_lat_mapping(dtype, multiplicity):
    """
    Return ``(lat_dtype, m_dim, v_dim)`` for a selected-points element type.\n
    This is a single runtime-DataType mapping, not a per-type branch table:
    every scalar LatData kind stores its value directly (m=multiplicity, v=1);
    every matrix/vector field type flattens its element into the trailing
    ``v`` dimension with ``m = multiplicity`` and
    ``v = sizeof(element) / itemsize(base LatData dtype)``.  The base dtype is
    the scalar leaf for the field element: ComplexD/ComplexF for the complex
    types, RealD/RealF for the real types, Long/Int/Char for the integer
    scalars, and Int/RealD for Coordinate/CoordinateD (so each coordinate
    component is one base word: v=4).
    """
    if dtype.is_lat_data_scalar:
        lat_dtype = dtype
    elif dtype.is_complex:
        leaf = np.dtype(dtype.to_numpy())
        lat_dtype = (
            DataType.ComplexF if leaf == np.dtype("complex64") else DataType.ComplexD
        )
    else:
        lat_dtype = DataType.from_numpy(dtype.to_numpy())
    base_itemsize = int(lat_dtype.to_itemsize())
    v_dim = int(dtype.byte_size) // base_itemsize
    return lat_dtype, multiplicity, v_dim

class SelectedPoints:
    """
    A field sampled at the points of a :class:`PointsSelection`.\n
    Its own format (``save`` / ``load`` / ``to_bytes`` / ``from_bytes``) is
    the LatData scalar format used by qlat's ``SelectedPoints``: the logical
    dimensions are ``idx[number of points]``, ``m[multiplicity]`` and
    ``v[element size]``; every field element type maps generically with
    ``m = multiplicity`` and ``v = sizeof(element) / itemsize(base)``.
    Matrix/vector types map to ComplexD (or ComplexF for the appended
    single-precision variants), the real adjoint types map to RealD/RealF
    (v=64), and Coordinate/CoordinateD map to Int/RealD with m=multiplicity,
    v=4.  All twenty-three field types are representable (Char via the
    additive LatData Char element kind).
    """

    def __init__(self, dtype, psel=None, multiplicity=0):
        if not isinstance(dtype, DataType):
            raise TypeError(
                f"SelectedPoints: dtype must be a DataType, got {type(dtype).__name__}"
            )
        if psel is not None and not isinstance(psel, PointsSelection):
            raise TypeError(
                "SelectedPoints: psel must be a PointsSelection or None, got "
                f"{type(psel).__name__}"
            )
        if not isinstance(multiplicity, int):
            raise TypeError(
                "SelectedPoints: multiplicity must be an int, got "
                f"{type(multiplicity).__name__}"
            )
        if multiplicity < 0:
            raise ValueError("SelectedPoints: multiplicity must be non-negative")
        self._dtype = get_dtype(dtype)
        self._psel = psel
        self._multiplicity = int(multiplicity)
        self._points_dist_type = psel.points_dist_type if psel is not None else "Local"
        n_points = psel.size() if psel is not None else 0
        self._arr = np.zeros(
            (n_points, max(self._multiplicity, 0)) + self._dtype.element_shape,
            dtype=self._dtype.to_numpy(),
        )

    @property
    def dtype(self):
        return self._dtype

    @property
    def psel(self):
        if self._psel is not None:
            return self._psel
        return PointsSelection()

    def _is_initialized(self):
        return (
            self._multiplicity > 0 and self._psel is not None and self._psel.size() > 0
        )

    @property
    def multiplicity(self):
        return self._multiplicity

    @property
    def geo(self):
        if self._psel is None:
            return None
        return self._psel.geo

    @property
    def total_site(self):
        if self._psel is None:
            return _default_psel_coordinate()
        return self._psel.total_site

    @property
    def n_points(self):
        return self._arr.shape[0]

    @property
    def n_sites(self):
        return self.n_points

    @property
    def view_count(self):
        return 0

    @property
    def sizeof_m(self):
        return self._dtype.byte_size

    @property
    def points_dist_type(self):
        return getattr(self, "_points_dist_type", "Local")

    @points_dist_type.setter
    def points_dist_type(self, value):
        if not isinstance(value, str):
            raise TypeError("SelectedPoints: points_dist_type must be a str")
        self._points_dist_type = value

    def __copy__(self):
        return self.copy()

    def __deepcopy__(self, memo):
        return self.copy()

    def zeros_like(self):
        psel = self._psel.copy() if self._psel is not None else None
        out = SelectedPoints(self._dtype, psel=psel, multiplicity=self._multiplicity)
        out._points_dist_type = self.points_dist_type
        return out

    def reinterpret(self, dtype):
        return _reinterpret_impl(self, dtype)

    def astype(self, dtype):
        if not isinstance(dtype, DataType):
            raise TypeError(
                "SelectedPoints.astype: dtype must be a DataType, got "
                f"{type(dtype).__name__}"
            )
        return _astype_impl(self, dtype)

    def assign(self, other):
        return _assign_impl(self, other)

    def sqrt(self):
        return _sqrt_impl(self)

    def __array__(self, dtype=None, copy=None):
        arr = self._arr
        if dtype is not None:
            arr = arr.astype(dtype, copy=False)
        if copy:
            return np.array(arr, copy=True)
        return arr

    def __getitem__(self, idx):
        return self._arr[idx]

    def __setitem__(self, idx, val):
        self._arr[idx] = val

    def __len__(self):
        return self._arr.shape[0]

    def copy(self):
        out = SelectedPoints(
            self._dtype,
            psel=self._psel.copy() if self._psel is not None else None,
            multiplicity=self._multiplicity,
        )
        out._arr = self._arr.copy()
        return out

    def set_zero(self):
        self._arr[...] = 0

    def qnorm(self):
        arr = np.asarray(self._arr)
        if np.iscomplexobj(arr):
            return float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        return float(np.sum(arr.astype(np.float64) ** 2))

    def set_rand(self, rng, upper=1.0, lower=0.0):
        _object_rand_fill(self, rng, upper=float(upper), lower=float(lower))

    def set_rand_g(self, rng, center=0.0, sigma=1.0):
        _object_rand_fill(
            self,
            rng,
            gaussian=True,
            center=float(center),
            sigma=float(sigma),
        )

    def qnorm_field(self):
        return _make_real_selected(self, _qnorm_field_array(self))

    def __iadd__(self, other):
        if not isinstance(other, SelectedPoints):
            raise TypeError(
                f"SelectedPoints.__iadd__: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        if self.psel is None or other.psel is None:
            raise ValueError(
                "SelectedPoints.__iadd__: point selection is not initialized"
            )
        arr = np.asarray(self)
        src = np.asarray(other)
        if self.psel == other.psel and arr.shape == src.shape:
            arr[...] = arr + src
        else:
            pos = {tuple(int(x) for x in p): i for i, p in enumerate(self.psel.points)}
            for j in range(other.n_points):
                key = tuple(int(x) for x in other.psel[j])
                if key in pos:
                    arr[pos[key]] = arr[pos[key]] + src[j]
        return self

    def __isub__(self, other):
        if not isinstance(other, SelectedPoints):
            raise TypeError(
                f"SelectedPoints.__isub__: expected SelectedPoints, got "
                f"{type(other).__name__}"
            )
        if self.psel is None or other.psel is None:
            raise ValueError(
                "SelectedPoints.__isub__: point selection is not initialized"
            )
        arr = np.asarray(self)
        src = np.asarray(other)
        if self.psel == other.psel and arr.shape == src.shape:
            arr[...] = arr - src
        else:
            pos = {tuple(int(x) for x in p): i for i, p in enumerate(self.psel.points)}
            for j in range(other.n_points):
                key = tuple(int(x) for x in other.psel[j])
                if key in pos:
                    arr[pos[key]] = arr[pos[key]] - src[j]
        return self

    def __imul__(self, factor):
        arr = np.asarray(self)
        if isinstance(factor, (int, float)):
            arr[...] = arr * float(factor)
        elif isinstance(factor, complex):
            if self._dtype.is_complex:
                arr[...] = arr * complex(factor)
            elif factor.imag == 0.0:
                arr[...] = arr * float(factor.real)
            else:
                raise ValueError(
                    f"SelectedPoints.__imul__: cannot multiply "
                    f"{self._dtype.to_str()} by complex factor {factor}"
                )
        else:
            raise TypeError(
                "SelectedPoints.__imul__: expected int, float, or complex, got "
                f"{type(factor).__name__}"
            )
        return self

    def get_data_sig(self, rng):
        """Return a global random-projection signature of the field data."""
        return _object_get_data_sig(self, rng)

    def crc32(self):
        """Return the CRC32 checksum of the selected-points payload."""
        return _object_crc32(self)

    def to_lat_data(self):
        """Return the LatData representation (dims ``idx``, ``m``, ``v``)."""
        lat_dtype, m_dim, v_dim = _sp_lat_mapping(self._dtype, self._multiplicity)
        n_points = self._psel.size() if self._psel is not None else self._arr.shape[0]
        if n_points != self._arr.shape[0]:
            raise ValueError(
                "SelectedPoints.to_lat_data: point count does not match data"
            )
        arr = np.asarray(self._arr)
        if arr.shape[1] != self._multiplicity:
            raise ValueError("SelectedPoints.to_lat_data: data multiplicity mismatch")
        flat = np.ascontiguousarray(arr).reshape(n_points, m_dim, v_dim)
        flat = flat.astype(lat_dtype.to_numpy(), copy=False)
        ld = LatData(dtype=lat_dtype)
        ld._set_dims_array(
            [
                LatDim("idx", n_points, []),
                LatDim("m", m_dim, []),
                LatDim("v", v_dim, []),
            ],
            flat,
        )
        return ld

    def from_lat_data(self, ld):
        """Set the selected values from a LatData object and return ``self``."""
        if not isinstance(ld, LatData):
            raise TypeError("SelectedPoints.from_lat_data: expected LatData")
        info = ld.info()
        if len(info) != 3 or [x[0] for x in info] != ["idx", "m", "v"]:
            raise ValueError("SelectedPoints.from_lat_data: expected dims idx, m, v")
        n_points = info[0][1]
        m_dim = info[1][1]
        v_dim = info[2][1]
        expected_lat_dtype, m_unit, v_unit = _sp_lat_mapping(self._dtype, 1)
        if ld.dtype != expected_lat_dtype:
            raise ValueError(
                f"SelectedPoints.from_lat_data: LatData dtype {ld.dtype} does "
                f"not match selected-point dtype {self._dtype} (expected "
                f"{expected_lat_dtype})"
            )
        if v_dim != v_unit:
            raise ValueError(
                "SelectedPoints.from_lat_data: unexpected v dimension "
                f"(expected {v_unit})"
            )
        if self._multiplicity > 0:
            mult = self._multiplicity
            exp_m = m_unit * mult
            if m_dim != exp_m:
                raise ValueError(
                    "SelectedPoints.from_lat_data: LatData dims do not match "
                    f"expected m={exp_m}, v={v_unit}"
                )
        else:
            if m_unit <= 0 or m_dim % m_unit != 0:
                raise ValueError(
                    f"SelectedPoints.from_lat_data: m must be multiplicity * {m_unit}"
                )
            mult = m_dim // m_unit
            if mult <= 0:
                raise ValueError(
                    "SelectedPoints.from_lat_data: cannot infer multiplicity"
                )
        if self._psel is not None and self._psel.size() != n_points:
            raise ValueError(
                "SelectedPoints.from_lat_data: point count does not match selection"
            )
        arr = np.asarray(ld).reshape((n_points, mult) + self._dtype.element_shape)
        self._multiplicity = int(mult)
        self._arr = np.ascontiguousarray(arr.astype(self._dtype.to_numpy(), copy=False))
        return self

    def to_bytes(self, is_sync_node=True):
        """Return the complete LatData file bytes of the selected points."""
        return self.to_lat_data().save_str()

    def from_bytes(self, content, is_sync_node=True):
        """Load LatData bytes (of any scalar element kind) into ``self``."""
        if not isinstance(content, (bytes, bytearray, memoryview)):
            raise TypeError("SelectedPoints.from_bytes: content must be bytes")
        try:
            ld = _parse_lat_bytes(bytes(content), dtype=None)
        except ValueError:
            # SelectedPoints of a float/double scalar kind may need the target
            # kind to interpret the generic glimpse header; infer from the
            # selected dtype mapping.
            lat_dtype = _sp_lat_mapping(self._dtype, 1)[0]
            ld = _parse_lat_bytes(bytes(content), dtype=lat_dtype)
        return self.from_lat_data(ld)

    def save(self, path, is_sync_node=True):
        """Write the LatData selected-points file to ``path``."""
        content = self.to_bytes()
        with open(path, "wb") as f:
            f.write(content)
        return len(content)

    def load(self, path, is_sync_node=True):
        """Load the LatData selected-points file from ``path``."""
        with open(path, "rb") as f:
            content = f.read()
        self.from_bytes(content)
        return len(content)

    def __repr__(self):
        return (
            f"SelectedPoints(dtype={self._dtype.to_str()},"
            f" n_points={self.n_points}, multiplicity={self._multiplicity})"
        )

# ---------------------------------------------------------------------------
# SciDAC / LIME framing and Grid / CPS propagator formats
# ---------------------------------------------------------------------------

_LIME_MAGIC = 0x456789AB

def _lime_record_bytes(mb, me, record_type, payload):
    """Return one LIME record (144-byte header + payload padded to 8 bytes)."""
    flags = 0
    if mb:
        flags |= 0x80
    if me:
        flags |= 0x40
    type_b = str(record_type).encode("ascii")
    if len(type_b) > 127:
        raise ValueError("field_io: LIME record type is too long")
    header = struct.pack(
        ">IHBBQ",
        _LIME_MAGIC,
        1,
        flags,
        0,
        len(payload),
    ) + type_b.ljust(128, b"\x00")
    pad = (-len(payload)) % 8
    return header + payload + b"\x00" * pad

def _parse_lime_records(raw, path="<lime>"):
    """Parse a LIME file into ``[{mb, me, type, payload, offset}, ...]``."""
    records = []
    off = 0
    while off < len(raw):
        if off + 144 > len(raw):
            raise ValueError(f"field_io: truncated LIME header in '{path}'")
        magic, version, flags, _reserved, data_len = struct.unpack_from(
            ">IHBBQ", raw, off
        )
        if magic != _LIME_MAGIC:
            raise ValueError(f"field_io: bad LIME magic in '{path}'")
        if version != 1:
            raise ValueError(f"field_io: unsupported LIME version {version}")
        record_type = raw[off + 16 : off + 144].split(b"\x00", 1)[0].decode("ascii")
        start = off + 144
        end = start + data_len
        if end > len(raw):
            raise ValueError(f"field_io: truncated LIME payload in '{path}'")
        payload = raw[start:end]
        records.append(
            {
                "mb": bool(flags & 0x80),
                "me": bool(flags & 0x40),
                "flags": flags,
                "type": record_type,
                "payload": payload,
                "offset": off,
            }
        )
        off = end + ((-data_len) % 8)
    return records

def _find_lime_record(records, rtype):
    for rec in records:
        if rec["type"] == rtype:
            return rec
    raise ValueError(f"field_io: missing LIME record type '{rtype}'")

def _grid_meta_from_xml(xml_text):
    """Parse Grid FieldMetaData XML into a plain metadata dictionary."""
    import xml.etree.ElementTree as ET
    #
    root = ET.fromstring(xml_text.rstrip("\x00"))
    if root.tag != "FieldMetaData":
        raise ValueError("field_io: Grid file metadata is not FieldMetaData")
    meta = {}
    for child in root:
        if child.tag in ("dimension", "boundary"):
            meta[child.tag] = [elem.text or "" for elem in child]
        else:
            meta[child.tag] = child.text if child.text is not None else ""
    return meta

def _grid_meta_xml(meta):
    """Render the Grid FieldMetaData XML string (with trailing newline)."""
    dims = list(meta["dimension"])
    boundary = list(meta["boundary"])
    lines = ['<?xml version="1.0"?>', "<FieldMetaData>"]
    lines.append(f"  <nd>{int(meta.get('nd', len(dims)))}</nd>")
    lines.append("  <dimension>")
    for d in dims:
        lines.append(f"    <elem>{d}</elem>")
    lines.append("  </dimension>")
    lines.append("  <boundary>")
    for b in boundary:
        lines.append(f"    <elem>{b}</elem>")
    lines.append("  </boundary>")
    ordered_keys = [
        "data_start",
        "hdr_version",
        "storage_format",
        "link_trace",
        "plaquette",
        "checksum",
        "scidac_checksuma",
        "scidac_checksumb",
        "sequence_number",
        "data_type",
        "ensemble_id",
        "ensemble_label",
        "ildg_lfn",
        "creator",
        "creator_hardware",
        "creation_date",
        "archive_date",
        "floating_point",
    ]
    for key in ordered_keys:
        value = meta.get(key, "")
        lines.append(f"  <{key}>{value}</{key}>")
    lines.append("</FieldMetaData>")
    return "\n".join(lines) + "\n"

def _grid_fresh_meta(total_site, precision):
    import getpass
    import platform
    import time
    #
    un = platform.uname()
    now = time.strftime("%c %Z", time.localtime())
    return {
        "nd": 4,
        "dimension": [str(x) for x in total_site],
        "boundary": ["PERIODIC"] * 4,
        "data_start": "0",
        "hdr_version": "",
        "storage_format": "",
        "link_trace": "0",
        "plaquette": "0",
        "checksum": "0",
        "scidac_checksuma": "0",
        "scidac_checksumb": "0",
        "sequence_number": "0",
        "data_type": "",
        "ensemble_id": "",
        "ensemble_label": "",
        "ildg_lfn": "",
        "creator": getpass.getuser(),
        "creator_hardware": (f"{un.nodename}-{un.machine}-{un.system}-{un.release}"),
        "creation_date": now,
        "archive_date": now,
        "floating_point": ("IEEE32BIG" if precision == "float" else "IEEE64BIG"),
    }

def _grid_scidac_record_xml(date, precision):
    word = "F" if precision == "float" else "D"
    typesize = 1152 if precision == "float" else 2304
    return (
        '<?xml version="1.0"?>\n'
        "<scidacRecord>\n"
        "  <version>1</version>\n"
        f"  <date>{date}</date>\n"
        "  <recordtype>0</recordtype>\n"
        f"  <datatype>GRID_{word}_SpinMatrix4_ColourMatrix3</datatype>\n"
        f"  <precision>{word}</precision>\n"
        "  <colors>3</colors>\n"
        "  <spins>4</spins>\n"
        f"  <typesize>{typesize}</typesize>\n"
        "  <datacount>1</datacount>\n"
        "</scidacRecord>\n"
    )

def _grid_empty_user_record_xml():
    return (
        '<?xml version="1.0"?>\n'
        "<emptyUserRecord>\n"
        "  <dummy>0</dummy>\n"
        "</emptyUserRecord>\n"
    )

def _grid_norm_xml(norm2):
    return (
        '<?xml version="1.0"?>\n'
        "<FieldNormMetaData>\n"
        f"  <norm2>{format(float(norm2), '.6g')}</norm2>\n"
        "</FieldNormMetaData>\n"
    )

def _grid_checksum_xml(suma, sumb):
    return (
        '<?xml version="1.0"?>\n'
        "<scidacChecksum>\n"
        "  <version>1</version>\n"
        f"  <suma>{int(suma):x}</suma>\n"
        f"  <sumb>{int(sumb):x}</sumb>\n"
        "</scidacChecksum>\n"
    )

def _grid_checksum(data_big_endian, n_sites, site_bytes):
    """Grid SciDAC site CRC XOR checksum of a big-endian payload."""
    suma = 0
    sumb = 0
    for i in range(n_sites):
        site = data_big_endian[i * site_bytes : (i + 1) * site_bytes]
        crc = zlib.crc32(site) & 0xFFFFFFFF
        for which in (0, 1):
            rot = (i % 29) if which == 0 else (i % 31)
            if rot == 0:
                val = crc
            else:
                val = ((crc << rot) | (crc >> (32 - rot))) & 0xFFFFFFFF
            if which == 0:
                suma ^= val
            else:
                sumb ^= val
    return suma, sumb

def _grid_wm_to_msc(arr, precision):
    """Convert qlat WilsonMatrix layout to Grid mspincolor order and bytes."""
    arr = np.asarray(arr)
    if arr.shape[1] != 1:
        raise ValueError("field_io: Grid propagator requires multiplicity 1")
    # arr: (n_sites, 1, 12, 12) with row = s1*3+c1, col = s2*3+c2
    per = arr.reshape(arr.shape[0], 1, 4, 3, 4, 3)
    per = np.transpose(per, (0, 1, 2, 4, 3, 5))  # (site, mult, s1, s2, c1, c2)
    per = np.ascontiguousarray(per).reshape(arr.shape[0], 144)
    if precision == "float":
        per = per.astype(np.dtype(">c8"))
    else:
        per = per.astype(np.dtype(">c16"))
    return np.ascontiguousarray(per).tobytes()

def _grid_msc_to_wm(data, precision, n_sites):
    if precision == "float":
        arr = np.frombuffer(data, dtype=np.dtype(">c8")).astype(np.complex128)
    else:
        arr = np.frombuffer(data, dtype=np.dtype(">c16")).astype(np.complex128)
    arr = arr.reshape(n_sites, 4, 4, 3, 3)  # (site, s1, s2, c1, c2)
    arr = np.transpose(arr, (0, 1, 3, 2, 4))  # (site, s1, c1, s2, c2)
    return np.ascontiguousarray(arr).reshape(n_sites, 1, 12, 12)

def _check_prop_field(prop, op):
    if not isinstance(prop, Field):
        raise TypeError(f"field_io: {op}: expected a Field")
    if prop.dtype != DataType.WilsonMatrix:
        raise ValueError(
            f"field_io: {op}: expected a WilsonMatrix Field, got {prop.dtype}"
        )
    if not prop.initialized:
        raise ValueError(f"field_io: {op}: field is not initialized")
    if prop.multiplicity != 1:
        raise ValueError(
            f"field_io: {op}: propagator multiplicity must be 1, got "
            f"{prop.multiplicity}"
        )

def save_grid_prop_double(prop, path):
    """Save a WilsonMatrix Field as a Grid SciDAC double propagator."""
    return _save_grid_prop(prop, os.fspath(path), "double")

def save_grid_prop_float(prop, path):
    """Save a WilsonMatrix Field as a Grid SciDAC single-precision propagator."""
    return _save_grid_prop(prop, os.fspath(path), "float")

def load_grid_prop_double(prop, path):
    """Load a Grid SciDAC double propagator into a WilsonMatrix Field."""
    return _load_grid_prop(prop, os.fspath(path), "double")

def load_grid_prop_float(prop, path):
    """Load a Grid SciDAC single-precision propagator into a WilsonMatrix Field."""
    return _load_grid_prop(prop, os.fspath(path), "float")

def _save_grid_prop(prop, path, precision):
    _check_prop_field(prop, f"save_grid_prop_{precision}")
    total_site = prop.total_site.to_tuple()
    data = _grid_wm_to_msc(prop._arr, precision)
    n_sites = prop.local_volume
    site_bytes = 144 * (8 if precision == "float" else 16)
    if len(data) != n_sites * site_bytes:
        raise ValueError("field_io: Grid propagator data size mismatch")
    loaded_meta = getattr(prop, "_grid_meta", None)
    if loaded_meta is not None:
        meta = dict(loaded_meta)
        # Geometry and floating point follow the current target.
        meta["dimension"] = [str(x) for x in total_site]
        meta["boundary"] = ["PERIODIC"] * 4
        meta["floating_point"] = "IEEE32BIG" if precision == "float" else "IEEE64BIG"
        if not meta.get("creation_date"):
            meta.update(_grid_fresh_meta(total_site, precision))
    else:
        meta = _grid_fresh_meta(total_site, precision)
    date = meta.get("creation_date") or time.strftime("%c %Z", time.localtime())
    header_xml = _grid_meta_xml(meta).encode("utf-8")
    user_xml = _grid_empty_user_record_xml().encode("utf-8")
    record_xml = _grid_scidac_record_xml(date, precision).encode("utf-8")
    np.frombuffer(data, dtype=np.uint8)
    # Norm is computed on the stored-precision numeric values (Grid norm2).
    if precision == "float":
        vals = np.frombuffer(data, dtype=np.dtype(">c8")).astype(np.complex128)
    else:
        vals = np.frombuffer(data, dtype=np.dtype(">c16")).astype(np.complex128)
    norm2 = float(np.sum(vals.real * vals.real + vals.imag * vals.imag))
    norm_xml = _grid_norm_xml(norm2).encode("utf-8")
    suma, sumb = _grid_checksum(data, n_sites, site_bytes)
    checksum_xml = _grid_checksum_xml(suma, sumb).encode("utf-8")
    out = bytearray()
    out += _lime_record_bytes(True, False, "grid-format", header_xml)
    out += _lime_record_bytes(False, False, "scidac-record-xml", user_xml)
    out += _lime_record_bytes(False, False, "scidac-private-record-xml", record_xml)
    out += _lime_record_bytes(False, False, "ildg-binary-data", data)
    out += _lime_record_bytes(False, False, "FieldNormMetaData", norm_xml)
    out += _lime_record_bytes(False, True, "scidac-checksum", checksum_xml)
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    partial = path + ".partial"
    with open(partial, "wb") as f:
        f.write(out)
    os.replace(partial, path)
    return len(data)

def _load_grid_prop(prop, path, precision):
    _check_prop_field(prop, f"load_grid_prop_{precision}")
    if not os.path.isfile(path):
        raise FileNotFoundError(f"field_io: Grid propagator file not found: '{path}'")
    with open(path, "rb") as f:
        raw = f.read()
    records = _parse_lime_records(raw, path)
    try:
        header_xml = _find_lime_record(records, "grid-format")["payload"]
        data = _find_lime_record(records, "ildg-binary-data")["payload"]
    except ValueError:
        raise ValueError(
            f"field_io: '{path}' is not a Grid propagator file "
            "(missing grid-format or ildg-binary-data record)"
        ) from None
    meta_text = header_xml.decode("utf-8").rstrip("\x00")
    meta = _grid_meta_from_xml(meta_text)
    total_site = prop.total_site.to_tuple()
    dims = tuple(int(x) for x in meta.get("dimension", []))
    if len(dims) != 4:
        raise ValueError("field_io: Grid file has invalid dimension metadata")
    if dims != tuple(total_site):
        raise ValueError(
            "field_io: Grid file total_site does not match receiver geometry"
        )
    n_sites = prop.local_volume
    expected = n_sites * 144 * (8 if precision == "float" else 16)
    if len(data) != expected:
        raise ValueError(
            f"field_io: Grid propagator payload size {len(data)} does not match "
            f"expected {expected}"
        )
    arr = _grid_msc_to_wm(data, precision, n_sites)
    prop._arr = np.ascontiguousarray(arr)
    prop._multiplicity = 1
    prop._grid_meta = meta
    return len(data)

# ---------------------------------------------------------------------------
# CPS QIO propagator (save_cps_prop_double / load_cps_prop_double)
# ---------------------------------------------------------------------------

def _cps_date_string():
    import time
    #
    return time.asctime(time.gmtime()) + " UTC"

def _cps_xml_private_file(dims):
    dims_str = "".join(f"{int(d)} " for d in dims)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<scidacFile>"
        "<version>1.1</version>"
        "<spacetime>4</spacetime>"
        f"<dims>{dims_str}</dims>"
        "<volfmt>0</volfmt>"
        "</scidacFile>"
    )

_CPS_FILE_INFO = (
    "DATATYPE = 4D_PROPAGATOR\n"
    "PROPAGATORTYPE = not specified\n"
    "SOURCETYPE = not specified\n"
    "ENSEMBLE_ID = not specified\n"
    "ENSEMBLE_LABEL = not specified\n"
    "SEQUENCE_NUMBER = -1"
)
_CPS_SOURCE_INFO = (
    "DATATYPE = 4D_PROPAGATOR\n"
    "SOURCETYPE = not specified\n"
    "ENSEMBLE_ID = not specified\n"
    "ENSEMBLE_LABEL = not specified\n"
    "SEQUENCE_NUMBER = -1"
)
_CPS_PROP_INFO = (
    "DATATYPE = 4D_PROPAGATOR\n"
    "PROPAGATORTYPE = not specified\n"
    "ENSEMBLE_ID = not specified\n"
    "ENSEMBLE_LABEL = not specified\n"
    "SEQUENCE_NUMBER = -1"
)

def _cps_xml_file():
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<usqcdPropFile>"
        "<version>1.0</version>"
        "<type>USQCD_DiracFermion_Source_Sink_Pairs</type>"
        f"<info>{_CPS_FILE_INFO}</info>"
        "</usqcdPropFile>"
    )

def _cps_xml_private_record(date):
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<scidacRecord>"
        "<version>1.1</version>"
        f"<date>{date}</date>"
        "<recordtype>0</recordtype>"
        "<datatype>USQCD_D3_DiracFermion</datatype>"
        "<precision>D</precision>"
        "<colors>3</colors>"
        "<spins>4</spins>"
        "<typesize>192</typesize>"
        "<datacount>1</datacount>"
        "</scidacRecord>"
    )

def _cps_xml_source_info():
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<usqcdSourceInfo>"
        "<version>1.0</version>"
        f"<info>{_CPS_SOURCE_INFO}</info>"
        "</usqcdSourceInfo>"
    )

def _cps_xml_prop_info(spin, color):
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<usqcdPropInfo>"
        "<version>1.0</version>"
        f"<spin>{int(spin)}</spin>"
        f"<color>{int(color)}</color>"
        f"<info>{_CPS_PROP_INFO}</info>"
        "</usqcdPropInfo>"
    )

def _cps_xml_checksum(suma, sumb):
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        "<scidacChecksum>"
        "<version>1.0</version>"
        f"<suma>{int(suma):x}</suma>"
        f"<sumb>{int(sumb):x}</sumb>"
        "</scidacChecksum>"
    )

def _qio_checksum(data_big_endian, n_sites, site_bytes):
    suma = 0
    sumb = 0
    for i in range(n_sites):
        site = data_big_endian[i * site_bytes : (i + 1) * site_bytes]
        crc = zlib.crc32(site) & 0xFFFFFFFF
        for which in (0, 1):
            rot = (i % 29) if which == 0 else (i % 31)
            if rot == 0:
                val = crc
            else:
                val = ((crc << rot) | (crc >> (32 - rot))) & 0xFFFFFFFF
            if which == 0:
                suma ^= val
            else:
                sumb ^= val
    return suma, sumb

def _cps_group_bytes(date, *, is_source, spin=0, color=0, data=None):
    """Build one QIO source/prop record group."""
    out = bytearray()
    xml = _cps_xml_private_record(date).encode("utf-8") + b"\x00"
    out += _lime_record_bytes(True, False, "scidac-private-record-xml", xml)
    if is_source:
        info_xml = _cps_xml_source_info().encode("utf-8") + b"\x00"
    else:
        info_xml = _cps_xml_prop_info(spin, color).encode("utf-8") + b"\x00"
    out += _lime_record_bytes(False, False, "scidac-record-xml", info_xml)
    out += _lime_record_bytes(False, False, "scidac-binary-data", data)
    suma, sumb = _qio_checksum(data, 32, len(data) // 32)
    chk = _cps_xml_checksum(suma, sumb).encode("utf-8") + b"\x00"
    out += _lime_record_bytes(False, True, "scidac-checksum", chk)
    return bytes(out)

def save_cps_prop_double(prop, path):
    """Save a WilsonMatrix Field as a CPS QIO double propagator."""
    _check_prop_field(prop, "save_cps_prop_double")
    path = os.fspath(path)
    total_site = prop.total_site.to_tuple()
    n_sites = prop.local_volume
    if n_sites != _product(total_site):
        raise ValueError("field_io: CPS propagator expects a single node")
    date = getattr(prop, "_cps_meta", {}).get("date") or _cps_date_string()
    arr = np.asarray(prop._arr).reshape(n_sites, 1, 12, 12)
    zero_data = (
        np.zeros((n_sites, 12), dtype=np.complex128).astype(np.dtype(">c16")).tobytes()
    )
    body = bytearray()
    for spin in range(4):
        for color in range(3):
            j = spin * 3 + color
            # source record (the old code always writes a zero full source)
            body += _cps_group_bytes(date, is_source=True, data=zero_data)
            col = (
                np.ascontiguousarray(arr[:, 0, :, j]).astype(np.dtype(">c16")).tobytes()
            )
            body += _cps_group_bytes(
                date, is_source=False, spin=spin, color=color, data=col
            )
    out = bytearray()
    pf = _cps_xml_private_file(total_site).encode("utf-8") + b"\x00"
    out += _lime_record_bytes(True, False, "scidac-private-file-xml", pf)
    fx = _cps_xml_file().encode("utf-8") + b"\x00"
    out += _lime_record_bytes(False, True, "scidac-file-xml", fx)
    out += body
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    partial = path + ".partial"
    with open(partial, "wb") as f:
        f.write(out)
    os.replace(partial, path)
    return len(body)

def load_cps_prop_double(prop, path):
    """Load a CPS QIO double propagator into a WilsonMatrix Field."""
    _check_prop_field(prop, "load_cps_prop_double")
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"field_io: CPS propagator file not found: '{path}'")
    with open(path, "rb") as f:
        raw = f.read()
    records = _parse_lime_records(raw, path)
    if not records or records[0]["type"] != "scidac-private-file-xml":
        raise ValueError(f"field_io: '{path}' is not a CPS QIO propagator file")
    # Parse file dimensions from the private file XML.
    import re
    #
    text = records[0]["payload"].decode("utf-8", "replace").rstrip("\x00")
    m = re.search(r"<dims>([^<]*)</dims>", text)
    if not m:
        raise ValueError("field_io: CPS QIO file has no dims metadata")
    dims = tuple(int(x) for x in m.group(1).split())
    if dims != prop.total_site.to_tuple():
        raise ValueError(
            "field_io: CPS QIO file total_site does not match receiver geometry"
        )
    n_sites = prop.local_volume
    arr = np.zeros((n_sites, 1, 12, 12), dtype=np.complex128)
    date_seen = None
    i = 0
    while i < len(records):
        rec = records[i]
        if rec["type"] != "scidac-private-record-xml":
            i += 1
            continue
        # private record, info record, binary record, checksum record
        if i + 3 >= len(records):
            raise ValueError("field_io: truncated CPS QIO record group")
        info_rec = records[i + 1]
        bin_rec = records[i + 2]
        chk_rec = records[i + 3]
        if (
            info_rec["type"] != "scidac-record-xml"
            or bin_rec["type"] != "scidac-binary-data"
            or chk_rec["type"] != "scidac-checksum"
        ):
            raise ValueError("field_io: malformed CPS QIO record group")
        text = info_rec["payload"].decode("utf-8", "replace").rstrip("\x00")
        if date_seen is None:
            pm = re.search(
                r"<date>([^<]*)</date>", rec["payload"].decode("utf-8", "replace")
            )
            date_seen = pm.group(1) if pm else None
        data = bin_rec["payload"]
        if len(data) != n_sites * 12 * 16:
            raise ValueError("field_io: CPS QIO binary record size mismatch")
        if "<usqcdPropInfo>" in text:
            pm = re.search(r"<spin>(\d+)</spin>", text)
            cm = re.search(r"<color>(\d+)</color>", text)
            if not pm or not cm:
                raise ValueError("field_io: malformed CPS QIO prop info")
            spin = int(pm.group(1))
            color = int(cm.group(1))
            j = spin * 3 + color
            col = (
                np.frombuffer(data, dtype=np.dtype(">c16"))
                .astype(np.complex128)
                .reshape(n_sites, 12)
            )
            arr[:, 0, :, j] = col
        i += 4
    prop._arr = np.ascontiguousarray(arr)
    prop._multiplicity = 1
    prop._cps_meta = {"date": date_seen}
    return n_sites * 12 * 12 * 16

# ---------------------------------------------------------------------------
# CPS gauge transformation (save_cps / load_cps)
# ---------------------------------------------------------------------------

def _cps_gauge_transform_header(info):
    total_site = _coord_tuple(info["total_site"])
    return (
        "BEGIN_HEADER\n"
        f"HDR_VERSION = {info.get('hdr_version', '1.0')}\n"
        f"STORAGE_FORMAT = {info.get('storage_format', '1.0')}\n"
        f"DIMENSION_1 = {total_site[0]}\n"
        f"DIMENSION_2 = {total_site[1]}\n"
        f"DIMENSION_3 = {total_site[2]}\n"
        f"DIMENSION_4 = {total_site[3]}\n"
        f"CHECKSUM = {int(info['simple_checksum']) & 0xFFFFFFFF:08X}\n"
        f"FLOATING_POINT = {info.get('floating_point', 'IEEE64BIG')}\n"
        f"DATA_PER_SITE = {int(info.get('data_per_site', 18))}\n"
        f"GF_TYPE = {info.get('gf_type', 'COULOMB_T')}\n"
        f"GF_ACCURACY = {info.get('gf_accuracy', 1e-14)}\n"
        "END_HEADER\n"
    )

def _parse_cps_gauge_transform_header(raw, path="<memory>"):
    end_marker = b"END_HEADER\n"
    end = raw.find(end_marker)
    if not raw.startswith(b"BEGIN_HEADER\n") or end < 0:
        raise ValueError(f"field_io: not a CPS gauge-transform header in '{path}'")
    header = raw[: end + len(end_marker)].decode("ascii")
    info = {}
    for line in header.splitlines()[1:-1]:
        if " = " in line:
            key, value = line.split(" = ", 1)
            info[key.strip()] = value.strip()
    try:
        total_site = tuple(int(info[f"DIMENSION_{i + 1}"]) for i in range(4))
        data_per_site = int(info["DATA_PER_SITE"])
        simple_checksum = int(info["CHECKSUM"], 16)
    except (KeyError, ValueError):
        raise ValueError(
            f"field_io: malformed CPS gauge-transform header in '{path}'"
        ) from None
    if data_per_site != 18:
        raise ValueError("field_io: CPS gauge-transform DATA_PER_SITE must be 18")
    return {
        "total_site": total_site,
        "data_per_site": data_per_site,
        "simple_checksum": simple_checksum,
        "hdr_version": info.get("HDR_VERSION", "1.0"),
        "storage_format": info.get("STORAGE_FORMAT", "1.0"),
        "floating_point": info.get("FLOATING_POINT", "IEEE64BIG"),
        "gf_type": info.get("GF_TYPE", "COULOMB_T"),
        "gf_accuracy": info.get("GF_ACCURACY", "1e-14"),
    }, end + len(end_marker)

def _simple_checksum_native(arr):
    flat = np.ascontiguousarray(arr).reshape(-1)
    if flat.dtype != np.complex128:
        flat = flat.astype(np.complex128)
    words = flat.view(np.uint32)
    return int(np.sum(words.astype(np.uint64)) & 0xFFFFFFFF)

def save_cps_gauge_transform(gt, path):
    """Save a ColorMatrix multiplicity-1 object in CPS gauge-transform format."""
    path = os.fspath(path)
    arr = np.asarray(gt)
    if arr.ndim != 4 or arr.shape[1:] != (1, 3, 3):
        raise ValueError(
            "field_io: CPS gauge transform expects a multiplicity-1 ColorMatrix field"
        )
    if hasattr(gt, "geo") and gt.geo is not None:
        total_site = _coord_tuple(gt.geo.total_site)
    else:
        raise ValueError("field_io: CPS gauge transform object is uninitialized")
    n_sites = _product(total_site)
    if arr.shape[0] != n_sites:
        raise ValueError("field_io: CPS gauge transform size mismatch")
    meta = getattr(gt, "_cps_transform_meta", None)
    info = {
        "hdr_version": "1.0",
        "storage_format": "1.0",
        "total_site": total_site,
        "floating_point": "IEEE64BIG",
        "data_per_site": 18,
        "gf_type": "COULOMB_T",
        "gf_accuracy": "1e-14",
    }
    if meta is not None:
        info.update(meta)
        info["total_site"] = total_site
    info["simple_checksum"] = _simple_checksum_native(arr)
    header = _cps_gauge_transform_header(info)
    stored_big = info.get("floating_point", "IEEE64BIG") == "IEEE64BIG"
    data = np.ascontiguousarray(arr).astype(
        np.dtype(">c16") if stored_big else np.dtype("<c16")
    )
    payload = data.tobytes()
    parent = os.path.dirname(os.path.abspath(path))
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
    partial = path + ".partial"
    with open(partial, "wb") as f:
        f.write(header.encode("ascii"))
        f.write(payload)
    os.replace(partial, path)
    return len(payload)

def load_cps_gauge_transform(gt, path):
    """Load a CPS gauge-transform file into a ColorMatrix multiplicity-1 object."""
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"field_io: CPS gauge-transform file not found: '{path}'"
        )
    with open(path, "rb") as f:
        raw = f.read()
    info, offset = _parse_cps_gauge_transform_header(raw, path)
    total_site = info["total_site"]
    n_sites = _product(total_site)
    payload = raw[offset:]
    expected = n_sites * 9 * 16
    if len(payload) != expected:
        raise ValueError(
            f"field_io: CPS gauge-transform payload size {len(payload)} does "
            f"not match expected {expected}"
        )
    if info["floating_point"] == "IEEE64BIG":
        arr = np.frombuffer(payload, dtype=np.dtype(">c16")).astype(np.complex128)
    elif info["floating_point"] == "IEEE64LITTLE":
        arr = np.frombuffer(payload, dtype=np.dtype("<c16")).astype(np.complex128)
    else:
        raise ValueError(
            "field_io: unsupported CPS gauge-transform FLOATING_POINT "
            f"'{info['floating_point']}'"
        )
    arr = arr.reshape(n_sites, 1, 3, 3)
    calc = _simple_checksum_native(arr)
    if calc != info["simple_checksum"]:
        raise ValueError(
            f"field_io: CPS gauge-transform CHECKSUM mismatch "
            f"(header {info['simple_checksum']:08X}, data {calc:08X})"
        )
    geo = Geometry(Coordinate(list(total_site)))
    if isinstance(gt, Field):
        gt._apply_loaded(total_site, 1, arr)
    else:
        if hasattr(gt, "_reinit_from_geo"):
            gt._reinit_from_geo(geo, 1)
        elif hasattr(gt, "geo"):
            try:
                gt._geo = geo
                gt._multiplicity = 1
            except Exception:
                pass
        target = np.asarray(gt)
        if target.shape != arr.shape:
            raise ValueError(
                "field_io: cannot assign CPS gauge transform into receiver"
            )
        if getattr(gt, "_arr", None) is not None:
            gt._arr[...] = arr
        else:
            target[...] = arr
    gt._cps_transform_meta = {
        "hdr_version": info["hdr_version"],
        "storage_format": info["storage_format"],
        "floating_point": info["floating_point"],
        "gf_type": info["gf_type"],
        "gf_accuracy": info["gf_accuracy"],
    }
    return len(payload)

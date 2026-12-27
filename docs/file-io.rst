File IO
-------

.. module:: qlat_utils
   :no-index:
.. module:: qlat
   :no-index:

QAR
^^^

.. toctree::
   :maxdepth: 1

   contents/qar-format.md

.. autosummary::
   :toctree: generated

   QFile
   QFile.copy
   QFile.path
   QFile.mode
   QFile.close
   QFile.null
   QFile.eof
   QFile.tell
   QFile.flush
   QFile.seek_set
   QFile.seek_end
   QFile.seek_cur
   QFile.content
   QFile.content_bytes
   QFile.size
   QFile.remaining_size
   QFile.getline
   QFile.getlines
   QFile.qcat
   QFile.qcat_bytes
   QFile.write
   QFile.compute_crc32
   open_qfile
   open_qfile_str
   QarFile
   QarFile.path
   QarFile.mode
   QarFile.close
   QarFile.null
   QarFile.flush
   QarFile.list
   QarFile.has_regular_file
   QarFile.has
   QarFile.__contains__
   QarFile.read
   QarFile.read_data
   QarFile.read_data_bytes
   QarFile.read_info
   QarFile.verify_index
   QarFile.write
   QarFile.show_index
   QarFile.read_index
   QarFile.index_size
   QarFile.index_size_saved
   QarFile.save_index
   open_qar
   open_qar_info
   get_qar_multi_vol_max_size
   set_qar_multi_vol_max_size
   clean_up_qfile_map
   show_all_qfile
   properly_truncate_qar_file
   does_regular_file_exist_qar
   does_file_exist_qar
   qar_build_index
   qar_create
   qar_extract
   qcopy_file
   list_qar
   qcat
   qcat_bytes
   qtouch
   qappend
   qload_datatable
   compute_crc32
   qar_build_index_info
   qar_create_info
   qar_extract_info
   qcopy_file_info
   qtouch_info
   qappend_info
   check_all_files_crc32_info
   does_regular_file_exist_qar_sync_node
   does_file_exist_qar_sync_node
   qar_create_sync_node
   qar_extract_sync_node
   qcopy_file_sync_node
   qcat_sync_node
   qcat_bytes_sync_node
   qload_datatable_sync_node

Pickle
^^^^^^

.. autosummary::
   :toctree: generated

   save_pickle_obj
   load_pickle_obj
   pickle_cache_call

LatData
^^^^^^^

Multi-dimension array data structure for IO: a single ``LatData`` class with
seven ``DataType`` storage values (``DataType.ComplexD`` default,
``DataType.RealD``, ``DataType.ComplexF``, ``DataType.RealF``,
``DataType.Long``, ``DataType.Int``, ``DataType.Char``), named dimensions,
optional string labels
and a zero-copy NumPy buffer. ``dtype=`` arguments accept ``DataType`` values
only (or ``None`` where optional); ``LatData.dtype`` is a ``DataType`` while
``to_numpy().dtype``/``np.asarray(ld).dtype`` remain ``np.dtype``. The old
typed-name shims and dtype alias strings are removed. ``DataType`` is the
only element-type selector for fields and selections, and ``LatData`` accepts
only the 7 base storage dtypes. See
``docs/qlat-utils/qlat_lat_data.md`` for the full API and
``docs/contents/latdata-migration.md`` for the old→new mapping, removed names,
``DataType`` conversion helpers and known limitations. Python ``LatData``
arithmetic operators and ``set_zero()`` are removed; use a writable zero-copy
``np.asarray(ld)`` view for in-place operations (``to_numpy()`` is a copy),
and the former ``qlat_utils.data`` wrapper class is removed while the module's
helper functions remain.

In C++ the in-memory storage is the element-tagged template ``LatDataT<T>``
with element tags ``ComplexD``, ``RealD``, ``ComplexF``, ``RealF``, ``Long``,
``Int`` and ``Char``; the old concrete ``LatData*`` structs are removed. The
type-erased
dtype-tagged C++ handle is ``LatData``, not a mixed real/complex storage
container, and its ``view()`` returns the non-owning runtime-typed public-field
``DataView`` struct (``data-view.h``) with eight fields: ``dtype``, ``data``,
``data_mut``, ``element_count``, ``itemsize``, ``shape``, ``strides`` and
``format``; it accepts all 23 valid non-``None`` ``DataType`` values, appends
the dtype component shape to the logical shape and derives leaf
itemsize/format/byte strides, and its views accept host-accessible
``Cpu``/``Both`` memory (other memory types raise tagged
``ValueError: DataView: memory type must be Cpu or Both; got ...``).
The process default memory type is now ``Cpu`` in all builds
(``q_default_mem_type`` overridable with ``cpu``/``acc``/``comm``/``comm_acc``
and rejecting ``both`` and invalid names such as ``bogus_mem_type``); ``LatData`` and its payloads are
host-only ``Cpu`` (legacy non-``Cpu`` input is staged to ``Cpu``), while
``Field``/``SelectedField``/``SelectedPoints`` payloads default to ``Cpu`` and
selection metadata defaults to ``Both`` on CUDA/HIP (explicit ``Cpu`` on
CPU-only builds); all expose
``set_mem_type(str)``/``get_mem_type()``/``view_count``. A live view pins the
shared slot: C++ field/selection assignment/move/init and selection
share/replacement preflights reject only the release of the **last** reference
to a viewed slot (tagged ``BufferError``), many Cython structural helpers check
``get_view_count() > 0`` unconditionally, and ``LatData`` mutators always raise
while ``view_count > 0``; in-place writes under a view remain allowed. Cheap
copies preserve ``Both``/explicit ``Acc`` (GPU builds)/``Cpu`` and map
``Comm``/``CommAcc`` to ``Cpu``; the selected-shuffle auto destination
is ``Acc`` only for uniform explicit-``Acc`` non-empty sources else ``Cpu``. Its
accessors and in-place mutator/kernel methods are removed, ``data_mut`` is null
for a const-only/default view, and ``LatDataT<T>`` free arithmetic/``set_zero``
are declared in installed ``lat-data-func.h`` (definitions in the private
``lib/lat-data-templates-impl.h``, explicitly instantiated). The minimal
installed ``lat-data.h`` includes ``complex.h``, ``data-type.h`` and
``type-traits.h`` directly, holds the types and forward-declares
``DataView``/``QFile``, and declares the public static factory
``LatData::from_info(const LatInfo&, const DataType)`` (defined in
``lib/lat-data-any.cpp``; validates dtype/metadata and allocates an owned
zero-filled container of the requested dtype, preserving names/labels);
``lat-data-func.h`` includes it and holds the
declarations plus the 5 open-``VecS``/3 complex-factor header templates. There
are no public header constants, public status/error enums or exception
structs: the four header/glimpse strings are hidden constants in
private ``lib/lat-data-internal.h``/``lib/lat-data-file.cpp``, the MPI
status/priority protocol is private, and public errors use standard tagged
exceptions. The canonical payload codec
``qlat::detail::encode_payload``/``decode_payload`` is private too (hidden
declarations only in non-installed ``lib/lat-data-internal.h``, definitions
in ``lib/lat-data-any.cpp``), used by the ``.lat``/MPI codec implementations
and C++ ``cast`` and absent from installed headers/``everything.pxd``.
The closed helper definitions (including ``get_data_const``), 5
``LatDataT`` member definitions and 3 ``LatData::as_typed``/``from_typed``
definitions live in the private non-installed
``lib/lat-data-templates-impl.h`` with explicit instantiations in
``lib/lat-data-templates.cpp``; the 5 non-template ``LatDim`` helpers
(``lat_info_size``, ``lat_dim_idx(Long)``, ``idx_name``, ``operator==``,
``operator!=``) are ``API`` definitions in ``lib/lat-data.cpp``. The helper
header has 0 ``inline `` definitions, 0 ``LatDataT<T, B>::`` definitions and
0 ``QLAT_ENABLE_IF_ND`` occurrences; internal limits/MPI declarations live in
the non-installed ``qlat_utils/lib/lat-data-internal.h``. There is no shim,
so include ``lat-data-func.h`` for helpers/collectives and
``data-view.h``/``qar.h`` explicitly for ``view()``/QFile methods. The
raw-byte ``get_data(const DataView&)``/``get_data_const(const DataView&)``
overloads are declared in ``qlat_utils/include/qlat-utils/utils.h`` (which
includes ``data-view.h``) and defined out-of-line in
``qlat_utils/lib/utils.cpp`` next to the ``std::string`` overloads;
``data-view.h`` itself stays standalone with no ``get_data``/``get_data_const``.
They return flat non-owning ``Vector<Char>``/``ConstVector<Char>`` views, read
``view.data`` (``data_mut`` remains directly available), validate the
dtype/itemsize/non-null ``data``/byte-count limits, return an empty view for an
empty view, and throw untagged ``std::invalid_argument`` for invalid metadata;
they are non-template raw-byte overloads with no Cython/Python API.
``LatData`` is a public-field struct with fields ``data`` and ``dtype``; the
C++ collectives are free functions ``Int bcast(LatData&, Int)`` and
``Int glb_sum_in_place(LatData&)`` (returning 0 on success; failures throw
tagged exceptions) and ``LatData glb_sum(const LatData&)`` while the Python
``LatData`` methods return self/copy. ``bcast(LatDataT<T>&, Int)`` remains
``void``; in-place ``glb_sum_in_place`` on ``LatDataT<T>``/scalar
``T&``/``Vector<M>`` returns ``Int``. The C++ enum is ``qlat::DataType``
(``enum class DataType : std::uint32_t``) with ``None = 0`` (C++-only sentinel)
and 23 valid members ``RealD`` through ``WilsonVectorF`` (plus Python
``Int64t``/``Int32t``/``Int8t`` aliases); ``LatData``/``.lat`` still store only
the seven base scalar tags ``ComplexD``/``RealD``/``ComplexF``/``RealF``/
``Long``/``Int``/``Char`` (``is_lat_data_dtype``), while the extended tags
are used by fields,
selections and ``DataView``. complex values are stored directly as
``ComplexD``/``ComplexF`` elements. The hidden trailing ``re-im`` dimension and re/im-splitting logic
exist only in the ``.lat`` codec below, not in memory, ``info()``,
NumPy buffers, pickle data or MPI payloads.
The enum lives in the self-contained, LatData-independent ``data-type.h``
header (includes ``complex.h`` for the tag aliases, ``type-traits.h`` and
``types.h`` for the ``IsBasicDataType`` mappings, plus
``<cstdint>``/``<string>``/``<type_traits>``; included by
``lat-data.h``/``data-view.h``). Element classification and mapping is the
``IsBasicLatDataType<M>`` trait: the primary is in ``type-traits.h``
(``template <typename M>``, opaque ``enum class DataType : std::uint32_t;``
forward declaration, ``value=false``, ``is_complex=false``,
``dtype=DataType{}`` (0 = ``None``),
``ElementaryType = typename IsBasicDataType<M>::ElementaryType``,
``get_type_name()=="unknown_type"``; no ``data-type.h``/``complex.h``/
``types.h`` include), and its seven full specializations are in ``data-type.h``
(``value=true``, matching ``dtype``, ``ElementaryType`` from the concrete
``IsBasicDataType<...>``, ``get_type_name()`` equal to
``ComplexD``/``RealD``/``ComplexF``/``RealF``/``Long``/``Int``/``Char``,
``is_complex`` true only for ``ComplexD``/``ComplexF``). Unsupported types
keep ``value=false``, ``dtype=DataType::None`` and
``ElementaryType=IsBasicDataType<M>::ElementaryType`` (so ``char`` maps to
``Char``); because ``DataType::None`` is an enum value,
``IsBasicLatDataType<DataType::None>`` is invalid template syntax. The former
``is_supported_element_by_lat_data<T>()`` and ``data_type_from_element<T>()``
helpers are removed (no aliases). The header declares the dtype helpers
(``is_valid_dtype``, ``is_lat_data_dtype``, ``dtype_is_complex``,
``dtype_is_integer``, ``dtype_name``, ``dtype_from_name`` returning
``DataType`` with unknown/``"None"`` -> ``None``, ``dtype_itemsize``,
``dtype_format``, ``dtype_shape``, ``dtype_byte_size``, ``can_cast``). The removed
``LatDataElementTraits`` struct/specializations are replaced by the public
``IsBasicLatDataType`` trait.
The installed self-contained ``type-traits.h`` (``qacc.h``, ``<cstdint>``,
``<string>`` + ``<type_traits>``) owns ``QLAT_ENABLE_IF``, its no-default
``QLAT_ENABLE_IF_ND`` companion, and the seven generic primary trait structs
``IsBasicDataType``, ``IsDataValueType``, ``IsDataVectorType``,
``IsGetDataType``, ``IsDataContainerType``, ``IsBasicLatDataType`` and
``IsBasicFieldType`` in
``namespace qlat``; the specializations remain in their original headers. The
former ``GetBasicDataType`` name is removed (no alias; use
``IsDataContainerType``, whose primary has ``value=false``,
``ElementaryType``/``get_type_name()`` and whose ten qlat wrapper
specializations set ``value`` conditionally from ``IsBasicDataType``:
``FieldT``/``SelectedFieldT``/``SelectedPointsT``/``vector`` inner types, ``ColorMatrixT<D>`` for
``GaugeFieldT<D>``, ``WilsonMatrixT<D>`` for ``Propagator4dT<D>``, so
unsupported-inner wrappers are false). The separate installed
qlat-level ``qlat/qlat/include/qlat/type-traits.h`` owns the
``IsMpiDataType`` primary; ``qlat/mpi.h`` includes it and retains the five
specializations and helpers. ``qacc.h`` is retained for installed-header
compatibility;
``qlat::is_same``/``qlat::is_same_v`` are removed: use ``std::is_same_v``
directly with ``<type_traits>`` (152 direct uses; value-only on NVCC).
``LatDataT`` is guarded at its class head with
``QLAT_ENABLE_IF(IsBasicLatDataType<T>::value)`` (second defaulted
bool class parameter; in-class ``static_assert`` retained; layout unchanged);
the 29 element helpers and 14 split definitions are unguarded plain templates;
the five out-of-line member definitions and three complex-factor operator
definitions use ``QLAT_ENABLE_IF_ND`` in the impl (8 uses total; 0 in the
header). Read-only accessors return ``ConstVector``: ``get_elems_const``,
``lat_data_get_const`` and the 19 ``get_data_const`` overloads (C++-only);
mutable ``get_data`` and write paths remain ``Vector``; ``Vector::as_const()``
is one-way. ``check_consistency(const LatInfo&, DataType)`` returns an empty
string or the raw first metadata error. Collective Python ``bcast``/``load``
paths use the ``mpi_auto_error`` preflight described in
[``qlat_lat_data.md``](qlat-utils/qlat_lat_data.md#mpi-operations) and
[``qlat_mpi.md``](qlat/qlat_mpi.md); legacy local-status helpers are removed.

The file format is the unversioned ``.lat`` format, unchanged: the
element-kind header line identifies the storage family (RealD, RealF, Int,
Long), and a trailing hidden ``re-im`` dimension selects the complex dtype of
that family.  Old ``.lat`` files remain readable and new files remain readable
by old type-specific readers when their metadata is old-representable.  Old
pickles are **not** supported; new pickles use the 4-tuple state
``("v1", dtype_member_name, dims, data)`` where ``data`` is an owning
little-endian C-order ``np.ndarray`` for non-empty objects and ``None`` for
empty/huge-empty shapes (old dictionary, five-element, typed-class,
unversioned and canonical-NumPy-string states are rejected).  The ``.lat``
format has no ``dtype`` field and its bytes are unchanged.

File format description
.......................

.. code::

    FILE-HEADER
    BINARY-DATA

``FILE-HEADER`` example::

    #!/usr/bin/env lat-io-glimpse
    data_size
    128
    ndim: 3
    "tsep"[4]: "0" "1" "2" "3"
    "op"[2]: "0" "1"
    "re-im"[2]: "re" "im"
    crc32: 77A655DB
    END_HEADER

``BINARY-DATA`` description:

Consists of the payload stored in little-endian sequential order as a
standard C multidimensional array: ``float64``/``float32`` real, interleaved
real/imaginary ``complex128``/``complex64``, and two's-complement
``int32``/``int64``.  ``crc32`` is CRC-32/ISO-HDLC of the payload bytes.
Element-kind headers: ``#!/usr/bin/env lat-io-glimpse`` (RealD/ComplexD),
``#!/usr/bin/env lat-io-real-f-glimpse`` (RealF),
``#!/usr/bin/env lat-io-int-glimpse`` (Int), ``#!/usr/bin/env lat-io-long-glimpse``
(Long), and ``#!/usr/bin/env lat-io-char-glimpse`` (Char). The recommended
extension is ``.lat`` for the base dtypes and the additive ``.latc`` for
``Char``; the extension is conventional only, and the header identifies the
family when reading.  Scalar (``()``) and zero-size empty shapes are represented by ordinary
metadata/payload cases (``data_size`` 16/8/4 for a scalar, ``0`` for an empty
shape; complex scalars append the hidden ``re-im`` dimension).

.. autosummary::
   :recursive:
   :toctree: generated

   LatData
   LatData.info
   LatData.set_info
   LatData.set_dim_sizes
   LatData.set_dim_name
   LatData.to_numpy
   LatData.from_numpy
   LatData.to_list
   LatData.from_list
   LatData.astype
   LatData.copy
   LatData.is_scalar
   LatData.is_empty
   LatData.load
   LatData.load_node
   LatData.save
   LatData.save_node
   LatData.load_str
   LatData.save_str
   LatData.glb_sum
   LatData.glb_sum_in_place
   LatData.bcast
   LatData.is_complex
   mk_lat_data
   load_lat_data

New code uses ``LatData(dtype=DataType.<member>)``,
``mk_lat_data(..., dtype=DataType.<member>)`` and
``load_lat_data(path)`` with the module constants ``DEFAULT_DTYPE``
(``DataType.ComplexD``) and ``SUPPORTED_DTYPES`` (the seven-value tuple:
``RealD``, ``RealF``, ``ComplexD``, ``ComplexF``, ``Long``, ``Int``, ``Char``). The old
``LatDataRealF``/``LatDataInt``/``LatDataLong`` shims and the typed
factories/loaders are removed.

Example: ``examples-py/lat-data.py``

.. literalinclude:: ../examples-py/lat-data.py

C++ example: ``examples-cpp/lat-data/main.cpp``

.. literalinclude:: ../examples-cpp/lat-data/main.cpp

C++ code: ``qlat-utils/include/qlat-utils/lat-data.h`` (minimal types;
includes complex.h/data-type.h/type-traits.h directly) and
``qlat-utils/include/qlat-utils/lat-data-func.h`` (declarations/templates/
collectives; includes the base header; moved definitions in
``lib/lat-data-templates-impl.h``/``lib/lat-data-templates.cpp`` and the 5
non-template ``LatDim`` helpers in ``lib/lat-data.cpp``). DataView raw-byte
access is
``qlat-utils/include/qlat-utils/utils.h`` (``get_data``/``get_data_const`` on
``DataView``; includes ``data-view.h``). Generic traits live in
``qlat-utils/include/qlat-utils/type-traits.h`` (installed and self-contained;
the two SFINAE macros plus the seven generic primary trait structs; use
``std::is_same_v`` directly; ``complex.h`` includes it for compatibility;
``IsMpiDataType``'s primary is in ``qlat/qlat/include/qlat/type-traits.h``,
with its specializations in ``qlat/mpi.h``).

See the source code in the repository for details.

Gauge Field
^^^^^^^^^^^

.. autosummary::
   :recursive:
   :toctree: generated

   GaugeField
   GaugeField.save
   GaugeField.load

Gauge Transform
^^^^^^^^^^^^^^^

.. autosummary::
   :recursive:
   :toctree: generated

   GaugeTransform
   GaugeTransform.save
   GaugeTransform.load
   GaugeTransform.save_cps
   GaugeTransform.load_cps

Field
^^^^^

Support ``np.asarray(f)``.

.. autosummary::
   :recursive:
   :toctree: generated

   Field
   Field.save
   Field.load
   Field.init_from_geo

FieldSelection
^^^^^^^^^^^^^^

.. autosummary::
   :recursive:
   :toctree: generated

   FieldSelection.save
   FieldSelection.load
   FieldSelection.to_psel
   FieldSelection.to_psel_local

SelectedField
^^^^^^^^^^^^^

Support ``np.asarray(sf)``.

.. autosummary::
   :recursive:
   :toctree: generated

   SelectedField
   SelectedField.save
   SelectedField.load
   SelectedField.assign

PointsSelection
^^^^^^^^^^^^^^^

Support ``np.asarray(psel)``.

.. autosummary::
   :recursive:
   :toctree: generated

   PointsSelection.save
   PointsSelection.load
   PointsSelection.xg_arr

SelectedPoints
^^^^^^^^^^^^^^

Support ``np.asarray(sp)``.

.. autosummary::
   :recursive:
   :toctree: generated

   SelectedPoints
   SelectedPoints.save
   SelectedPoints.load
   SelectedPoints.to_lat_data
   SelectedPoints.from_lat_data

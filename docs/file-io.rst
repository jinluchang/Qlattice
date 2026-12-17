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
six ``DataType`` storage values (``DataType.ComplexD`` default,
``DataType.RealD``, ``DataType.ComplexF``, ``DataType.RealF``,
``DataType.Long``, ``DataType.Int``), named dimensions, optional string labels
and a zero-copy NumPy buffer. ``dtype=`` arguments accept ``DataType`` values
only (or ``None`` where optional); ``LatData.dtype`` is a ``DataType`` while
``to_numpy().dtype``/``np.asarray(ld).dtype`` remain ``np.dtype``. The old
typed-name shims and dtype alias strings are removed. ``ElemType*`` remain
Field/Selected type selectors, not ``DataType`` values. See
``docs/qlat-utils/qlat_lat_data.md`` for the full API and
``docs/contents/latdata-migration.md`` for the old→new mapping, removed names,
``DataType`` conversion helpers and known limitations. Python ``LatData``
arithmetic operators and ``set_zero()`` are removed; use a writable zero-copy
``np.asarray(ld)`` view for in-place operations (``to_numpy()`` is a copy),
and the former ``qlat_utils.data`` wrapper class is removed while the module's
helper functions remain.

In C++ the in-memory storage is the element-tagged template ``LatDataT<T>``
with element tags ``ComplexD``, ``RealD``, ``ComplexF``, ``RealF``, ``Long`` and
``Int``; the old concrete ``LatData*`` structs are removed. The type-erased
dtype-tagged C++ handle is ``LatData``, not a mixed real/complex storage
container, and its ``view()`` returns the non-owning runtime-typed public-field
``DataView`` struct (``data-view.h``) with fields ``dtype``, ``data``,
``data_mut``, ``element_count``, ``itemsize``, ``shape`` and ``strides``; its
accessors and in-place mutator/kernel methods are removed, ``data_mut`` is null
for a const-only/default view, and ``LatDataT<T>`` free arithmetic/``set_zero``
remain in installed ``lat-data-func.h``. The minimal installed
``lat-data.h`` holds the types and forward-declares ``DataView``/``QFile``;
``lat-data-func.h`` includes it and provides ``LatDataT`` member definitions,
exceptions, ``qnorm``/helpers and the free collectives; internal
limits/MPI declarations live in the non-installed
``qlat_utils/lib/lat-data-internal.h``. There is no shim, so include
``lat-data-func.h`` for helpers/collectives and ``data-view.h``/``qar.h``
explicitly for ``view()``/QFile methods. The raw-byte
``get_data(const DataView&)`` overload is declared in
``qlat_utils/include/qlat-utils/utils.h`` (which includes ``data-view.h``) and
defined out-of-line in ``qlat_utils/lib/utils.cpp`` next to
``get_data(const std::string&)``; ``data-view.h`` itself stays standalone with
no ``get_data``. It returns a flat
non-owning ``Vector<Char>``, reads ``view.data`` (``data_mut`` remains directly
available), validates the dtype/itemsize/non-null ``data``/byte-count limits,
returns an empty vector for an empty view, and throws
``std::invalid_argument`` for invalid metadata; it is a non-template raw-byte
overload with no Cython/Python API. ``LatData`` is a public-field struct
with fields ``data`` and ``dtype``; the C++ collectives are free functions
``bcast(LatData&, Int)``, ``glb_sum_in_place(LatData&)`` and
``glb_sum(const LatData&)`` while the Python ``LatData`` methods remain
wrappers. The C++ enum is ``qlat::DataType`` (``enum class DataType :
std::uint32_t``) with members
``ComplexD``/``RealD``/``ComplexF``/``RealF``/``Long``/``Int``; complex values
are stored directly as ``ComplexD``/``ComplexF`` elements. The hidden
trailing ``re-im`` dimension and re/im-splitting logic exist only in the
legacy ``.lat`` codec below, not in memory, ``info()``, NumPy buffers, pickle
payloads or MPI payloads.
The enum lives in the self-contained, LatData-independent ``data-type.h``
header (includes ``complex.h`` for the tag aliases and is included by
``lat-data.h``/``data-view.h``); it defines the constexpr function templates
``is_supported_element_by_lat_data<T>()`` and ``element_to_data_type<T>()``, replacing the
removed ``LatDataElementTraits`` struct/specializations.

The file format is the legacy unversioned ``.lat`` format, unchanged: the
element-kind header line identifies the storage family (RealD, RealF, Int,
Long), and a trailing hidden ``re-im`` dimension selects the complex dtype of
that family.  Old ``.lat`` files remain readable and new files remain readable
by old type-specific readers when their metadata is old-representable.  Old
pickles are **not** supported; new pickles use a versioned dictionary state
whose ``dtype`` field is a ``DataType`` member name (old canonical-NumPy-string
v1 states are rejected).  The ``.lat`` format has no ``dtype`` field and its
bytes are unchanged.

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
Element-kind headers: ``#!/usr/bin/env lat-io-glimpse`` (RealD),
``#!/usr/bin/env lat-io-real-f-glimpse`` (RealF),
``#!/usr/bin/env lat-io-int-glimpse`` (Int), and
``#!/usr/bin/env lat-io-long-glimpse`` (Long); the extension is conventional
only.  Scalar (``()``) and zero-size empty shapes are represented by ordinary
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
(``DataType.ComplexD``) and ``SUPPORTED_DTYPES`` (the six-value tuple). The old
``LatDataRealF``/``LatDataInt``/``LatDataLong`` shims and the typed
factories/loaders are removed.

Example: ``examples-py/lat-io.py``

.. literalinclude:: ../examples-py/lat-io.py

C++ example: ``examples-cpp/latio/main.cpp``

.. literalinclude:: ../examples-cpp/latio/main.cpp

C++ code: ``qlat-utils/include/qlat-utils/lat-data.h`` (minimal types) and
``qlat-utils/include/qlat-utils/lat-data-func.h`` (helpers/collectives; includes
the base header). DataView raw-byte access is
``qlat-utils/include/qlat-utils/utils.h`` (``get_data(const DataView&)``;
includes ``data-view.h``).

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

FieldBase
^^^^^^^^^

Support ``np.asarray(f)``.

.. autosummary::
   :recursive:
   :toctree: generated

   Field
   FieldBase.save_direct
   FieldBase.load_direct
   FieldBase.save_64
   FieldBase.load_64
   FieldBase.save_double
   FieldBase.load_double
   FieldBase.save_float_from_double
   FieldBase.load_double_from_float
   FieldBase.float_from_double
   FieldBase.double_from_float
   FieldBase.to_from_endianness
   FieldBase.as_field
   FieldBase.from_field

FieldSelection
^^^^^^^^^^^^^^

.. autosummary::
   :recursive:
   :toctree: generated

   FieldSelection.save
   FieldSelection.load
   FieldSelection.to_psel
   FieldSelection.to_psel_local

SelectedFieldBase
^^^^^^^^^^^^^^^^^

Support ``np.asarray(sf)``.

.. autosummary::
   :recursive:
   :toctree: generated

   SelectedField
   SelectedFieldBase.save_direct
   SelectedFieldBase.load_direct
   SelectedFieldBase.save_64
   SelectedFieldBase.load_64
   SelectedFieldBase.save_double
   SelectedFieldBase.load_double
   SelectedFieldBase.save_float_from_double
   SelectedFieldBase.load_double_from_float
   SelectedFieldBase.float_from_double
   SelectedFieldBase.double_from_float
   SelectedFieldBase.to_from_endianness

PointsSelection
^^^^^^^^^^^^^^^

Support ``np.asarray(psel)``.

.. autosummary::
   :recursive:
   :toctree: generated

   PointsSelection.save
   PointsSelection.load
   PointsSelection.xg_arr

SelectedPointsBase
^^^^^^^^^^^^^^^^^^

Support ``np.asarray(sp)``.

.. autosummary::
   :recursive:
   :toctree: generated

   SelectedPoints
   SelectedPointsBase.save_str
   SelectedPointsBase.load_str
   SelectedPointsBase.to_numpy
   SelectedPointsBase.from_numpy
   SelectedPointsRealD.save
   SelectedPointsRealD.load
   SelectedPointsRealD.to_lat_data
   SelectedPointsRealD.from_lat_data

:orphan:

# Qlat Core

[TOC]

## Structure

```c++
const int DIMN = 4;
struct Coordinate : public array<int, DIMN> {};
```

### GeometryNode

```c++
struct GeometryNode {
  bool initialized;
  int num_node;
  int id_node;
  Coordinate size_node;
  Coordinate coor_node;
};
```

### Geometry

```c++
struct Geometry {
  bool initialized;
  GeometryNode geon;
  int eo;  // 0:full; 1:odd; 2:even
  int multiplicity;
  Coordinate node_site;
  Coordinate expansion_left;
  Coordinate expansion_right;
  Coordinate node_site_expanded;
};
```

Geometry is registered in `qlat/qlat/include/qlat/core.h`, immediately after the
class and before the Field family, as `IsBasicDataType<Geometry>` (mirroring
`IsBasicDataType<RngState>` in qlat-utils `types.h`); there is no direct
`IsDataValueType<Geometry>` specialization, and `IsDataValueType<Geometry>`
derives `true` automatically.

```c++
template <>
struct IsBasicDataType<Geometry> {
  static constexpr bool value = true;
  static constexpr bool is_complex = false;
  using ElementaryType = Char;
  static const std::string get_type_name() { return "Geometry"; }
};
```

### Data containers

`Handle`, `ConstHandle`, `Vector`, `ConstVector`, `Array`, `ConstArray`, qlat
`vector` and `box` are public constrained derived classes over the unguarded
generic bases `HandleGeneric`, `ConstHandleGeneric`, `VectorGeneric`,
`ConstVectorGeneric`, `ArrayGeneric`, `ConstArrayGeneric`, `vectorGeneric`
and `boxGeneric`. Their class heads use
`QLAT_ENABLE_IF(IsDataValueType<M>::value)` with a defaulted bool (third
parameter after `N` for `Array`/`ConstArray`), inherit constructors with
`using Base::Base`, default their special members, and provide one-way
non-const to const conversions. `ConstVector`/`ConstArray` are
forward-declared with `QLAT_ENABLE_IF` and defined with
`QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B`; `Vector::as_const()`
returns `ConstVector`, `Array::as_const()` returns the new `ConstArray`, and
`ConstVector`/`ConstArray` `as_const()` return themselves; `ConstHandle(const
Handle<M>&)`, `ConstVector(const Vector<M>&)` and `ConstArray(const
Array<M, N>&)` are one-way, with no reverse conversion. `Vector`/`ConstVector`
are 16-byte views; `Array` is also constructible from/assignable from
`Vector<M>` (requiring `N == vec.size()`). `Array`/`ConstArray` are
pointer-sized fixed-`N` views, and
`ArrayGeneric` is access-only (constructors, `operator[]`, `data`, `size`,
`data_size`, `as_const`, view assignment; no arithmetic, storage, resize,
variable-length behavior or `get_data`). `IsDataVectorType` has 10
specializations: 8 in `utils.h` (`Vector`, `std::vector`, `Array`,
`ConstVector`, `ConstArray`, `Handle`, `ConstHandle`, `std::string`) and 2 in
`vector.h` (`vector`, `box`); `IsGetDataType` derives true for `ConstVector`
and `ConstArray`, but no new `get_data`/`get_data_const` overloads were added.
Defaulted bool parameters change mangled names (`Vector<M, true>`,
`ConstArray<M, N, true>`, etc.), requiring a full qlat/Cython/dependent-example
rebuild; layouts are unchanged. `handle.h` includes `type-traits.h` and needs
`IsDataValueType<M>` specializations visible before public wrappers are
instantiated: include `types.h` (or a header that includes it) first; generic
bases remain usable without data traits. All 27 `box<Geometry>` uses remain on
public `box`; the 16 concrete non-data boxes use `boxGeneric`.

### Field

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct Field {
  // Avoid copy constructor when possible
  // (it is likely not be what you think it is)
  bool initialized;
  box<Geometry> geo;
  vector<M> field;
  //
  Field() { init(); }
  Field(const Field&) = default;
  Field(Field&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_);
  // only initialize if uninitilized
  // if initialized already, then check for matching geo (including
  // multiplicity)
  // can have different geo expansion
  void init(const Geometry& geo_, const int multiplicity_);
  // only initialize if uninitilized
  // if initialized already, then check for matching geo (including
  // multiplicity)
  // can have different geo expansion
  void init(const Field& f);
  // initialize to be identical to f if uninitilized
  // otherwise use assignment operator
  //
  Field& operator=(const Field& f);
  Field& operator=(Field&&) noexcept = default;
  // skip if same object
  // otherwise:
  // 1. assert f is initialized
  // 2. init with geo_resize(f.geo())
  // 3. copy content
  //
  qacc M& get_elem(const long offset);
  qacc const M& get_elem(const long offset) const;
  //
  qacc M& get_elem(const Coordinate& x, const int m);
  qacc const M& get_elem(const Coordinate& x, const int m) const;
  //
  qacc M& get_elem(const Coordinate& x);
  qacc const M& get_elem(const Coordinate& x) const;
  //
  qacc Vector<M> get_elems(const Coordinate& x);
  qacc ConstVector<M> get_elems_const(const Coordinate& x) const;
  // Be cautious about the const property
  // 改不改靠自觉
  //
  qacc Vector<M> get_elems(const long index);
  // qassert(geo().is_only_local())
  qacc ConstVector<M> get_elems_const(const long index) const;
  // Be cautious about the const property
  // 改不改靠自觉
  // qassert(geo().is_only_local())
};
```

### FieldM

```c++
template <typename M, int multiplicity>
struct FieldM : Field<M> {
  using Field<M>::init;
  //
  FieldM<M, multiplicity>() { init(); }
  //
  void init(const Geometry& geo_)
  {
    Field<M>::init(geo_, multiplicity);
  }
  void init(const Geometry& geo_, const int multiplicity_)
  {
    qassert(multiplicity == multiplicity_);
    Field<M>::init(geo_, multiplicity);
  }
  void init(const Field<M>& f)
  {
    qassert(multiplicity == f.geo().multiplicity);
    Field<M>::init(f);
  }
};
```

### FieldSelection

```c++
struct FieldSelection {
  FieldM<int64_t, 1>
      f_rank;  // rank when the points being selected (-1 if not selected)
  //
  long n_per_tslice;  // num points per time slice (not enforced and should work
                      // properly if not true)
  double prob;        // (double)n_per_tslice / (double)spatial_vol
  //
  FieldM<long, 1>
      f_local_idx;  // idx of points on this node (-1 if not selected)
  long n_elems;     // num points of this node
  //
  vector<int64_t> ranks;  // rank of the selected points
  vector<long> indices;   // local indices of selected points
  //
  FieldSelection() { init(); }
  //
  void init();
};
```

### SelectedField

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct SelectedField {
  // Avoid copy constructor when possible
  // (it is likely not be what you think it is)
  //
  bool initialized;
  long n_elems;
  box<Geometry> geo;
  vector<M> field;  // field.size() == n_elems * multiplicity
  //
  SelectedField() { init(); }
  SelectedField(const SelectedField&) = default;
  SelectedField(SelectedField&&) noexcept = default;
  SelectedField& operator=(const SelectedField&) = default;
  SelectedField& operator=(SelectedField&&) noexcept = default;
  //
  void init();
  void init(const Geometry& geo_, const long n_elems_, const int multiplicity);
  void init(const FieldSelection& fsel, const int multiplicity);
  //
  qacc M& get_elem(const long& idx);
  qacc const M& get_elem(const long& idx) const;
  //
  Vector<M> get_elems(const long idx);
  ConstVector<M> get_elems_const(const long idx) const;
  // Be cautious about the const property
  // 改不改靠自觉
};
```

`Field`, `SelectedField`, and `SelectedPoints` use the LatDataT-style
`IsDataValueType<M>` class-head guards. The `Field` and `SelectedField` heads
above and the `SelectedPoints` forward declaration use
`QLAT_ENABLE_IF(IsDataValueType<M>::value)`; the `SelectedPoints` definition
uses `QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)`. Exactly 15 out-of-line
member definitions (5 each for the three classes) use
`QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B` and `Class<M, B>` types;
in-class self references use the injected class names. No derived-template
guards are added: `FieldM` and the other derived templates keep their heads
and inherit the base guard, while Cython/pxd one-argument declarations are
unchanged. The defaulted second bool changes `Field`/`SelectedField`/
`SelectedPoints` arity (default uses mangle as `Field<M, true>`,
`SelectedField<M, true>`, and `SelectedPoints<M, true>`) but not their
layouts, so a full qlat/Cython rebuild and dependent C++ example rebuild are
required.

## Functions

### Get data and read-only views

The mutable accessors keep their `Vector` return:

```c++
template <typename M>
qacc Vector<M> get_data(const Field<M>& f);

template <typename M>
Vector<M> get_data(const SelectedField<M>& sf);
```

The read-only family returns `ConstVector` (C++-only, no Cython/pxd exposure):

```c++
template <typename M>
qacc ConstVector<M> get_data_const(const Field<M>& f);

template <typename M>
ConstVector<M> get_data_const(const SelectedField<M>& sf);
```

`Vector<M>` and `ConstVector<M>` are public constrained derived classes over
`VectorGeneric<M>`/`ConstVectorGeneric<M>` and are both 16-byte views;
`Array<M, N>` and `ConstArray<M, N>` are pointer-sized fixed-`N` views over
the access-only `ArrayGeneric`/`ConstArrayGeneric` (see "Data containers").
`Vector::as_const()` returns `ConstVector` and `Array::as_const()` returns
the new `ConstArray`; `ConstArray(const Array<M, N>&)` and
`ConstVector(const Vector<M>&)` are one-way, with no reverse conversion.
`ConstVector`/`ConstArray` are `IsDataVectorType` specializations (10 total,
including them), so `IsGetDataType` derives true, but no new
`get_data`/`get_data_const` overloads were added. Read-only accessors
`get_elems_const` (all four Field /
FieldM / SelectedField / SelectedPoints definitions), `LatDataT<T>`'s
`lat_data_get_const`, and the 19 `get_data_const` overloads return
`ConstVector`. The 19 overloads cover: scalar, qlat and `std::array` arrays,
`std::vector`, `Vector`, `Array`, `Handle`, `ConstHandle`, the `Vector` +
`Long size` form, `std::string` -> `ConstVector<char>`, `DataView` -> raw-byte
`ConstVector<Char>`, a `LatDataT<T>` element-typed view, `qlat::vector`, `box`,
`SelectedPoints`, `Field`, `SelectedField`, `DistData` and `vector_gpu`. The 19 mutable
`get_data` overloads are unchanged; mutable `get_elems` returns `Vector` and
read-only `get_elems_const` returns `ConstVector`; `Field` signatures are
unchanged, and all write paths keep using `get_data`;
`get_data_size` uses `get_data_const`. `qnorm_double(ConstVector,ConstVector)`
and the `crc32`/`crc32_par` ConstVector overloads support read-only callers.
Write callers that still obtain `get_data` through a helper boundary or that
keep a pre-existing const leak are limited to the two read-only helper locals
and the existing `get_data_char`/`get_data_as`/`get_data_one_elem`/GPU-pointer
sites documented in `tmp/get-data-const-impl-state.md`.

For a ``qlat_utils`` `DataView`, include `<qlat-utils/utils.h>` and use the
raw-byte overloads (also on `DataView`):

```c++
Vector<Char> get_data(const DataView& view);
ConstVector<Char> get_data_const(const DataView& view);
```

`utils.h` includes `data-view.h` and declares the overloads; their out-of-line
definitions are in `qlat-utils/qlat_utils/lib/utils.cpp` next to the
`std::string` overloads. `data-view.h` itself remains standalone with no
`get_data`/`get_data_const`. These are non-template raw-byte overloads with no
element-type parameter. They read `view.data` and validate the
dtype/itemsize/non-null pointer/byte-count limits; an empty view returns an
empty `Vector<Char>`/`ConstVector<Char>`, and invalid metadata throws untagged
`std::invalid_argument` with a `get_data(DataView)`/`get_data_const(DataView)`
message.

### Set zero

```c++
template <typename M>
void set_zero(SelectedField<M>& sf);
```

### Qnorm

Usually should return the sum of element-wise square as a single double precision number.

If two arguments are given, will view the two arguments as vector of real numbers and return the inner product of two arguments as a single double precision number.

```c++
template <typename M>
double qnorm(const Field<M>& f);

template <typename M>
double qnorm(const SelectedField<M>& sf);
```

`qnorm_double` should type cast to interpret the data as double precision numbers.

```c++
template <typename M>
double qnorm_double(const Field<M>& f1, const Field<M>& f2);

template <typename M>
RealD qnorm_double(const ConstVector<M>& v1, const ConstVector<M>& v2);
```

LatData's public `qnorm` is approximate-only: `qlat::qnorm(const
LatData&)` returns `RealD` using a double accumulator for all six dtypes, and
Python `LatData.qnorm()` always returns float. The old LatData
`qnorm_double`/`qnorm_int_limbs`/`qnorm_int_decimal` helpers (including the
former exact integer qnorm) are removed; the `Vector`/`Field`/`ConstVector`
`qnorm_double` helpers above remain separate.

`qnorm_field(f, f1)` should set the field `f` to be the qnorm of each site of the field `f1`.

```c++
template <typename M>
void qnorm_field(FieldM<double, 1>& f, const Field<M>& f1)
```

### Qswap

```c++
template <typename M>
void qswap(Field<M>& f1, Field<M>& f2);

template <typename M>
void qswap(SelectedField<M>& f1, SelectedField<M>& f2);
```

### Field Selection

```c++
inline void add_field_selection(FieldM<int64_t, 1>& f_rank,
                                const PointSelection& psel,
                                const long rank_psel = 1024L * 1024L * 1024L *
                                                       1024L * 1024L);
// add psel points to f_rank. (only lower rank if already selected)

inline void mk_field_selection(FieldM<int64_t, 1>& f_rank,
                               const Coordinate& total_site,
                               const int64_t val = 0);
// select everything with val
// default val = 0 ; means selection everything
// val = -1 deselection everything

inline void mk_field_selection(FieldM<int64_t, 1>& f_rank,
                               const Coordinate& total_site,
                               const std::vector<Coordinate>& xgs,
                               const long rank_xgs = 1024L * 1024L * 1024L *
                                                     1024L * 1024L);

inline void select_rank_range(FieldM<int64_t, 1>& f_rank,
                              const long rank_start = 0,
                              const long rank_stop = -1);
// keep rank info if rank_start <= rank and (rank < rank_stop or rank_stop == -1)
// otherwise rank = -1
// default parameter does not change selection
// but will erase the rank information for points not selected (rank = -1)

inline void select_t_range(FieldM<int64_t, 1>& f_rank, const long t_start = 0,
                           const long t_stop = -1);
// keep rank info if t_start <= t and (t < t_stop or t_stop == -1)
// otherwise rank = -1
// default parameter does not change selection
// but will erase the rank information for points not selected (rank = -1)

inline void set_n_per_tslice(FieldM<int64_t, 1>& f_rank,
                             const long n_per_tslice);
// will erase the rank information for points not selected (rank = -1)
//
// if n_per_tslice == -1 then all points are selected regardless of rank
// (if a point was not selected before (rank < 0), then rank will be set to be
// rank = spatial_vol).
//
// otherwise: n_per_tslice is not enforced but only serve as an limit for f_rank
//
// 0 <= rank < n_per_tslice
//
// if point is not selected, rank = -1

inline void update_field_selection(FieldSelection& fsel);
// update fsel based only on f_rank
// do not touch n_per_tslice and prob at all

inline void update_field_selection(FieldSelection& fsel,
                                   const long n_per_tslice_);
// only adjust parameter, do not change contents

inline void set_field_selection(FieldSelection& fsel,
                                const FieldM<int64_t, 1>& f_rank,
                                const long n_per_tslice_ = 0,
                                const bool is_limit_on_rank = false);
// call set_n_per_tslice if is_limit_on_rank = true
// otherwise will strictly follow f_rank without constraint of n_per_tslice

inline void set_field_selection(FieldSelection& fsel,
                                const Coordinate& total_site);
// select everything with rank = 0

inline bool is_matching_fsel(const FieldSelection& fsel1,
                             const FieldSelection& fsel2);
// only check selection, does not check rank or parameter

inline PointSelection psel_from_fsel(const FieldSelection& fsel);
```

### Selected Field

```c++
template <typename M>
bool is_consistent(const SelectedField<M>& sf, const FieldSelection& fsel);

inline void set_selected_gindex(SelectedField<long>& sfgi,
                                const FieldSelection& fsel);

template <typename M>
void only_keep_selected_points(Field<M>& f, const FieldSelection& fsel);

template <typename M>
void set_selected_field(SelectedField<M>& sf, const Field<M>& f,
                        const FieldSelection& fsel);

template <typename M>
void set_selected_field(SelectedField<M>& sf, const SelectedField<M>& sf0,
                        const FieldSelection& fsel, const FieldSelection& fsel0);
// Does not clear sf's original value if not assigned

template <typename M>
void set_selected_points(SelectedPoints<M>& sp, const SelectedField<M>& sf,
                         const PointSelection& psel, const FieldSelection& fsel);

template <typename M>
void set_field_selected(Field<M>& f, const SelectedField<M>& sf,
                        const FieldSelection& fsel,
                        const bool is_keeping_data = false);

template <typename M>
void acc_field(Field<M>& f, const Complex& coef, const SelectedField<M>& sf,
               const FieldSelection& fsel);
// f can be empty

template <typename M>
void acc_field(Field<M>& f, const SelectedField<M>& sf,
               const FieldSelection& fsel)
// f can be empty

template <typename M>
std::vector<M> field_sum_tslice(const SelectedField<M>& sf,
                                const FieldSelection& fsel);
// length = t_size * multiplicity

template <typename M>
void field_glb_sum_tslice_double(SelectedPoints<M>& sp,
                                 const SelectedField<M>& sf,
                                 const FieldSelection& fsel);

template <typename M>
void field_glb_sum_tslice_long(SelectedPoints<M>& sp,
                               const SelectedField<M>& sf,
                               const FieldSelection& fsel);
```

### SelectedPoints

`SelectedPoints` has a defaulted forward declaration and a no-default
definition guard:

```c++
template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct SelectedPoints;

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value)>
struct SelectedPoints {
  // ...
};
```

The selected-points functions keep their existing unguarded free-function
templates:

```c++
template <typename M>
void acc_field(Field<M>& f, const SelectedPoints<M>& sp, const Geometry& geo_,
               const PointSelection& psel)
```

### Fields IO

```c++
inline ShuffledBitSet mk_shuffled_bitset(const FieldSelection& fsel,
                                         const Coordinate& new_size_node);
```

```c++
struct ShuffledFieldsWriter {
  ShuffledFieldsWriter() { init(); }
  ShuffledFieldsWriter(const std::string& path_,
                       const Coordinate& new_size_node_,
                       const bool is_append = false);
  ~ShuffledFieldsWriter() { close(); }
  void init();
  void init(const std::string& path_, const Coordinate& new_size_node_,
            const bool is_append = false);
  void close();
};

struct ShuffledFieldsReader {
  ShuffledFieldsReader();
  ShuffledFieldsReader(const std::string& path_,
                       const Coordinate& new_size_node_ = Coordinate());
  void init();
  void init(const std::string& path_,
            const Coordinate& new_size_node_ = Coordinate());
};
```

```c++
template <typename M>
long write(ShuffledFieldsWriter& sfw, const std::string& fn,
           const Field<M>& field);

template <typename M>
long write(ShuffledFieldsWriter& sfw, const std::string& fn,
           const SelectedField<M>& sf, const ShuffledBitSet& sbs);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn, Field<M>& field);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn,
          SelectedField<M>& sf, FieldSelection& fsel);

template <typename M>
long read(ShuffledFieldsReader& sfr, const std::string& fn,
          const ShuffledBitSet& sbs, SelectedField<M>& sf);
// interface function
// sbs must match the actual data
// (code will verify & will fail if not match)

template <typename M>
long read_field(Field<M>& field, const std::string& path, const std::string& fn);

template <typename M>
long read_field(SelectedField<M>& sf, const std::string& path, const std::string& fn, const ShuffledBitSet& sbs);

template <typename M>
long write_float_from_double(ShuffledFieldsWriter& sfw, const std::string& fn,
                             const Field<M>& field);

template <typename M>
long write_float_from_double(ShuffledFieldsWriter& sfw, const std::string& fn,
                             const SelectedField<M>& sf, const ShuffledBitSet& sbs);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            Field<M>& field);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            SelectedField<M>& sf, FieldSelection& fsel);

template <typename M>
long read_double_from_float(ShuffledFieldsReader& sfr, const std::string& fn,
                            const ShuffledBitSet& sbs, SelectedField<M>& sf);

template <typename M>
long read_field_double_from_float(Field<M>& field, const std::string& path,
                                  const std::string& fn);

template <typename M>
long read_field_double_from_float(SelectedField<M>& sf,
                                  const std::string& path,
                                  const std::string& fn,
                                  const ShuffledBitSet& sbs);
```

```c++
inline long flush(ShuffledFieldsWriter& sfw);

inline bool does_file_exist_sync_node(ShuffledFieldsReader& sfr,
                                      const std::string& fn);

inline bool check_file_sync_node(ShuffledFieldsReader& sfr,
                                 const std::string& fn,
                                 std::vector<long>& final_offsets);
// set final_offsets to be the files position after loading the data ``fn'' (zero if failed for that file)
// return if data is loaded successfully

inline std::vector<std::string> list_fields(ShuffledFieldsReader& sfr);

inline std::vector<std::string> properly_truncate_fields_sync_node(
    const std::string& path, const bool is_check_all = false,
    const bool is_only_check = false,
    const Coordinate& new_size_node = Coordinate());
// return available fns
```

### Field shuffle

```c++
template <typename M>
void shuffle_field(std::vector<Field<M> >& fs, const Field<M>& f,
                   const Coordinate& new_size_node);

template <typename M>
void shuffle_field_back(Field<M>& f, const std::vector<Field<M> >& fs,
                        const Coordinate& new_size_node);
```

```c++
inline ShufflePlan make_shuffle_plan(std::vector<FieldSelection>& fsels,
                                     const FieldSelection& fsel,
                                     const Coordinate& new_size_node);
```

```c++
template <typename M>
void shuffle_field(std::vector<Field<M> >& fs, const Field<M>& f,
                   const ShufflePlan& sp);

template <typename M>
void shuffle_field_back(Field<M>& f, const std::vector<Field<M> >& fs,
                        const ShufflePlan& sp);
// f needs to have correct size

template <typename M>
void shuffle_field(std::vector<SelectedField<M> >& fs,
                   const SelectedField<M>& f, const ShufflePlan& sp);

template <typename M>
void shuffle_field_back(SelectedField<M>& f,
                        const std::vector<SelectedField<M> >& fs,
                        const ShufflePlan& sp);
// f needs to have correct size

template <typename M>
void shuffle_field(SelectedField<M>& sf, const SelectedField<M>& sf0,
                   const ShufflePlan& sp)

template <typename M>
void shuffle_field_back(SelectedField<M>& sf, const SelectedField<M>& sf0,
                        const ShufflePlan& sp)
// sf can be empty
```

```c++
template <typename M>
void reflect_field(Field<M>& f)

template <typename M>
void field_shift(Field<M>& f, const Field<M>& f1, const Coordinate& shift)

template <typename M>
void field_shift(SelectedField<M>& sf, FieldSelection& fsel,
                 const SelectedField<M>& sf0, const FieldSelection& fsel0,
                 const Coordinate& shift, const bool is_reflect = false)
// sf{gindex_s} = sf0{gindex}
// xg_s <=> gindex_s
// xg <=> gindex
// xg_s = mod(xg + shift, total_site)
```

## PyConvert

```c++
template <typename T>
T py_convert_data(PyObject* in)
// interface
// examples:
// py_convert_data<int>(in)
// py_convert_data<long>(in)
// py_convert_data<double>(in)
// py_convert_data<Complex>(in)
// py_convert_data<bool>(in)
// py_convert_data<std::string>(in)
// py_convert_data<Coordinate>(in)
// py_convert_data<CoordinateD>(in)
// py_convert_data<std::vector<M> >(in)

template <typename T>
T py_convert_data(PyObject* in, const std::string& attr)
// interface
// py_convert_data<std::string>(in, "ctype")

inline std::string py_get_ctype(PyObject* in)
// interface
```

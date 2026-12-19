#pragma once

#include <qlat-utils/array.h>
#include <qlat-utils/qacc.h>
#include <qlat-utils/qassert.h>
#include <qlat-utils/timer.h>
#include <qlat-utils/type-traits.h>

#include <cinttypes>

namespace qlat
{  //

template <typename M>
struct API HandleGeneric {
  mutable M* p;
  //
  qacc HandleGeneric() { init(); }
  qacc HandleGeneric(M& obj) { init(obj); }
  //
  qacc void init() { p = NULL; }
  qacc void init(M& obj) { p = &obj; }
  qacc void init(HandleGeneric<M>& h) { p = h.p; }
  //
  qacc bool null() const { return p == NULL; }
  //
  qacc const M& operator()() const
  {
    qassert(NULL != p);
    return *p;
  }
  qacc M& operator()()
  {
    qassert(NULL != p);
    return *p;
  }
  //
  qacc const M& val() const
  {
    qassert(NULL != p);
    return *p;
  }
  qacc M& val()
  {
    qassert(NULL != p);
    return *p;
  }
  //
  qacc M& cast_const() const
  {
    qassert(NULL != p);
    return *p;
  }
};

template <typename M>
struct API ConstHandleGeneric {
  mutable const M* p;
  //
  qacc ConstHandleGeneric() { init(); }
  qacc ConstHandleGeneric(const M& obj) { init(obj); }
  qacc explicit ConstHandleGeneric(const HandleGeneric<M>& h) { init(h()); }
  //
  qacc void init() { p = NULL; }
  qacc void init(const M& obj) { p = &obj; }
  //
  qacc bool null() const { return p == NULL; }
  //
  qacc const M& operator()() const
  {
    qassert(NULL != p);
    return *p;
  }
  //
  qacc const M& val() const
  {
    qassert(NULL != p);
    return *p;
  }
};

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Handle : HandleGeneric<M> {
  using Base = HandleGeneric<M>;
  using Base::Base;
  Handle() = default;
  Handle(const Handle&) = default;
  Handle(Handle&&) noexcept = default;
  Handle& operator=(const Handle&) = default;
  Handle& operator=(Handle&&) noexcept = default;
  qacc explicit Handle(const Base& h) : Base(h) {}
};

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstHandle : ConstHandleGeneric<M> {
  using Base = ConstHandleGeneric<M>;
  using Base::Base;
  ConstHandle() = default;
  ConstHandle(const ConstHandle&) = default;
  ConstHandle(ConstHandle&&) noexcept = default;
  ConstHandle& operator=(const ConstHandle&) = default;
  ConstHandle& operator=(ConstHandle&&) noexcept = default;
  qacc ConstHandle(const Handle<M>& h) : Base(h()) {}
  qacc explicit ConstHandle(const Base& h) : Base(h) {}
};

template <typename M>
struct API ConstVectorGeneric;

template <typename M>
struct API VectorGeneric {
  mutable M* p;
  Long n;
  //
  qacc VectorGeneric()
  {
    p = NULL;
    n = 0;
  }
  qacc VectorGeneric(const VectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    p = vec.p;
    n = vec.n;
  }
  template <std::size_t N>
  qacc VectorGeneric(const array<M, N>& arr)
  {
    p = (M*)arr.data();
    n = arr.size();
  }
  VectorGeneric(const std::vector<M>& vec)
  {
    p = (M*)vec.data();
    n = vec.size();
  }
  qacc VectorGeneric(const M* p_, const Long n_)
  {
    p = (M*)p_;
    n = n_;
  }
  qacc VectorGeneric(const M& x)
  {
    p = (M*)&x;
    n = 1;
  }
  //
  template <typename N>
  qacc void set_cast(const VectorGeneric<N>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
      p = NULL;
      n = 0;
    } else {
      Long total_size = vec.n * sizeof(N);
      p = (M*)vec.p;
      n = total_size / (Long)sizeof(M);
      qassert(n * (Long)sizeof(M) == total_size);
    }
  }
  //
  qacc const M& operator[](const Long i) const
  {
    qassert_info(0 <= i && i < n, {
      std::printf("Vector::operator[]: i=%" PRId64 " n=%" PRId64, i, n);
    });
    return p[i];
  }
  qacc M& operator[](const Long i)
  {
    qassert(0 <= i && i < n);
    return p[i];
  }
  //
  qacc M* data() { return p; }
  qacc const M* data() const { return p; }
  //
  qacc Long size() const { return n; }
  //
  qacc Long data_size() const { return n * sizeof(M); }
  //
  qacc ConstVectorGeneric<M> as_const() const;
  //
  qacc VectorGeneric<M>& operator=(const VectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    n = vec.n;
    p = vec.p;
    return *this;
  }
};

template <typename M>
struct API ConstVectorGeneric {
  const M* p;
  Long n;
  //
  qacc ConstVectorGeneric()
  {
    p = NULL;
    n = 0;
  }
  qacc ConstVectorGeneric(const ConstVectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    p = vec.p;
    n = vec.n;
  }
  qacc ConstVectorGeneric(const M* p_, const Long n_)
  {
    p = p_;
    n = n_;
  }
  qacc explicit ConstVectorGeneric(const VectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    p = vec.p;
    n = vec.n;
  }
  //
  qacc const M& operator[](const Long i) const
  {
    qassert(0 <= i && i < n);
    return p[i];
  }
  //
  qacc const M* data() const { return p; }
  //
  qacc Long size() const { return n; }
  //
  qacc Long data_size() const { return n * sizeof(M); }
  //
  qacc ConstVectorGeneric<M> as_const() const { return *this; }
  //
  qacc ConstVectorGeneric<M>& operator=(const ConstVectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    p = vec.p;
    n = vec.n;
    return *this;
  }
  qacc ConstVectorGeneric<M>& operator=(const VectorGeneric<M>& vec)
  {
    if (vec.p == NULL) {
      qassert(vec.n == 0);
    }
    p = vec.p;
    n = vec.n;
    return *this;
  }
};

template <typename M>
qacc ConstVectorGeneric<M> VectorGeneric<M>::as_const() const
{
  return ConstVectorGeneric<M>(*this);
}

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstVector;

template <typename M, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Vector : VectorGeneric<M> {
  using Base = VectorGeneric<M>;
  using Base::Base;
  Vector() = default;
  Vector(const Vector&) = default;
  Vector(Vector&&) noexcept = default;
  Vector& operator=(const Vector&) = default;
  Vector& operator=(Vector&&) noexcept = default;
  qacc explicit Vector(const Base& vec) : Base(vec) {}
  qacc ConstVector<M> as_const() const;
};

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstVector : ConstVectorGeneric<M> {
  using Base = ConstVectorGeneric<M>;
  using Base::Base;
  ConstVector() = default;
  ConstVector(const ConstVector&) = default;
  ConstVector(ConstVector&&) noexcept = default;
  ConstVector& operator=(const ConstVector&) = default;
  ConstVector& operator=(ConstVector&&) noexcept = default;
  qacc ConstVector(const Vector<M>& vec) : Base(vec) {}
  qacc explicit ConstVector(const Base& vec) : Base(vec) {}
  qacc ConstVector& operator=(const Vector<M>& vec)
  {
    Base::operator=(vec);
    return *this;
  }
  qacc ConstVector<M> as_const() const { return *this; }
};

template <typename M, QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
qacc ConstVector<M> Vector<M, B>::as_const() const
{
  return ConstVector<M>(*this);
}

template <typename M, std::size_t N>
struct API ConstArrayGeneric;

template <typename M, std::size_t N>
struct API ArrayGeneric {
  mutable M* p;
  //
  qacc ArrayGeneric() { p = NULL; }
  qacc ArrayGeneric(const ArrayGeneric<M, N>& arr) { p = arr.p; }
  qacc explicit ArrayGeneric(const VectorGeneric<M>& vec)
  {
    qassert(N == vec.size());
    p = vec.p;
  }
  qacc ArrayGeneric(const array<M, N>& arr) { p = (M*)arr.data(); }
  qacc ArrayGeneric(const M* p_) { p = (M*)p_; }
  qacc ArrayGeneric(const M& x)
  {
    qassert(N == 1);
    p = (M*)&x;
  }
  //
  qacc const M& operator[](Long i) const
  {
    qassert(0 <= i && i < (Long)N);
    return p[i];
  }
  qacc M& operator[](Long i)
  {
    qassert(0 <= i && i < (Long)N);
    return p[i];
  }
  //
  qacc M* data() { return p; }
  qacc const M* data() const { return p; }
  //
  qacc Long size() const { return (Long)N; }
  //
  qacc Long data_size() const { return (Long)N * sizeof(M); }
  //
  qacc ConstArrayGeneric<M, N> as_const() const;
  //
  qacc ArrayGeneric<M, N>& operator=(const ArrayGeneric<M, N>& v)
  {
    p = v.p;
    return *this;
  }
  qacc ArrayGeneric<M, N>& operator=(const VectorGeneric<M>& v)
  {
    qassert(N == v.size());
    p = v.p;
    return *this;
  }
};

template <typename M, std::size_t N>
struct API ConstArrayGeneric {
  const M* p;
  //
  qacc ConstArrayGeneric() { p = NULL; }
  qacc ConstArrayGeneric(const ConstArrayGeneric<M, N>& arr) { p = arr.p; }
  qacc explicit ConstArrayGeneric(const ArrayGeneric<M, N>& arr) { p = arr.p; }
  qacc explicit ConstArrayGeneric(const VectorGeneric<M>& vec)
  {
    qassert(N == vec.size());
    p = vec.p;
  }
  qacc ConstArrayGeneric(const array<M, N>& arr) { p = arr.data(); }
  qacc ConstArrayGeneric(const M* p_) { p = p_; }
  qacc ConstArrayGeneric(const M& x)
  {
    qassert(N == 1);
    p = &x;
  }
  //
  qacc const M& operator[](Long i) const
  {
    qassert(0 <= i && i < (Long)N);
    return p[i];
  }
  //
  qacc const M* data() const { return p; }
  //
  qacc Long size() const { return (Long)N; }
  //
  qacc Long data_size() const { return (Long)N * sizeof(M); }
  //
  qacc ConstArrayGeneric<M, N> as_const() const { return *this; }
  //
  qacc ConstArrayGeneric<M, N>& operator=(const ConstArrayGeneric<M, N>& v)
  {
    p = v.p;
    return *this;
  }
  qacc ConstArrayGeneric<M, N>& operator=(const ArrayGeneric<M, N>& v)
  {
    p = v.p;
    return *this;
  }
  qacc ConstArrayGeneric<M, N>& operator=(const VectorGeneric<M>& v)
  {
    qassert(N == v.size());
    p = v.p;
    return *this;
  }
};

template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API ConstArray;

template <typename M, std::size_t N, QLAT_ENABLE_IF(IsDataValueType<M>::value)>
struct API Array : ArrayGeneric<M, N> {
  using Base = ArrayGeneric<M, N>;
  using Base::Base;
  Array() = default;
  Array(const Array&) = default;
  Array(Array&&) noexcept = default;
  Array& operator=(const Array&) = default;
  Array& operator=(Array&&) noexcept = default;
  qacc explicit Array(const Base& arr) : Base(arr) {}
  qacc Array(const Vector<M>& vec) : Base(vec) {}
  qacc Array& operator=(const Vector<M>& vec)
  {
    Base::operator=(vec);
    return *this;
  }
  qacc ConstArray<M, N> as_const() const;
};

template <typename M, std::size_t N,
          QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
struct API ConstArray : ConstArrayGeneric<M, N> {
  using Base = ConstArrayGeneric<M, N>;
  using Base::Base;
  ConstArray() = default;
  ConstArray(const ConstArray&) = default;
  ConstArray(ConstArray&&) noexcept = default;
  ConstArray& operator=(const ConstArray&) = default;
  ConstArray& operator=(ConstArray&&) noexcept = default;
  qacc explicit ConstArray(const Base& arr) : Base(arr) {}
  qacc ConstArray(const Array<M, N>& arr) : Base(arr) {}
  qacc ConstArray& operator=(const Array<M, N>& arr)
  {
    Base::operator=(arr);
    return *this;
  }
  qacc ConstArray<M, N> as_const() const { return *this; }
};

template <typename M, std::size_t N,
          QLAT_ENABLE_IF_ND(IsDataValueType<M>::value) B>
qacc ConstArray<M, N> Array<M, N, B>::as_const() const
{
  return ConstArray<M, N>(*this);
}

template <typename M, std::size_t N>
qacc ConstArrayGeneric<M, N> ArrayGeneric<M, N>::as_const() const
{
  return ConstArrayGeneric<M, N>(*this);
}

}  // namespace qlat

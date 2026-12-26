/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_tensor - tensor of an arbitrary rank.
 */

#ifndef __ZM_TENSOR_H__
#define __ZM_TENSOR_H__

#include <zm/zm.h>

/* ********************************************************** */
/* tensor
 * ********************************************************** */

/*! \struct zTensorStruct and zTensor
 * \brief tensor of real numbers of an arbitrary rank.
 *
 * A tensor is an array of an arbitrary rank defined by ZEDA_DEF_ARRAY_N_CLASS(), which has the size
 * of each axis \a size, the capacity of each axis \a capacity and the distance between adjacent
 * elements along each axis \a stride, all of which are arrays of \a rank integers.
 * Elements are stored in the row-major order, namely, the last axis is contiguous (the stride of the
 * last axis is one) unless the tensor borrows the buffer of another tensor.
 * The strides of a tensor allocated by zTensorAlloc() are determined from the capacities, so that the
 * size of each axis can be increased up to the capacity without moving the other elements.
 * A tensor of rank 0 has one element.
 *
 * The sizes, the capacities and the strides are always allocated by the tensor itself, even if the
 * buffer is borrowed (see zTensorAssign()). Hence, a tensor structure prepared by the user has to be
 * initialized by zTensorInit() in advance, and destroyed by zTensorDestroy() after use.
 *
 * In C++, zTensorStruct(rank, size) allocates a tensor, zTensorStruct(rank, size, stride, buf) makes
 * a tensor borrow a buffer, and the destructor frees it. They throw std::invalid_argument if the rank
 * or a size is negative, and std::bad_alloc if they fail to allocate memory.
 * A tensor allocated by zTensorAlloc() can be deleted by delete, and one allocated by new can be freed
 * by zTensorFree().
 *
 * In C++, the following operators are available for zTensorStruct (not for zTensor, which is a pointer):
 *  - unary -, binary + and -, and * and / by a scalar value, which return a new tensor.
 *  - +=, -=, and *= and /= by a scalar value, which directly modify the left-hand side.
 *  - == and !=, which check if two tensors exactly match (see zTensorMatch()).
 * They throw zm::size_mismatch if the sizes of two tensors do not match, zm::zero_division if divided
 * by zero, and std::bad_alloc if they fail to allocate memory.
 * Since a binary operator allocates a new tensor for the result, compound assignments such as
 * t += a are faster than t = t + a.
 *
 * An assignment t = a works as follows. If t is empty (e.g. zTensorStruct t;), t takes over the
 * result if a is a temporary result of an operation, or t is allocated and a is copied to it
 * otherwise. If t has a buffer, whether it is allocated or borrowed, a is copied to it, where
 * zm::size_mismatch is thrown if the sizes of t and a do not match.
 * The copy constructor is not available, while a temporary result can initialize a tensor
 * (e.g. zTensorStruct t = a + b;).
 *
 * In C++, zTensorStruct also has methods corresponding to the functions below, in which the tensor
 * itself is the tensor to be updated, e.g. t.zero(), t.select( src, axis, pos ), t.cat( k, src )
 * (t += k src), t.mulElem( src ) (element-wise product of t and src) and t.dot( src ). The methods
 * that return a tensor return a pointer to itself (zTensor), or the null pointer if they fail.
 * clone() returns a newly allocated tensor.
 * allocList() allocates the tensor itself with the sizes of the axes listed as arguments, where the rank
 * is the number of them, e.g. t.allocList( 2, 3, 5 ) for zTensorAllocList( 3, 2, 3, 5 ).
 * fscan() reads a tensor from a file in the same way with zTensorFScan(), and replaces the tensor
 * with it. If it fails, the tensor is not changed and the null pointer is returned.
 * Static methods zTensorStruct::fromZTK() and zTensorStruct::freadZBD() return a newly allocated
 * tensor in the same way with zTensorFromZTK() and zTensorFReadZBD(), which can be deleted by delete.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_N_CLASS( _zTensorStruct, double );
struct zTensorStruct;
typedef zTensorStruct *zTensor;
struct zTensorStruct : public _zTensorStruct {
  zTensorStruct() {}
  zTensorStruct(int _rank, const int _size[]);
  zTensorStruct(int _rank, const int _size[], const int _stride[], double *_buf);
  zTensorStruct(zTensorStruct &&src) noexcept { src.moveto( *this ); }
  ~zTensorStruct() {}
  static void *operator new(size_t size);
  static void *operator new(size_t size, void *ptr) noexcept;
  static void operator delete(void *ptr) noexcept;
  static void operator delete(void *ptr, void *place) noexcept;
  zTensorStruct &operator=(const zTensorStruct &src);
  zTensorStruct &operator=(zTensorStruct &&src);
  zTensorStruct &operator+=(const zTensorStruct &t);
  zTensorStruct &operator-=(const zTensorStruct &t);
  zTensorStruct &operator*=(double k);
  zTensorStruct &operator/=(double k);
  zTensor init();
  zTensor alloc(int _rank, const int _size[], const int _capacity[]=NULL);
  template<typename... Args> zTensor allocList(Args... args);
  zTensor assign(int _rank, const int _size[], const int _stride[], double *_buf);
  zTensor assignContiguous(int _rank, const int _size[], double *_buf);
  zTensor select(const zTensorStruct *src, int axis, int pos);
  zTensor select(const zTensorStruct &src, int axis, int pos);
  zTensor slice(const zTensorStruct *src, int axis, int start, int len);
  zTensor slice(const zTensorStruct &src, int axis, int start, int len);
  zVec toVec(zVec v) const;
  zMat toMat(zMat m) const;
  zTensor zero();
  zTensor setAll(double val);
  zTensor randUniform(double min, double max);
  zTensor copy(zTensorStruct *dest) const;
  zTensor copy(zTensorStruct &dest) const;
  zTensor clone() const;
  zTensor mulElem(const zTensorStruct &t);
  zTensor cat(double k, const zTensorStruct &t);
  double dot(const zTensorStruct &t) const;
  double sqrSum() const;
  double absMax() const;
  bool equal(const zTensorStruct &t, double tol=zTOL) const;
  bool insert(int axis, int pos, int n, double val);
  bool _delete(int axis, int pos, int n);
  bool reserve(int axis, int _capacity);
  bool shrink();
  static zTensor fromZTK(ZTK *ztk);
  zTensor copyFromZTK(ZTK *ztk);
  zTensor fscan(FILE *fp=stdin);
  void fprint(FILE *fp=stdout) const;
  bool fwriteZBD(zBinFile *bf) const;
  static zTensor freadZBD(zBinFile *bf);
  zTensor copyFReadZBD(zBinFile *bf);
};
#else
ZEDA_DEF_ARRAY_N_CLASS( zTensorStruct, double );
typedef zTensorStruct *zTensor;
#endif /* __cplusplus */

__BEGIN_DECLS

#define zTensorRank(t)         zArrayNRank(t)
#define zTensorSize(t,i)       zArrayNSize(t,i)
#define zTensorCapacity(t,i)   zArrayNCapacity(t,i)
#define zTensorStride(t,i)     zArrayNStride(t,i)
#define zTensorBufNC(t)        zArrayNBuf(t)

/*! \brief check if a tensor allocates its buffer by itself or borrows it. */
#define zTensorIsAllocated(t)  zArrayNIsAllocated(t)
#define zTensorIsBorrowed(t)   zArrayNIsBorrowed(t)

/*! \brief the number of elements that can be added along an axis without reallocation. */
#define zTensorCapacityLeft(t,axis) zArrayNCapacityLeft(t,axis)

/*! \brief initialize and destroy a tensor structure.
 *
 * zTensorInit() initializes a tensor structure \a t prepared by the user to be empty.
 * zTensorDestroy() frees the sizes, the capacities and the strides of \a t, and also the buffer if
 * it is allocated by \a t itself. \a t becomes empty. The structure \a t itself is not freed.
 */
#define zTensorInit(t)         zArrayNInit(t)
#define zTensorDestroy(t)      zArrayNFree(t)

/*! \brief allocate and free a tensor.
 *
 * zTensorAlloc() allocates a tensor of rank \a rank, the sizes of whose axes are given by an array
 * \a size. The capacity of each axis is the same with the size.
 * zTensorAllocCapacity() allocates a tensor of rank \a rank, the sizes of whose axes are given by
 * \a size, and the capacities of whose axes are given by \a capacity. If \a capacity is the null
 * pointer, the capacities are the same with the sizes. A capacity smaller than the size is replaced
 * with the size.
 * zTensorAllocList() allocates a tensor of rank \a rank, the sizes of whose axes are given by the
 * following variable arguments of int type.
 * All elements of the allocated tensor are zero.
 *
 * zTensorFree() destroys a tensor \a t, and frees \a t itself. It can be applied to a tensor that
 * borrows a buffer if the structure is allocated by zAlloc() (or new in C++).
 * \return
 * zTensorAlloc(), zTensorAllocCapacity() and zTensorAllocList() return a pointer to the newly
 * allocated tensor, or the null pointer if they fail.
 */
__ZM_EXPORT zTensor zTensorAlloc(int rank, const int size[]);
__ZM_EXPORT zTensor zTensorAllocCapacity(int rank, const int size[], const int capacity[]);
__ZM_EXPORT zTensor zTensorAllocList(int rank, ...);
__ZM_EXPORT void zTensorFree(zTensor t);

/*! \brief make a tensor borrow a buffer.
 *
 * zTensorAssign() makes a tensor \a t of rank \a rank borrow a buffer \a buf, the sizes and the
 * strides of whose axes are given by \a size and \a stride, respectively. \a size and \a stride
 * are copied to \a t.
 * zTensorAssignContiguous() does the same with zTensorAssign() for a buffer in which elements are
 * contiguously stored in the row-major order.
 * The previous contents of \a t are destroyed in advance.
 * A tensor that borrows a buffer has no extra capacity, and none of zTensorInsert(), zTensorDelete(),
 * zTensorReserve() and zTensorShrink() can be applied to it. The buffer is not freed by
 * zTensorDestroy() or zTensorFree().
 * \return
 * zTensorAssign() and zTensorAssignContiguous() return \a t, or the null pointer if they fail, in
 * which case \a t is empty.
 */
__ZM_EXPORT zTensor zTensorAssign(zTensor t, int rank, const int size[], const int stride[], double *buf);
__ZM_EXPORT zTensor zTensorAssignContiguous(zTensor t, int rank, const int size[], double *buf);

/*! \brief make a tensor borrow a part of another.
 *
 * zTensorSelect() makes a tensor \a view of rank one less than that of \a src borrow the sub-tensor
 * of \a src at \a pos along an axis \a axis.
 * zTensorSlice() makes a tensor \a view of the same rank with \a src borrow a range of \a len
 * sub-tensors of \a src from \a start along \a axis.
 * The previous contents of \a view are destroyed in advance. \a view has to differ from \a src.
 * \return
 * zTensorSelect() and zTensorSlice() return \a view, or the null pointer if the specified range is
 * invalid or they fail to allocate memory, in which case \a view is empty.
 */
__ZM_EXPORT zTensor zTensorSelect(const zTensorStruct *src, int axis, int pos, zTensor view);
__ZM_EXPORT zTensor zTensorSlice(const zTensorStruct *src, int axis, int start, int len, zTensor view);

/*! \brief the number of elements of a tensor (0 for an empty tensor). */
#define zTensorElemNum(t)      zArrayNElemNum(t)

/*! \brief check if the sizes of two tensors are the same. */
#define zTensorSizeIsEqual(t1,t2) zArrayNSizeIsEqual(t1,t2)

/*! \brief check if a tensor has given rank and sizes. */
#define zTensorSizeIs(t,rank,size) zArrayNSizeIs(t,rank,size)

/*! \brief pointer to an element of a tensor.
 *
 * zTensorElemPtr() returns a pointer to the element of a tensor \a t at an index \a idx, which is an
 * array of the same number of integers with the rank of \a t. If \a idx is out of the range, the
 * null pointer is returned. zTensorElemPtrNC() does not check the range.
 * zTensorElem1NC(), zTensorElem2NC() and zTensorElem3NC() are the elements of a tensor of rank 1,
 * 2 and 3, respectively, without checking the range.
 */
#define zTensorElemPtr(t,idx)   zArrayNElem(t,idx)
#define zTensorElemPtrNC(t,idx) zArrayNElemNC(t,idx)
#define zTensorElem1NC(t,i)     ( *zArrayNElem1NC(t,i) )
#define zTensorElem2NC(t,i,j)   ( *zArrayNElem2NC(t,i,j) )
#define zTensorElem3NC(t,i,j,k) ( *zArrayNElem3NC(t,i,j,k) )

/*! \brief rows of a tensor.
 *
 * A row of a tensor is a sequence of elements along the last axis, which is contiguous unless the
 * tensor borrows the buffer of another. A tensor of rank r has (the product of the sizes of the first
 * r-1 axes) rows.
 * zTensorRowNum() returns the number of rows of a tensor \a t (0 for an empty tensor).
 * zTensorRowLen() returns the size of the last axis of \a t (1 for a tensor of rank 0).
 * zTensorRowStride() returns the stride of the last axis of \a t (1 for a tensor of rank 0).
 * zTensorRowBufNC() returns a pointer to the first element of the \a i th row of \a t.
 */
#define zTensorRowNum(t)       zArrayNRowNum(t)
#define zTensorRowLen(t)       zArrayNRowLen(t)
#define zTensorRowStride(t)    zArrayNRowStride(t)
#define zTensorRowBufNC(t,i)   zArrayNRowBufNC(t,i)

/*! \brief view a tensor of rank 1 or 2 as a vector or a matrix.
 *
 * zTensorToVec() makes a vector \a v borrow the buffer of a tensor \a t of rank 1 whose elements are
 * contiguous.
 * zTensorToMat() makes a matrix \a m borrow the buffer of a tensor \a t of rank 2 whose last axis is
 * contiguous.
 * The column capacity of \a m is set for the stride of the first axis of \a t.
 * No element is copied, so that a change of an element of \a v or \a m is also a change of that of \a t.
 * The buffer is neither freed by zVecFree() and zMatFree() nor by the destructors in C++, and \a v and
 * \a m cannot be reallocated. They are valid only while the buffer of \a t exists.
 * \a v and \a m have to point to structures prepared by the user. If they already have their own buffers,
 * the buffers have to be freed in advance, since these functions do not free them.
 * \return
 * zTensorToVec() and zTensorToMat() return \a v and \a m, respectively, or the null pointer if \a t
 * cannot be viewed as a vector or a matrix.
 */
__ZM_EXPORT zVec zTensorToVec(const zTensorStruct *t, zVec v);
__ZM_EXPORT zMat zTensorToMat(const zTensorStruct *t, zMat m);

/*! \brief set elements of a tensor.
 *
 * zTensorZero() sets all elements of a tensor \a t for zero.
 * zTensorSetAll() sets all elements of \a t for \a val.
 * zTensorRandUniform() sets all elements of \a t for uniform random numbers in [\a min, \a max].
 * \return
 * They return \a t.
 */
__ZM_EXPORT zTensor zTensorZero(zTensor t);
__ZM_EXPORT zTensor zTensorSetAll(zTensor t, double val);
__ZM_EXPORT zTensor zTensorRandUniform(zTensor t, double min, double max);

/*! \brief copy and clone a tensor.
 *
 * zTensorCopy() copies elements of a tensor \a src to another tensor \a dest of the same sizes.
 * zTensorCopyNC() does the same without checking the sizes.
 * zTensorClone() allocates a new tensor of the same sizes and capacities with \a src (the capacities
 * are the same with the sizes if \a src borrows its buffer), and copies the elements.
 * \return
 * zTensorCopy() returns \a dest, or the null pointer if the sizes are different.
 * zTensorClone() returns a pointer to the newly allocated tensor, or the null pointer if it fails.
 */
__ZM_EXPORT zTensor zTensorCopyNC(const zTensorStruct *src, zTensor dest);
__ZM_EXPORT zTensor zTensorCopy(const zTensorStruct *src, zTensor dest);
__ZM_EXPORT zTensor zTensorClone(const zTensorStruct *src);

/*! \brief arithmetics of tensors.
 *
 * zTensorAdd(), zTensorSub() and zTensorMulElem() compute the element-wise sum, difference and
 * product of two tensors \a t1 and \a t2, and store the result to \a t.
 * zTensorMul() multiplies \a src by a scalar \a k, and stores the result to \a dest.
 * zTensorDiv() divides \a src by a scalar \a k, and stores the result to \a dest.
 * zTensorCat() computes \a t1 + \a k \a t2, and stores the result to \a t.
 * zTensorAddDRC(), zTensorSubDRC(), zTensorMulDRC(), zTensorDivDRC() and zTensorCatDRC() directly update
 * the first argument \a t as \a t += \a src, \a t -= \a src, \a t *= \a k, \a t /= \a k and
 * \a t += \a k \a src, respectively.
 * All tensors have to have the same sizes. \a t may be the same with \a t1 or \a t2.
 * zTensorDot() returns the sum of the element-wise products of \a t1 and \a t2.
 * zTensorSqrSum() returns the sum of squares of the elements of \a t.
 * zTensorAbsMax() returns the maximum absolute value of the elements of \a t.
 * \return
 * The functions that return a tensor return the updated tensor, or the null pointer if the sizes
 * are different. zTensorDiv() and zTensorDivDRC() also return the null pointer if \a k is zero.
 * zTensorDot() returns zero if the sizes are different.
 */
__ZM_EXPORT zTensor zTensorAdd(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorSub(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorMulElem(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorMul(const zTensorStruct *src, double k, zTensor dest);
__ZM_EXPORT zTensor zTensorDiv(const zTensorStruct *src, double k, zTensor dest);
__ZM_EXPORT zTensor zTensorCat(const zTensorStruct *t1, double k, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorAddDRC(zTensor t, const zTensorStruct *src);
__ZM_EXPORT zTensor zTensorSubDRC(zTensor t, const zTensorStruct *src);
__ZM_EXPORT zTensor zTensorMulDRC(zTensor t, double k);
__ZM_EXPORT zTensor zTensorDivDRC(zTensor t, double k);
__ZM_EXPORT zTensor zTensorCatDRC(zTensor t, double k, const zTensorStruct *src);
__ZM_EXPORT double zTensorDot(const zTensorStruct *t1, const zTensorStruct *t2);
__ZM_EXPORT double zTensorSqrSum(const zTensorStruct *t);
__ZM_EXPORT double zTensorAbsMax(const zTensorStruct *t);

/*! \brief check if two tensors are equal.
 *
 * zTensorMatch() checks if two tensors \a t1 and \a t2 have the same sizes and exactly the same
 * elements. zTensorEqual() checks if they have the same sizes and the differences of all elements
 * are within a tolerance \a tol.
 */
__ZM_EXPORT bool zTensorMatch(const zTensorStruct *t1, const zTensorStruct *t2);
__ZM_EXPORT bool zTensorEqual(const zTensorStruct *t1, const zTensorStruct *t2, double tol);

/*! \brief insert and delete sub-tensors along an axis.
 *
 * zTensorInsert() inserts \a n sub-tensors at \a pos along an axis \a axis of a tensor \a t, all
 * elements of which are \a val. The sub-tensors at and after \a pos are moved backward.
 * zTensorDelete() deletes \a n sub-tensors from \a pos along \a axis of \a t. The sub-tensors after
 * them are moved forward.
 * Neither of them allocates memory; zTensorInsert() fails if the capacity of \a axis is not enough.
 * Use zTensorReserve() in advance to increase the capacity.
 * They cannot be applied to a tensor that borrows its buffer.
 *
 * zTensorReserve() increases the capacity of \a axis of \a t to \a capacity. It reallocates the
 * buffer if \a capacity is larger than the current capacity, and does nothing otherwise.
 * zTensorShrink() decreases the capacities of all axes of \a t to the sizes, which reallocates the
 * buffer if any capacity is larger than the size.
 * The elements of \a t are kept in both functions, while the pointers to them become invalid if the
 * buffer is reallocated.
 * \return
 * zTensorInsert() and zTensorDelete() return the true value if they succeed. If the range is invalid,
 * the capacity is not enough or \a t borrows its buffer, they return the false value without changing \a t.
 * zTensorReserve() and zTensorShrink() return the true value if they succeed, or the false value if
 * they fail to allocate memory or \a t borrows its buffer, in which case \a t is not changed.
 */
__ZM_EXPORT bool zTensorInsert(zTensor t, int axis, int pos, int n, double val);
__ZM_EXPORT bool zTensorDelete(zTensor t, int axis, int pos, int n);
__ZM_EXPORT bool zTensorReserve(zTensor t, int axis, int capacity);
__ZM_EXPORT bool zTensorShrink(zTensor t);

/*! \brief read and write a tensor in text format.
 *
 * The text format of a tensor of rank r is as follows:
 *  r (d0, d1, ..., dr-1) {
 *   x x ... x
 *   ...
 *  }
 * where d0, ..., dr-1 are the sizes of the axes, and the elements follow in the row-major order.
 * (Parentheses, commas and braces are delimiters, and are just for readability.)
 *
 * zTensorFromZTK() allocates a new tensor and reads it from the current key field of a ZTK format
 * processor \a ztk. zTensorCopyFromZTK() reads elements to an allocated tensor \a t; the rank and the
 * sizes in \a ztk have to be the same with those of \a t.
 * zTensorFScan() allocates a new tensor and reads it from the current position of a file \a fp.
 * zTensorFPrint() prints a tensor \a t to \a fp in the above format.
 * \return
 * zTensorFromZTK() and zTensorFScan() return a pointer to the newly allocated tensor, or the null
 * pointer if they fail. zTensorCopyFromZTK() returns \a t, or the null pointer if the sizes are
 * different.
 */
__ZM_EXPORT zTensor zTensorFromZTK(ZTK *ztk);
__ZM_EXPORT zTensor zTensorCopyFromZTK(zTensor t, ZTK *ztk);
__ZM_EXPORT zTensor zTensorFScan(FILE *fp);
__ZM_EXPORT void zTensorFPrint(FILE *fp, const zTensorStruct *t);
#define zTensorPrint(t) zTensorFPrint( stdout, t )

/*! \brief read and write a tensor in a ZBD file.
 *
 * A tensor is stored in a ZBD file as a record that consists of the type of elements (int; 0 for
 * double), the rank (int), the sizes of the axes (int array) and the elements in the row-major order.
 * The capacities are not stored.
 *
 * zTensorFWriteZBD() writes a tensor \a t to a ZBD file \a bf, the header of which has to be written
 * in advance.
 * zTensorFReadZBD() allocates a new tensor and reads it from \a bf, the header of which has to be read
 * in advance. zTensorCopyFReadZBD() reads elements to an allocated tensor \a t; the rank and the sizes
 * in \a bf have to be the same with those of \a t.
 * \return
 * zTensorFWriteZBD() returns the true value if it succeeds, or the false value otherwise.
 * zTensorFReadZBD() returns a pointer to the newly allocated tensor, or the null pointer if it fails.
 * zTensorCopyFReadZBD() returns \a t, or the null pointer if it fails or the sizes are different.
 */
#define ZTENSOR_ZBD_TYPE_DOUBLE 0
#define ZTENSOR_ZBD_TYPE_FLOAT  1 /* reserved */
__ZM_EXPORT bool zTensorFWriteZBD(zBinFile *bf, const zTensorStruct *t);
__ZM_EXPORT zTensor zTensorFReadZBD(zBinFile *bf);
__ZM_EXPORT zTensor zTensorCopyFReadZBD(zBinFile *bf, zTensor t);

/* ********************************************************** */
/* ring buffer of tensors
 * ********************************************************** */

/*! \struct zTensorRing
 * \brief ring buffer of tensors of the same sizes.
 *
 * A ring buffer of tensors is a tensor \a data whose first axis is the time axis, and the index of the
 * latest sub-tensor \a head. The length of the buffer is the size of the first axis of \a data.
 * \a data is the null pointer if the ring buffer is not allocated, to which zTensorRingLen() returns
 * zero, zTensorRingZero() and zTensorRingFree() do nothing, and the other functions fail.
 *
 * In C++, zTensorRing(len, rank, size, capacity) allocates a ring buffer, and the destructor frees it.
 * It throws std::invalid_argument if the length is not positive or the rank or a size is negative, and
 * std::bad_alloc if it fails to allocate memory. The copy constructor and the copy assignment are not
 * available, while a ring buffer can be moved by the move constructor.
 * get(k) returns a tensor that borrows the tensor k steps before the head, and throws
 * std::out_of_range if k is out of the range. The other methods return the same with the corresponding
 * functions.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zTensorRing ){
  zTensor data; /*!< tensor with the time axis first */
  int head;     /*!< index of the latest sub-tensor */
#ifdef __cplusplus
  zTensorRing() : data{NULL}, head{0} {}
  zTensorRing(int len, int rank, const int size[], const int capacity[]=NULL);
  zTensorRing(const zTensorRing &) = delete;
  zTensorRing(zTensorRing &&src) noexcept : data{src.data}, head{src.head} { src.data = NULL; src.head = 0; }
  zTensorRing &operator=(const zTensorRing &) = delete;
  ~zTensorRing();
  bool alloc(int len, int rank, const int size[], const int capacity[]=NULL);
  void _free();
  bool isAllocated() const { return data != NULL; }
  int len() const;
  bool push(const zTensorStruct &t);
  zTensor get(int k, zTensor view) const;
  zTensorStruct get(int k) const;
  void zero();
  bool insert(int axis, int pos, int n, double val);
  bool _delete(int axis, int pos, int n);
  bool reserve(int axis, int capacity);
  bool shrink();
  bool resize(int len);
#endif /* __cplusplus */
};

/*! \brief initialize a ring buffer of tensors to be unallocated. */
#define zTensorRingInit(ring) do{ \
  (ring)->data = NULL; \
  (ring)->head = 0; \
} while(0)

/*! \brief allocate and free a ring buffer of tensors.
 *
 * zTensorRingAlloc() allocates a ring buffer \a ring of \a len tensors of rank \a rank, the sizes and
 * the capacities of whose axes are given by \a size and \a capacity, respectively. If \a capacity is
 * the null pointer, the capacities are the same with the sizes. All elements are zero.
 * zTensorRingFree() frees \a ring.
 * \return
 * zTensorRingAlloc() returns the true value if it succeeds, or the false value otherwise.
 */
__ZM_EXPORT bool zTensorRingAlloc(zTensorRing *ring, int len, int rank, const int size[], const int capacity[]);
__ZM_EXPORT void zTensorRingFree(zTensorRing *ring);

/*! \brief the length of a ring buffer of tensors. */
#define zTensorRingLen(ring) ( (ring)->data ? zTensorSize( (ring)->data, 0 ) : 0 )

/*! \brief push and refer a tensor in a ring buffer.
 *
 * zTensorRingPush() advances the head of a ring buffer \a ring, and copies a tensor \a t to the head.
 * \a t has to have the same sizes with the tensors in \a ring.
 * zTensorRingGet() makes a tensor \a view borrow the tensor \a k steps before the head of \a ring
 * (\a k = 0 for the latest one). The previous contents of \a view are destroyed in advance.
 * zTensorRingZero() sets all elements of the tensors in \a ring for zero.
 * \return
 * zTensorRingPush() returns the true value if it succeeds, or the false value if the sizes are
 * different or \a ring is not allocated. zTensorRingGet() returns \a view, or the null pointer if \a k
 * is out of the range or \a ring is not allocated, in which case \a view is empty.
 */
__ZM_EXPORT bool zTensorRingPush(zTensorRing *ring, const zTensorStruct *t);
__ZM_EXPORT zTensor zTensorRingGet(const zTensorRing *ring, int k, zTensor view);
__ZM_EXPORT void zTensorRingZero(zTensorRing *ring);

/*! \brief insert and delete sub-tensors of tensors in a ring buffer.
 *
 * zTensorRingInsert(), zTensorRingDelete() and zTensorRingReserve() apply zTensorInsert(),
 * zTensorDelete() and zTensorReserve() to all tensors in a ring buffer \a ring along an axis \a axis
 * of the tensors (not counting the time axis), respectively.
 * zTensorRingShrink() applies zTensorShrink() to the tensors.
 * zTensorRingResize() changes the length of \a ring to \a len, which reallocates the buffer. The
 * tensors from the latest one are kept as many as possible, and the new ones are zero.
 * \return
 * They return the true value if they succeed, or the false value otherwise (including the case where
 * \a ring is not allocated).
 */
__ZM_EXPORT bool zTensorRingInsert(zTensorRing *ring, int axis, int pos, int n, double val);
__ZM_EXPORT bool zTensorRingDelete(zTensorRing *ring, int axis, int pos, int n);
__ZM_EXPORT bool zTensorRingReserve(zTensorRing *ring, int axis, int capacity);
__ZM_EXPORT bool zTensorRingShrink(zTensorRing *ring);
__ZM_EXPORT bool zTensorRingResize(zTensorRing *ring, int len);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zTensorStruct::zTensorStruct(int _rank, const int _size[]){
  int i;
  if( _rank < 0 ) throw std::invalid_argument( "zTensorStruct: invalid rank" );
  for( i=0; i<_rank; i++ )
    if( _size[i] < 0 ) throw std::invalid_argument( "zTensorStruct: invalid size" );
  if( !zArrayNAlloc( this, _rank, _size ) ) throw std::bad_alloc();
}
inline zTensorStruct::zTensorStruct(int _rank, const int _size[], const int _stride[], double *_buf){
  int i;
  if( _rank < 0 ) throw std::invalid_argument( "zTensorStruct: invalid rank" );
  for( i=0; i<_rank; i++ )
    if( _size[i] < 0 ) throw std::invalid_argument( "zTensorStruct: invalid size" );
  if( !zArrayNAssign( this, _rank, _size, _stride, _buf ) ) throw std::bad_alloc();
}
inline void *zTensorStruct::operator new(size_t size){
  void *ptr;
  if( !( ptr = zAlloc( char, size ) ) ){
    ZALLOCERROR();
    throw std::bad_alloc();
  }
  return ptr;
}
inline void *zTensorStruct::operator new(size_t, void *ptr) noexcept{ return ptr; }
inline void zTensorStruct::operator delete(void *ptr) noexcept{ free( ptr ); }
inline void zTensorStruct::operator delete(void *, void *) noexcept{}
inline void _zTensorStructCheckSize(const zTensorStruct &t1, const zTensorStruct &t2, const char *op){
  if( !zTensorSizeIsEqual( &t1, &t2 ) )
    throw zm::size_mismatch( std::string( "zTensorStruct::operator" ) + op + ": size mismatch" );
}
inline void _zTensorStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zTensorStruct::operator" ) + op + ": division by zero" );
}
/* a new tensor of the same sizes with another (empty if the other is empty). */
inline zTensorStruct _zTensorStructAllocSize(const zTensorStruct &t){
  zTensorStruct ret;
  if( !zArrayNIsAllocated( &t ) && !zArrayNIsBorrowed( &t ) ) return ret;
  if( !zArrayNAlloc( &ret, t.rank, t.size ) ) throw std::bad_alloc();
  return ret;
}
inline zTensorStruct &zTensorStruct::operator=(const zTensorStruct &src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE ){
    zTensorStruct tmp = _zTensorStructAllocSize( src );
    zTensorCopyNC( &src, &tmp );
    tmp.moveto( *this );
  } else{
    _zTensorStructCheckSize( *this, src, "=" );
    zTensorCopyNC( &src, this );
  }
  return *this;
}
inline zTensorStruct &zTensorStruct::operator=(zTensorStruct &&src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE )
    src.moveto( *this );
  else{
    _zTensorStructCheckSize( *this, src, "=" );
    zTensorCopyNC( &src, this );
  }
  return *this;
}
inline zTensorStruct &zTensorStruct::operator+=(const zTensorStruct &t){
  _zTensorStructCheckSize( *this, t, "+=" );
  zTensorAddDRC( this, &t );
  return *this;
}
inline zTensorStruct &zTensorStruct::operator-=(const zTensorStruct &t){
  _zTensorStructCheckSize( *this, t, "-=" );
  zTensorSubDRC( this, &t );
  return *this;
}
inline zTensorStruct &zTensorStruct::operator*=(double k){
  zTensorMulDRC( this, k );
  return *this;
}
inline zTensorStruct &zTensorStruct::operator/=(double k){
  _zTensorStructCheckDiv( k, "/=" );
  zTensorDivDRC( this, k );
  return *this;
}
/* an rvalue owning its buffer is reused for the result; a borrowed one is not to overwrite the lent buffer. */
inline zTensorStruct operator-(const zTensorStruct &t){
  zTensorStruct ret = _zTensorStructAllocSize( t );
  zTensorMul( &t, -1, &ret );
  return ret;
}
inline zTensorStruct operator-(zTensorStruct &&t){
  if( !zTensorIsAllocated( &t ) ) return -static_cast<const zTensorStruct &>( t );
  return std::move( t *= -1 );
}
inline zTensorStruct operator+(const zTensorStruct &t1, const zTensorStruct &t2){
  _zTensorStructCheckSize( t1, t2, "+" );
  zTensorStruct ret = _zTensorStructAllocSize( t1 );
  zTensorAdd( &t1, &t2, &ret );
  return ret;
}
inline zTensorStruct operator+(zTensorStruct &&t1, const zTensorStruct &t2){
  if( !zTensorIsAllocated( &t1 ) ) return static_cast<const zTensorStruct &>( t1 ) + t2;
  return std::move( t1 += t2 );
}
inline zTensorStruct operator+(const zTensorStruct &t1, zTensorStruct &&t2){
  return std::move( t2 ) + t1;
}
inline zTensorStruct operator+(zTensorStruct &&t1, zTensorStruct &&t2){
  return zTensorIsAllocated( &t1 ) ? std::move( t1 ) + static_cast<const zTensorStruct &>( t2 ) : std::move( t2 ) + static_cast<const zTensorStruct &>( t1 );
}
inline zTensorStruct operator-(const zTensorStruct &t1, const zTensorStruct &t2){
  _zTensorStructCheckSize( t1, t2, "-" );
  zTensorStruct ret = _zTensorStructAllocSize( t1 );
  zTensorSub( &t1, &t2, &ret );
  return ret;
}
inline zTensorStruct operator-(zTensorStruct &&t1, const zTensorStruct &t2){
  if( !zTensorIsAllocated( &t1 ) ) return static_cast<const zTensorStruct &>( t1 ) - t2;
  return std::move( t1 -= t2 );
}
inline zTensorStruct operator-(const zTensorStruct &t1, zTensorStruct &&t2){
  if( !zTensorIsAllocated( &t2 ) ) return t1 - static_cast<const zTensorStruct &>( t2 );
  _zTensorStructCheckSize( t1, t2, "-" );
  zTensorSub( &t1, &t2, &t2 );
  return std::move( t2 );
}
inline zTensorStruct operator-(zTensorStruct &&t1, zTensorStruct &&t2){
  return zTensorIsAllocated( &t1 ) ? std::move( t1 ) - static_cast<const zTensorStruct &>( t2 ) : static_cast<const zTensorStruct &>( t1 ) - std::move( t2 );
}
inline zTensorStruct operator*(const zTensorStruct &t, double k){
  zTensorStruct ret = _zTensorStructAllocSize( t );
  zTensorMul( &t, k, &ret );
  return ret;
}
inline zTensorStruct operator*(zTensorStruct &&t, double k){
  if( !zTensorIsAllocated( &t ) ) return static_cast<const zTensorStruct &>( t ) * k;
  return std::move( t *= k );
}
inline zTensorStruct operator*(double k, const zTensorStruct &t){ return t * k; }
inline zTensorStruct operator*(double k, zTensorStruct &&t){ return std::move( t ) * k; }
inline zTensorStruct operator/(const zTensorStruct &t, double k){
  _zTensorStructCheckDiv( k, "/" );
  zTensorStruct ret = _zTensorStructAllocSize( t );
  zTensorDiv( &t, k, &ret );
  return ret;
}
inline zTensorStruct operator/(zTensorStruct &&t, double k){
  if( !zTensorIsAllocated( &t ) ) return static_cast<const zTensorStruct &>( t ) / k;
  return std::move( t /= k );
}
inline bool operator==(const zTensorStruct &t1, const zTensorStruct &t2){ return zTensorMatch( &t1, &t2 ); }
inline bool operator!=(const zTensorStruct &t1, const zTensorStruct &t2){ return !( t1 == t2 ); }
inline zTensor zTensorStruct::init(){ zTensorInit( this ); return this; }
inline zTensor zTensorStruct::alloc(int _rank, const int _size[], const int _capacity[]){ return zArrayNAllocCapacity( this, _rank, _size, _capacity ) ? this : NULL; }
template<typename... Args> inline zTensor zTensorStruct::allocList(Args... args){
  const int _size[] = { static_cast<int>( args )..., 0 }; /* the last 0 is for rank 0 */
  return alloc( (int)sizeof...(args), _size );
}
inline zTensor zTensorStruct::assign(int _rank, const int _size[], const int _stride[], double *_buf){ return zTensorAssign( this, _rank, _size, _stride, _buf ); }
inline zTensor zTensorStruct::assignContiguous(int _rank, const int _size[], double *_buf){ return zTensorAssignContiguous( this, _rank, _size, _buf ); }
inline zTensor zTensorStruct::select(const zTensorStruct *src, int axis, int pos){ return zTensorSelect( src, axis, pos, this ); }
inline zTensor zTensorStruct::select(const zTensorStruct &src, int axis, int pos){ return zTensorSelect( &src, axis, pos, this ); }
inline zTensor zTensorStruct::slice(const zTensorStruct *src, int axis, int start, int len){ return zTensorSlice( src, axis, start, len, this ); }
inline zTensor zTensorStruct::slice(const zTensorStruct &src, int axis, int start, int len){ return zTensorSlice( &src, axis, start, len, this ); }
inline zVec zTensorStruct::toVec(zVec v) const { return zTensorToVec( this, v ); }
inline zMat zTensorStruct::toMat(zMat m) const { return zTensorToMat( this, m ); }
inline zTensor zTensorStruct::zero(){ return zTensorZero( this ); }
inline zTensor zTensorStruct::setAll(double val){ return zTensorSetAll( this, val ); }
inline zTensor zTensorStruct::randUniform(double min, double max){ return zTensorRandUniform( this, min, max ); }
inline zTensor zTensorStruct::copy(zTensorStruct *dest) const { return zTensorCopy( this, dest ); }
inline zTensor zTensorStruct::copy(zTensorStruct &dest) const { return zTensorCopy( this, &dest ); }
inline zTensor zTensorStruct::clone() const { return zTensorClone( this ); }
inline zTensor zTensorStruct::mulElem(const zTensorStruct &t){ return zTensorMulElem( this, &t, this ); }
inline zTensor zTensorStruct::cat(double k, const zTensorStruct &t){ return zTensorCatDRC( this, k, &t ); }
inline double zTensorStruct::dot(const zTensorStruct &t) const { return zTensorDot( this, &t ); }
inline double zTensorStruct::sqrSum() const { return zTensorSqrSum( this ); }
inline double zTensorStruct::absMax() const { return zTensorAbsMax( this ); }
inline bool zTensorStruct::equal(const zTensorStruct &t, double tol) const { return zTensorEqual( this, &t, tol ); }
inline bool zTensorStruct::insert(int axis, int pos, int n, double val){ return zTensorInsert( this, axis, pos, n, val ); }
inline bool zTensorStruct::_delete(int axis, int pos, int n){ return zTensorDelete( this, axis, pos, n ); }
inline bool zTensorStruct::reserve(int axis, int _capacity){ return zTensorReserve( this, axis, _capacity ); }
inline bool zTensorStruct::shrink(){ return zTensorShrink( this ); }
inline zTensor zTensorStruct::fromZTK(ZTK *ztk){ return zTensorFromZTK( ztk ); }
inline zTensor zTensorStruct::copyFromZTK(ZTK *ztk){ return zTensorCopyFromZTK( this, ztk ); }
inline zTensor zTensorStruct::fscan(FILE *fp){
  zTensor t;
  if( !( t = zTensorFScan( fp ) ) ) return NULL;
  t->moveto( this );
  zTensorFree( t );
  return this;
}
inline void zTensorStruct::fprint(FILE *fp) const { zTensorFPrint( fp, this ); }
inline bool zTensorStruct::fwriteZBD(zBinFile *bf) const { return zTensorFWriteZBD( bf, this ); }
inline zTensor zTensorStruct::freadZBD(zBinFile *bf){ return zTensorFReadZBD( bf ); }
inline zTensor zTensorStruct::copyFReadZBD(zBinFile *bf){ return zTensorCopyFReadZBD( bf, this ); }

inline zTensorRing::zTensorRing(int len, int rank, const int size[], const int capacity[]) : zTensorRing(){
  int i;
  if( len < 1 ) throw std::invalid_argument( "zTensorRing: invalid length" );
  if( rank < 0 ) throw std::invalid_argument( "zTensorRing: invalid rank" );
  for( i=0; i<rank; i++ )
    if( size[i] < 0 ) throw std::invalid_argument( "zTensorRing: invalid size" );
  if( !zTensorRingAlloc( this, len, rank, size, capacity ) ) throw std::bad_alloc();
}
inline zTensorRing::~zTensorRing(){ zTensorRingFree( this ); }
inline bool zTensorRing::alloc(int len, int rank, const int size[], const int capacity[]){
  zTensorRingFree( this );
  return zTensorRingAlloc( this, len, rank, size, capacity );
}
inline void zTensorRing::_free(){ zTensorRingFree( this ); }
inline int zTensorRing::len() const { return zTensorRingLen( this ); }
inline bool zTensorRing::push(const zTensorStruct &t){ return zTensorRingPush( this, &t ); }
inline zTensor zTensorRing::get(int k, zTensor view) const { return zTensorRingGet( this, k, view ); }
inline zTensorStruct zTensorRing::get(int k) const {
  zTensorStruct view;
  if( k < 0 || k >= len() ) throw std::out_of_range( "zTensorRing::get: index out of range" );
  if( !zTensorRingGet( this, k, &view ) ) throw std::bad_alloc();
  return view;
}
inline void zTensorRing::zero(){ zTensorRingZero( this ); }
inline bool zTensorRing::insert(int axis, int pos, int n, double val){ return zTensorRingInsert( this, axis, pos, n, val ); }
inline bool zTensorRing::_delete(int axis, int pos, int n){ return zTensorRingDelete( this, axis, pos, n ); }
inline bool zTensorRing::reserve(int axis, int capacity){ return zTensorRingReserve( this, axis, capacity ); }
inline bool zTensorRing::shrink(){ return zTensorRingShrink( this ); }
inline bool zTensorRing::resize(int len){ return zTensorRingResize( this, len ); }
#endif /* __cplusplus */

#endif /* __ZM_TENSOR_H__ */

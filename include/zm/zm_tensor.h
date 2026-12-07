/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_tensor - tensor of an arbitrary rank.
 */

#ifndef __ZM_TENSOR_H__
#define __ZM_TENSOR_H__

#include <zm/zm.h>

__BEGIN_DECLS

/* ********************************************************** */
/* tensor
 * ********************************************************** */

/*! \struct zTensorStruct and zTensor
 * \brief tensor of real numbers of an arbitrary rank.
 *
 * A tensor has the size of each axis \a shape, the capacity of each axis \a capacity and the distance
 * between adjacent elements along each axis \a stride, all of which are arrays of \a rank integers.
 * Elements are stored in the row-major order, namely, the last axis is contiguous (the stride of the
 * last axis is one) unless the tensor is a view made by zTensorAssign().
 * The strides of a tensor allocated by zTensorAlloc() are determined from the capacities, so that the
 * size of each axis can be increased up to the capacity without moving the other elements.
 * A tensor of rank 0 has one element.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zTensorStruct ){
  int rank;      /*!< rank */
  int *shape;    /*!< size of each axis */
  int *capacity; /*!< capacity of each axis (the null pointer for a view) */
  int *stride;   /*!< stride of each axis */
  double *buf;   /*!< buffer of elements */
};
typedef zTensorStruct *zTensor;

#define zTensorRank(t)         (t)->rank
#define zTensorShape(t,i)      (t)->shape[(i)]
#define zTensorCapacity(t,i)   (t)->capacity[(i)]
#define zTensorStride(t,i)     (t)->stride[(i)]
#define zTensorBufNC(t)        (t)->buf

/*! \brief check if a tensor has capacities, namely, if it is not a view. */
#define zTensorHasCapacity(t)  ( (t)->capacity != NULL )

/*! \brief the number of elements that can be added along an axis without reallocation. */
#define zTensorCapacityLeft(t,axis) ( zTensorHasCapacity(t) ? (t)->capacity[(axis)] - (t)->shape[(axis)] : 0 )

/*! \brief allocate and free a tensor.
 *
 * zTensorAlloc() allocates a tensor of rank \a rank, the sizes of whose axes are given by an array
 * \a shape. The capacity of each axis is the same with the size.
 * zTensorAllocCapacity() allocates a tensor of rank \a rank, the sizes of whose axes are given by
 * \a shape, and the capacities of whose axes are given by \a capacity. If \a capacity is the null
 * pointer, the capacities are the same with the sizes. A capacity smaller than the size is replaced
 * with the size.
 * zTensorAllocList() allocates a tensor of rank \a rank, the sizes of whose axes are given by the
 * following variable arguments of int type.
 * All elements of the allocated tensor are zero.
 *
 * zTensorFree() frees a tensor \a t allocated by the above functions. It must not be applied to a
 * view made by zTensorAssign().
 * \return
 * zTensorAlloc(), zTensorAllocCapacity() and zTensorAllocList() return a pointer to the newly
 * allocated tensor, or the null pointer if they fail.
 */
__ZM_EXPORT zTensor zTensorAlloc(int rank, const int shape[]);
__ZM_EXPORT zTensor zTensorAllocCapacity(int rank, const int shape[], const int capacity[]);
__ZM_EXPORT zTensor zTensorAllocList(int rank, ...);
__ZM_EXPORT void zTensorFree(zTensor t);

/*! \brief make a view of an array.
 *
 * zTensorAssign() makes a tensor \a t a view of an array \a buf. \a t has to point to a tensor
 * structure prepared by the user. \a shape and \a stride are arrays of \a rank integers prepared by
 * the user, which are referred by \a t but not copied.
 * zTensorAssignContiguous() stores the strides of a contiguous tensor of \a shape to \a stride, and
 * then assigns \a buf in the same way.
 * A view has no capacity, and none of zTensorInsert(), zTensorDelete(), zTensorReserve() and
 * zTensorShrink() can be applied to it. It must not be freed by zTensorFree().
 * \return
 * zTensorAssign() and zTensorAssignContiguous() return \a t.
 */
__ZM_EXPORT zTensor zTensorAssign(zTensor t, int rank, int shape[], int stride[], double *buf);
__ZM_EXPORT zTensor zTensorAssignContiguous(zTensor t, int rank, int shape[], int stride[], double *buf);

/*! \brief make a view of a part of a tensor.
 *
 * zTensorSelect() makes a tensor \a view of rank one less than that of \a src, which refers the
 * sub-tensor of \a src at \a pos along an axis \a axis. \a shape and \a stride are arrays of
 * (rank of \a src - 1) integers prepared by the user.
 * zTensorSlice() makes a tensor \a view of the same rank with \a src, which refers a range of
 * \a len sub-tensors from \a start along \a axis. \a shape and \a stride are arrays of (rank of
 * \a src) integers prepared by the user.
 * \return
 * zTensorSelect() and zTensorSlice() return \a view, or the null pointer if the specified range is
 * invalid.
 */
__ZM_EXPORT zTensor zTensorSelect(const zTensorStruct *src, int axis, int pos, zTensor view, int shape[], int stride[]);
__ZM_EXPORT zTensor zTensorSlice(const zTensorStruct *src, int axis, int start, int len, zTensor view, int shape[], int stride[]);

/*! \brief the number of elements of a tensor. */
__ZM_EXPORT int zTensorElemNum(const zTensorStruct *t);

/*! \brief check if the shapes of two tensors are the same. */
__ZM_EXPORT bool zTensorShapeIsEqual(const zTensorStruct *t1, const zTensorStruct *t2);

/*! \brief check if a tensor has a given shape. */
__ZM_EXPORT bool zTensorShapeIs(const zTensorStruct *t, int rank, const int shape[]);

/*! \brief pointer to an element of a tensor.
 *
 * zTensorElemPtr() returns a pointer to the element of a tensor \a t at an index \a idx, which is an
 * array of the same number of integers with the rank of \a t. If \a idx is out of the range, the
 * null pointer is returned. zTensorElemPtrNC() does not check the range.
 */
__ZM_EXPORT double *zTensorElemPtr(const zTensorStruct *t, const int idx[]);
__ZM_EXPORT double *zTensorElemPtrNC(const zTensorStruct *t, const int idx[]);

#define zTensorElem1NC(t,i)     (t)->buf[(i)*(t)->stride[0]]
#define zTensorElem2NC(t,i,j)   (t)->buf[(i)*(t)->stride[0]+(j)*(t)->stride[1]]
#define zTensorElem3NC(t,i,j,k) (t)->buf[(i)*(t)->stride[0]+(j)*(t)->stride[1]+(k)*(t)->stride[2]]

/*! \brief rows of a tensor.
 *
 * A row of a tensor is a sequence of elements along the last axis, which is contiguous unless the
 * tensor is a view. A tensor of rank r has (the product of the sizes of the first r-1 axes) rows.
 * zTensorRowNum() returns the number of rows of a tensor \a t.
 * zTensorRowLen() returns the size of the last axis of \a t (1 for a tensor of rank 0).
 * zTensorRowBufNC() returns a pointer to the first element of the \a i th row of \a t.
 */
__ZM_EXPORT int zTensorRowNum(const zTensorStruct *t);
#define zTensorRowLen(t)   ( (t)->rank > 0 ? (t)->shape[(t)->rank-1] : 1 )
#define zTensorRowStride(t) ( (t)->rank > 0 ? (t)->stride[(t)->rank-1] : 1 )
__ZM_EXPORT double *zTensorRowBufNC(const zTensorStruct *t, int i);

/*! \brief view a tensor of rank 1 or 2 as a vector or a matrix.
 *
 * zTensorToVec() makes a vector \a v a view of a tensor \a t of rank 1 whose elements are contiguous.
 * zTensorToMat() makes a matrix \a m a view of a tensor \a t of rank 2 whose last axis is contiguous.
 * The column capacity of \a m is set for the stride of the first axis of \a t.
 * \a v and \a m have to point to structures prepared by the user.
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
 * zTensorCopy() copies elements of a tensor \a src to another tensor \a dest of the same shape.
 * zTensorCopyNC() does the same without checking the shapes.
 * zTensorClone() allocates a new tensor of the same shape and capacities with \a src (the capacities
 * are the same with the sizes if \a src is a view), and copies the elements.
 * \return
 * zTensorCopy() returns \a dest, or the null pointer if the shapes are different.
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
 * zTensorCat() computes \a t1 + \a k \a t2, and stores the result to \a t.
 * zTensorAddDRC(), zTensorSubDRC(), zTensorMulDRC() and zTensorCatDRC() directly update the first
 * argument \a t as \a t += \a src, \a t -= \a src, \a t *= \a k and \a t += \a k \a src, respectively.
 * All tensors have to have the same shape. \a t may be the same with \a t1 or \a t2.
 * zTensorDot() returns the sum of the element-wise products of \a t1 and \a t2.
 * zTensorSqrSum() returns the sum of squares of the elements of \a t.
 * zTensorAbsMax() returns the maximum absolute value of the elements of \a t.
 * \return
 * The functions that return a tensor return the updated tensor, or the null pointer if the shapes
 * are different. zTensorDot() returns zero if the shapes are different.
 */
__ZM_EXPORT zTensor zTensorAdd(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorSub(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorMulElem(const zTensorStruct *t1, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorMul(const zTensorStruct *src, double k, zTensor dest);
__ZM_EXPORT zTensor zTensorCat(const zTensorStruct *t1, double k, const zTensorStruct *t2, zTensor t);
__ZM_EXPORT zTensor zTensorAddDRC(zTensor t, const zTensorStruct *src);
__ZM_EXPORT zTensor zTensorSubDRC(zTensor t, const zTensorStruct *src);
__ZM_EXPORT zTensor zTensorMulDRC(zTensor t, double k);
__ZM_EXPORT zTensor zTensorCatDRC(zTensor t, double k, const zTensorStruct *src);
__ZM_EXPORT double zTensorDot(const zTensorStruct *t1, const zTensorStruct *t2);
__ZM_EXPORT double zTensorSqrSum(const zTensorStruct *t);
__ZM_EXPORT double zTensorAbsMax(const zTensorStruct *t);

/*! \brief check if two tensors are equal.
 *
 * zTensorMatch() checks if two tensors \a t1 and \a t2 have the same shape and exactly the same
 * elements. zTensorEqual() checks if they have the same shape and the differences of all elements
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
 * They cannot be applied to a view.
 *
 * zTensorReserve() increases the capacity of \a axis of \a t to \a capacity. It reallocates the
 * buffer if \a capacity is larger than the current capacity, and does nothing otherwise.
 * zTensorShrink() decreases the capacities of all axes of \a t to the sizes, which reallocates the
 * buffer if any capacity is larger than the size.
 * The elements of \a t are kept in both functions, while the pointers to them become invalid if the
 * buffer is reallocated.
 * \return
 * zTensorInsert() and zTensorDelete() return the true value if they succeed. If the range is invalid,
 * the capacity is not enough or \a t is a view, they return the false value without changing \a t.
 * zTensorReserve() and zTensorShrink() return the true value if they succeed, or the false value if
 * they fail to allocate memory or \a t is a view, in which case \a t is not changed.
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
 * shape in \a ztk have to be the same with those of \a t.
 * zTensorFScan() allocates a new tensor and reads it from the current position of a file \a fp.
 * zTensorFPrint() prints a tensor \a t to \a fp in the above format.
 * \return
 * zTensorFromZTK() and zTensorFScan() return a pointer to the newly allocated tensor, or the null
 * pointer if they fail. zTensorCopyFromZTK() returns \a t, or the null pointer if the shape is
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
 * in advance. zTensorCopyFReadZBD() reads elements to an allocated tensor \a t; the rank and the shape
 * in \a bf have to be the same with those of \a t.
 * \return
 * zTensorFWriteZBD() returns the true value if it succeeds, or the false value otherwise.
 * zTensorFReadZBD() returns a pointer to the newly allocated tensor, or the null pointer if it fails.
 * zTensorCopyFReadZBD() returns \a t, or the null pointer if it fails or the shape is different.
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
 * \brief ring buffer of tensors of the same shape.
 *
 * A ring buffer of tensors is a tensor \a data whose first axis is the time axis, and the index of the
 * latest sub-tensor \a head. The length of the buffer is the size of the first axis of \a data.
 */
ZDEF_STRUCT( __ZM_CLASS_EXPORT, zTensorRing ){
  zTensor data; /*!< tensor with the time axis first */
  int head;     /*!< index of the latest sub-tensor */
};

/*! \brief allocate and free a ring buffer of tensors.
 *
 * zTensorRingAlloc() allocates a ring buffer \a ring of \a len tensors of rank \a rank, the sizes and
 * the capacities of whose axes are given by \a shape and \a capacity, respectively. If \a capacity is
 * the null pointer, the capacities are the same with the sizes. All elements are zero.
 * zTensorRingFree() frees \a ring.
 * \return
 * zTensorRingAlloc() returns the true value if it succeeds, or the false value otherwise.
 */
__ZM_EXPORT bool zTensorRingAlloc(zTensorRing *ring, int len, int rank, const int shape[], const int capacity[]);
__ZM_EXPORT void zTensorRingFree(zTensorRing *ring);

/*! \brief the length of a ring buffer of tensors. */
#define zTensorRingLen(ring) zTensorShape( (ring)->data, 0 )

/*! \brief push and refer a tensor in a ring buffer.
 *
 * zTensorRingPush() advances the head of a ring buffer \a ring, and copies a tensor \a t to the head.
 * \a t has to have the same shape with the tensors in \a ring.
 * zTensorRingGet() makes a tensor \a view a view of the tensor \a k steps before the head of \a ring
 * (\a k = 0 for the latest one). \a shape and \a stride are arrays of the rank of the tensors in
 * \a ring prepared by the user.
 * zTensorRingZero() sets all elements of the tensors in \a ring for zero.
 * \return
 * zTensorRingPush() returns the true value if it succeeds, or the false value if the shape is
 * different. zTensorRingGet() returns \a view, or the null pointer if \a k is out of the range.
 */
__ZM_EXPORT bool zTensorRingPush(zTensorRing *ring, const zTensorStruct *t);
__ZM_EXPORT zTensor zTensorRingGet(const zTensorRing *ring, int k, zTensor view, int shape[], int stride[]);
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
 * They return the true value if they succeed, or the false value otherwise.
 */
__ZM_EXPORT bool zTensorRingInsert(zTensorRing *ring, int axis, int pos, int n, double val);
__ZM_EXPORT bool zTensorRingDelete(zTensorRing *ring, int axis, int pos, int n);
__ZM_EXPORT bool zTensorRingReserve(zTensorRing *ring, int axis, int capacity);
__ZM_EXPORT bool zTensorRingShrink(zTensorRing *ring);
__ZM_EXPORT bool zTensorRingResize(zTensorRing *ring, int len);

__END_DECLS

#endif /* __ZM_TENSOR_H__ */

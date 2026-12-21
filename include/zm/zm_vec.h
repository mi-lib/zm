/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_vec - vector class.
 */

#ifndef __ZM_VEC_H__
#define __ZM_VEC_H__

#include <zeda/zeda.h>
#include <zm/zm_complex.h>
#include <zm/zm_raw.h>
#include <zm/zm_data.h>

/*! \struct zVecStruct and zVec
 * \brief double-precision floating-point value vector class.
 *
 * In C++, the following operators are available for zVecStruct (not for zVec, which is a pointer):
 *  - unary -, binary + and -, and * and / by a scalar value, which return a new vector.
 *  - +=, -=, and *= and /= by a scalar value, which directly modify the left-hand side.
 *  - == and !=, which check if two vectors exactly match (see zVecMatch()).
 * They throw zm::size_mismatch if the sizes of two vectors do not match, zm::zero_division if
 * divided by zero, and std::bad_alloc if they fail to allocate memory.
 * Since a binary operator allocates a new vector for the result, compound assignments such as
 * v += a are faster than v = v + a.
 *
 * An assignment v = a works as follows. If v is empty (e.g. zVecStruct v;), v takes over the
 * result if a is a temporary result of an operation, or v is allocated and a is copied to it
 * otherwise. If v has a buffer, whether it is allocated or borrowed, a is copied to it, where
 * zm::size_mismatch is thrown if the sizes of v and a do not match.
 * The copy constructor is not available, while a temporary result can initialize a vector
 * (e.g. zVecStruct v = a + b;).
 *
 * stream << v, where v is a pointer to a vector (const zVecStruct *), prints the vector in the
 * following format with a newline:
 *  n ( v1, v2, ..., vn )
 * where n is the size, followed by the capacity as n/capacity if they are different.
 *
 * The functions on vectors are also available in the namespace zm::vec with the prefix zVec
 * removed (e.g. zm::vec::add() for zVecAdd()), except the NC versions. A destructive version is
 * called with the output argument omitted (e.g. zm::vec::add( v1, v2 ) for zVecAddDRC( v1, v2 )).
 * zm::vec::setElemList(), zm::vec::createList() and setList() take values of any arithmetic
 * type, and zm::vec::createList() takes the size from the number of values. zm::vec::cats() and
 * zm::vec::linearSum() take pairs of a scalar value and a vector without the number of pairs.
 * zm::vec::setElemList() and setList() return the null pointer if the number of values does not
 * match the size of the vector.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zVecStruct, double );
struct zVecStruct;
typedef zVecStruct* zVec;
struct zVecStruct : public _zVecStruct {
  zVecStruct() {}
  explicit zVecStruct(int _size) : _zVecStruct( _size ) { if( _size > 0 && !buf ) throw std::bad_alloc(); }
  zVecStruct(int _size, double *_buf) : _zVecStruct( _size, _buf ) {}
  zVecStruct(zVecStruct &&src) noexcept : _zVecStruct() { move( src ); }
  ~zVecStruct() {}
  static void *operator new(size_t size);
  static void *operator new(size_t size, void *ptr) noexcept;
  static void operator delete(void *ptr) noexcept;
  static void operator delete(void *ptr, void *place) noexcept;
  void assignArray(int _size, double *_buf);
  double &operator[](int pos);
  const double &operator[](int pos) const;
  template<typename... Args> zVec setList(Args... args);
  zVec zero();
  zVec touchup(double tol);
  zVecStruct &operator=(const zVecStruct &src);
  zVecStruct &operator=(zVecStruct &&src);
  zVecStruct &operator+=(const zVecStruct &v);
  zVecStruct &operator-=(const zVecStruct &v);
  zVecStruct &operator*=(double k);
  zVecStruct &operator/=(double k);
  zVec copyArray(int _size, const double array[]);
  zVec clone() const;
  zVec get(int pos, zVec dest) const;
  zVec put(int pos, const zVec src);
  zVec setAll(double val);
  zVec linspace(double from, double to);
  zVec randUniform(double min, double max);
  zVec rand(const zVec min, const zVec max);
  zVec shift(double shift);
  zVec swap(int i1, int i2);
  void sort(zIndex index);
  zVec reorder(const zIndex index);
  double elemMax(int *im) const;
  double elemMin(int *im) const;
  double elemAbsMax(int *im) const;
  double elemAbsMin(int *im) const;
  double elemSum() const;
  double elemMean() const;
  double elemVar() const;
  bool isIncluded(double val, double tol) const;
  bool isTol(double tol) const;
  bool isFinite() const;
  zVec scale(const zVec min, const zVec max);
  zVec scaleUniform(double min, double max);
  double sqrNorm() const;
  double norm() const;
  zVec normalize(double tol=0);
};
#else
ZEDA_DEF_ARRAY_CLASS( zVecStruct, double );
typedef zVecStruct* zVec;
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief capacity of a vector. */
#define zVecCapacity(v)        zArrayCapacity(v)

/*! \brief size of a vector.
 * \retval the size of a vector if \a v is not null.
 * \retval 0 if \a v is the null pointer.
 */
#define zVecSizeNC(v)          zArraySize(v)
#define zVecSize(v)            ( (v) ? zVecSizeNC(v) : 0 )
/*! \brief set the size of a vector. */
#define zVecSetSizeNC(v,s)     ( zVecSizeNC(v) = (s) )
#define zVecSetSize(v,s)       ( (v) ? zVecSetSizeNC(v,s) : 0 )

/*! \brief reset size of a vector up to its capacity. */
#define zVecResetSize(vec)     zArrayResetSize( vec )

/*! \brief check if the sizes of two vectors are equal. */
#define zVecSizeEqual(v1,v2)   ( zVecSizeNC(v1) == zVecSizeNC(v2) )

/*! \brief check if the specified position of a vector is valid. */
#define zVecPosIsValid(v,n)    zArrayPosIsValid( v, n )

/*! \brief pointer to the array buffer of of double-precision floating-point values in a vector. */
#define zVecBufNC(v)           zArrayBuf(v)
#define zVecBuf(v)             ( (v) ? zArrayBuf(v) : NULL )

/*! \brief assign a buffer of double-precision floating-point values to a vector.
 *
 * zVecAssignArray() makes a vector \a vec borrow a buffer \a buf of \a size values. The buffer is
 * neither freed by zVecFree() nor by the destructor in C++, and the vector cannot be reallocated.
 * In C++, zVecStruct(size, buf) also makes a vector that borrows a buffer.
 */
#define zVecAssignArray(vec,size,buf) zArrayAssign( vec, size, buf )

/*! \brief get an element of a vector without checking size. */
#define zVecElemNC(v,n)        zVecBufNC(v)[n]
/*! \brief get an element of a vector. */
#define zVecElem(v,n)          ( (v) && zVecPosIsValid(v,n) ? zVecElemNC(v,n) : 0 )
/*! \brief set an element of a vector without checking size. */
#define zVecSetElemNC(v,n,e)   ( zVecElemNC(v,n) = (e) )
/*! \brief set an element of a vector. */
#define zVecSetElem(v,n,e)     ( (v) && zVecPosIsValid(v,n) ? zVecSetElemNC(v,n,e) : 0 )

/*! \brief set elements of a vector for values in the argument list.
 *
 * zVecSetElemList() sets all elements of a vector \a v for the
 * values given by the argument list.
 *
 * zVecSetElemVList() is equivalent to zVecSetElemList() except
 * that it accepts va_list \a args instead of variable argument
 * list. It does not call va_end, so that user functions have to
 * call va_end themselves.
 * \note \a args after being called is undefined.
 * \return
 * zVecSetElemList() and zVecSetElemVList() return a pointer \a v.
 */
__ZM_EXPORT zVec zVecSetElemVList(zVec v, va_list args);
__ZM_EXPORT zVec zVecSetElemList(zVec v, ...);

/*! \brief create, destroy, cleanup and copy vector.
 *
 * zVecAlloc() allocates a new vector with \a size elements.
 *
 * zVecCreateList() creates a new vector from the value list
 * given by arguments. \a size is the number of elements.
 *
 * zVecFree() frees the memory allocated for a vector \a v.
 *
 * zVecFreeAtOnce() frees multiple vectors lasted as ... at once.
 * \a n is the number of vectors to be freed.
 *
 * zVecZero() sets all components of a vector \a v for zero.
 *
 * zVecTouchup() replaces all components less than \a tol of \a v
 * for zeros.
 *
 * zVecCopyNC() copies a vector \a src to the other \a dest
 * without checking the size consistency between \a src and
 * \a dest.
 *
 * zVecCopy() copies a vector \a src to the other \a dest.
 *
 * zVecCopyArray() copies \a s elements in the array \a array
 * to a vector \a v.
 *
 * zVecClone() creates a clone of a vector \a src.
 * zVecCloneArray() creates a clone of an array \a array.
 * \a s is the size of the array.
 * \return
 * zVecAlloc(), zVecCreateList(), zVecClone() and zVecCloneArray()
 * return a pointer to the newly created vector.
 *
 * zVecFree() and zVecFreeAtOnce() return no values.
 *
 * zVecZero() and zVecTouchup() return a pointer \a v.
 *
 * zVecCopyNC() returns a pointer \a dest.
 *
 * zVecCopy() returns a pointer \a dest, or the null pointer
 * if the sizes of \a src and \a dest do not coincide.
 *
 * zVecCopyArray() returns a pointer \a v.
 * \notes
 * Since zVecCopyNC() does not check the size consistency,
 * if the size of \a src and \a dest are different from each
 * other, anything might happen.
 * If it is not urgent and you are not hasty, you would better
 * use zVecCopy() for safety.
 *
 * In C++, a vector created by new and one created by zVecAlloc(), zVecClone(), zVecCloneArray()
 * or the member function clone() can be freed by either of zVecFree() and delete.
 *
 * In C++, a vector can also be created by new (e.g. new zVecStruct{ size }), or as a variable
 * (e.g. zVecStruct v{ size }). If it fails to allocate memory, it throws std::bad_alloc, while
 * zVecAlloc() returns the null pointer.
 *
 * Because of a specification of glibc, the following call
 * does not work as expected.
 *   v = zVecCreateList( 3, 1, 2, 3 );
 * It should be written as follows.
 *   v = zVecCreateList( 3, 1.0, 2.0, 3.0 );
 */
__ZM_EXPORT zVec zVecAlloc(int s);
__ZM_EXPORT zVec zVecCreateList(int size, ...);
__ZM_EXPORT void zVecFree(zVec v);
__ZM_EXPORT void zVecFreeAtOnce(int num, ...);
__ZM_EXPORT zVec zVecZero(zVec v);
__ZM_EXPORT zVec zVecTouchup(zVec v, double tol);
__ZM_EXPORT zVec zVecCopyNC(const zVec src, zVec dest);
__ZM_EXPORT zVec zVecCopy(const zVec src, zVec dest);
__ZM_EXPORT zVec zVecCopyArray(const double array[], int s, zVec v);
__ZM_EXPORT zVec zVecClone(const zVec src);
__ZM_EXPORT zVec zVecCloneArray(const double array[], int s);

/*! \brief get and put a part of a vector.
 *
 * zVecGetNC() and zVecGet() copy \a src to a part of
 * \a dest from the \a pos 'th element. The number of
 * copied elements is the size of \a dest. It is expected
 * that \a src has a larger size than \a pos + the size
 * of \a dest.
 *
 * zVecPutNC() and zVecPut() copy \a src to a part of
 * \a dest from the \a pos 'th element. The number of
 * copied elements is the size of \a src. It is expected
 * that \a dest has a larger size than \a pos + the size
 * of \a src.
 * \return
 * zVecGetNC() and zVecPutNC() always return a pointer
 * \a dest without checking the size validity between \a src
 * and \a dest, while zVecGet() and zVecPut() return the
 * null pointer if the size of \a src and \a dest are
 * inconsistent.
 * \sa
 * zRawVecGet, zRawVecPut
 */
__ZM_EXPORT zVec zVecGetNC(const zVec src, int pos, zVec dest);
__ZM_EXPORT zVec zVecGet(const zVec src, int pos, zVec dest);
__ZM_EXPORT zVec zVecPutNC(zVec dest, int pos, const zVec src);
__ZM_EXPORT zVec zVecPut(zVec dest, int pos, const zVec src);

/*! \brief create a uniform vector, a linear space vector and a random vector.
 *
 * zVecSetAll() sets all components of a vector \a v for \a val.
 *
 * zVecLinSpace() divides the range \a from - \a to into the values (the number of values is the
 * same with the size of \a v), and set them as components of the vector \a v.
 * Each space between the components are the same.
 *
 * zVecRand() sets all the components of \a v randomly within the range from \a min to \a max.
 *
 * zVecShift() shifts all components of a vector \a src by a scalar constant \a shift.
 * The result is put into \a dest.
 * zVecShiftDRC() directly shifts all components of a vector \a v by a scalar constant \a shift.
 * \return
 * zVecSetAll(), zVecLinSpace(), zVecRand(), and zVecShiftDRC() return a pointer \a v.
 * zVecShift() returns a pointer \a dest.
 */
__ZM_EXPORT zVec zVecSetAll(zVec v, double val);
__ZM_EXPORT zVec zVecLinSpace(zVec v, double from, double to);
__ZM_EXPORT zVec zVecRandUniform(zVec v, double min, double max);
__ZM_EXPORT zVec zVecRand(zVec v, const zVec min, const zVec max);
__ZM_EXPORT zVec zVecShift(const zVec src, double shift, zVec dest);
#define zVecShiftDRC(vec,shift) zVecShift( vec, shift, vec )

/*! \brief - swap vector elements.
 *
 * zVecSwapNC() and zVecSwap() swap \a i1 'th and \a i2 'th
 * elements of \a v', where zVecSwapNC() does not check the
 * size consistency of \a v with \a i1 and \a i2.
 * \return
 * zVecSwapNC() and zVecSwap() return a pointer \a v.
 * \sa
 * zRawVecSwap
 */
__ZM_EXPORT zVec zVecSwapNC(zVec v, int i1, int i2);
__ZM_EXPORT zVec zVecSwap(zVec v, int i1, int i2);

/*! \brief rearrange index so as to sort vector.
 *
 * zVecSort() rearranges the index vector \a idx so as to sort
 * the given vector \a v in descending order. Namely:
 *   v[idx[0]] <= v[idx[1]] <= ... <= v[idx[N]]
 * where N is the size of \a v.
 * \return
 * zVecSort() returns no value.
 * \notes
 * If zVecSort() fails to allocate working memory, or the sizes
 * of \a v and \a idx are inconsistent, it does not anything.
 */
__ZM_EXPORT void zVecSort(zVec v, zIndex idx);

/*! \brief reorder components of a vector along with a given index.
 *
 * zVecReorder() reorders components of a vector \a src along with a given index \a idx, and puts the
 * result into \a dest.
 * zVecReorderDRC() directly reorders a vector \a v along with a given index \a idx.
 * \return
 * zVecReorder() returns the pointer \a dest.
 * zVecReorderDRC() returns the pointer \a v.
 */
__ZM_EXPORT zVec zVecReorder(const zVec src, const zIndex idx, zVec dest);
__ZM_EXPORT zVec zVecReorderDRC(zVec v, const zIndex idx);

/*! \brief maximum, minimum, summation, mean and variance of vector elements.
 *
 * zVecElemMax() and zVecElemMin() find the maximum and minimum component of all components of a vector
 * \a v, respectively.
 * zVecElemAbsMax() and zVecElemAbsMin() find the component of \a v whose absolute value is the maximum
 * and minimum, respectively.
 * For those four functions, the index that gives the maximum/minimum is stored where pointed by \a im,
 * unless it is the null pointer.
 *
 * zVecElemSum(), zVecElemMean() and zVecElemVar() calculate the summation, the mean and the variance of
 * all components of \a v.
 * \return
 * zVecElemMax(), zVecElemMin(), zVecElemAbsMax(), zVecElemAbsMin(), zVecElemSum(), zVecElemMean() and
 * zVecElemVar() return the results.
 */
#define _zVecElemMax(v,im)    zDataMax( zVecBufNC(v), zVecSizeNC(v), im )
#define _zVecElemMin(v,im)    zDataMin( zVecBufNC(v), zVecSizeNC(v), im )
#define _zVecElemAbsMax(v,im) zDataAbsMax( zVecBufNC(v), zVecSizeNC(v), im )
#define _zVecElemAbsMin(v,im) zDataAbsMin( zVecBufNC(v), zVecSizeNC(v), im )
#define _zVecElemSum(v)       zDataSum( zVecBufNC(v), zVecSizeNC(v) )
#define _zVecElemMean(v)      zDataMean( zVecBufNC(v), zVecSizeNC(v) )
#define _zVecElemVar(v)       zDataVar( zVecBufNC(v), zVecSizeNC(v) )

__ZM_EXPORT double zVecElemMax(const zVec v, int *im);
__ZM_EXPORT double zVecElemMin(const zVec v, int *im);
__ZM_EXPORT double zVecElemAbsMax(const zVec v, int *im);
__ZM_EXPORT double zVecElemAbsMin(const zVec v, int *im);
__ZM_EXPORT double zVecElemSum(const zVec v);
__ZM_EXPORT double zVecElemMean(const zVec v);
__ZM_EXPORT double zVecElemVar(const zVec v);

/*! \brief check if a value is included in a vector.
 *
 * zVecValIsIncluded() checks if a value \a val is included in a vector \a v.
 */
#define zVecValIsIncluded(v,val,tol) zDataIsIncluded( zVecBufNC(v), zVecSizeNC(v), val, tol )

/*! \brief compare two vectors.
 *
 * zVecEqual() checks if the given two vectors \a v1 and \a v2 are equal to each other. \a tol is the
 * tolerance to regard two values as the same.
 *
 * zVecMatch() checks if the given two vectors \a v1 and \a v2 exactly match with each other.
 * \return
 * zVecEqual() returns the true value if \a v1 equals to \a v2. Otherwise, it returns the false value.
 * zVecMatch() returns the true value if \a v1 exactly matches with \a v2. Otherwise, it returns the
 * false value.
 */
__ZM_EXPORT bool zVecEqual(const zVec v1, const zVec v2, double tol);
__ZM_EXPORT bool zVecMatch(const zVec v1, const zVec v2);

/*! \brief check if a vector is tiny.
 *
 * zVecIsTol() returns the true value if all the components of
 * the vector \a v are less than \a tol, or the false value
 * otherwise.
 * zVecIsTiny() is the same with zVecIsTol() except it compares
 * each component with zTOL(defined in zeda_misc.h) instead of
 * \a tol.
 * \return
 * zVecIsTol() and zVecIsTiny() return a boolean value.
 */
__ZM_EXPORT bool zVecIsTol(const zVec v, double tol);
#define zVecIsTiny(v) zVecIsTol( v, zTOL )

/*! \brief check if a vector includes neither NaN nor infinity.
 *
 * zVecIsFinite() checks if a vector \a v includes neither NaN nor infinity.
 * \return
 * zVecIsFinite() returns the false value if at least one of the components of a vector \a v is NaN or
 * infinity (either positive or negative). Otherwise, it returns the true value.
 */
__ZM_EXPORT bool zVecIsFinite(const zVec v);

/*! \brief resize a vector.
 *
 * zVecResize() resizes a vector \a v to \a size.
 * \a size must be smaller than or equal to the capacity of \a v.
 * \return
 * zVecResize() returns a pointer \a v.
 * If the capacity of \a v is smaller than \a size, it returns the null pointer.
 */
__ZM_EXPORT zVec zVecResize(zVec v, int size);

/*! \brief basic arithmetics for vector.
 *
 * zVecAddNC() and zVecAdd() add the two vectors, \a v1 and \a v2, and put the result into \a v.
 *
 * zVecSubNC() and zVecSub() subtract \a v2 from \a v1, and put the result into \a v.
 *
 * zVecRevNC() and zVecRev() reverse \a v1, and put the result into \a v.
 *
 * zVecMulNC() and zVecMul() multiply \a v1 by a scalar value \a k, and put the result into \a v.
 *
 * zVecDivNC() and zVecDiv() divide \a v1 by \a k, and puts the result into \a v. zVecDiv() returns
 * the null pointer if \a k is exactly zero.
 *
 * zVecAmpNC() and zVecAmp() amplify each component of \a v1 by the corresponding component of
 * a vector \a amp, and puts the result into \a v.
 *
 * zVecDemNC() and zVecDem() demamgnify each component of \a v1 by the corresponding component
 * of a vector \a dem, and put the result into \a v.
 *
 * zVecCatNC() and zVecCat() concatenate \a v1 by adding multiplied \a v2 by \a k, and puts the
 * result into \a v.
 *
 * zVecAddNCDRC() and zVecAddDRC() directly add \a v2 to \a v1.
 *
 * zVecSubNCDRC() and zVecSubDRC() directly subtract \a v2 from \a v1.
 *
 * zVecRevNCDRC() and zVecRevDRC() directly reverse \a v.
 *
 * zVecMulNCDRC() and zVecMulDRC() directly multiply \a v by \a k.
 *
 * zVecDivNCDRC() and zVecDivDRC() directly divide \a v by \a k.
 *
 * zVecAmpNCDRC() and zVecAmpDRC() directly amplify \a v by \a amp.
 *
 * zVecDemNCDRC() and zVecDemDRC() directly demagnify \a v by \a dem.
 *
 * zVecCatNCDRC() and zVecCatDRC() directly concatenate \a v1 by adding multiplied \a v2 by \a k.
 *
 * zVecCats() concatenates \a n vectors directly with \a v.
 * Arguments follow \a n as:
 *   \a k1, \a v1, \a k2, \a v2, ...
 * where \a kx s are scalar values and \a vx are vectors.
 * Then, the result \a v will be:
 *   \a v + \a k1 *\a v1 + \a k2 * \a v2 + ...
 * zVecLinearSum() computes linear sum of \a n vectors.
 * Arguments follow \a n as:
 *   \a k1, \a v1, \a k2, \a v2, ...
 * The result \a v will be:
 *   \a k1 * \a v1 + \a k2 * \a v2 + ...
 * \return
 * Each of all these functions returns a pointer to the result.
 * \notes
 * The type of NC functions do not check the size consistency. If it is not urgent and you are not
 * hasty, you should not use them.
 */
__ZM_EXPORT zVec zVecAddNC(const zVec v1, const zVec v2, zVec v);
__ZM_EXPORT zVec zVecSubNC(const zVec v1, const zVec v2, zVec v);
__ZM_EXPORT zVec zVecRevNC(const zVec v1, zVec v);
__ZM_EXPORT zVec zVecMulNC(const zVec v1, double k, zVec v);
__ZM_EXPORT zVec zVecDivNC(const zVec v1, double k, zVec v);
__ZM_EXPORT zVec zVecAmpNC(const zVec v1, const zVec amp, zVec v);
__ZM_EXPORT zVec zVecDemNC(const zVec v1, const zVec dem, zVec v);
__ZM_EXPORT zVec zVecCatNC(const zVec v1, double k, const zVec v2, zVec v);

#define zVecAddNCDRC(v1,v2)  zVecAddNC( v1, v2, v1 )
#define zVecSubNCDRC(v1,v2)  zVecSubNC( v1, v2, v1 )
#define zVecRevNCDRC(v)      zVecRevNC( v, v )
#define zVecMulNCDRC(v,k)    zVecMulNC( v, k, v )
#define zVecDivNCDRC(v,k)    zVecDivNC( v, k, v )
#define zVecAmpNCDRC(v,a)    zVecAmpNC( v, a, v )
#define zVecDemNCDRC(v,d)    zVecDemNC( v, d, v )
#define zVecCatNCDRC(v,k,v2) zVecCatNC( v, k, v2, v )

__ZM_EXPORT zVec zVecAdd(const zVec v1, const zVec v2, zVec v);
__ZM_EXPORT zVec zVecSub(const zVec v1, const zVec v2, zVec v);
__ZM_EXPORT zVec zVecRev(const zVec v1, zVec v);
__ZM_EXPORT zVec zVecMul(const zVec v1, double k, zVec v);
__ZM_EXPORT zVec zVecDiv(const zVec v1, double k, zVec v);
__ZM_EXPORT zVec zVecAmp(const zVec v1, const zVec amp, zVec v);
__ZM_EXPORT zVec zVecDem(const zVec v1, const zVec dem, zVec v);
__ZM_EXPORT zVec zVecCat(const zVec v1, double k, const zVec v2, zVec v);

#define zVecAddDRC(v1,v2)   zVecAdd( v1, v2, v1 )
#define zVecSubDRC(v1,v2)   zVecSub( v1, v2, v1 )
#define zVecRevDRC(v)       zVecRev( v, v )
#define zVecMulDRC(v,k)     zVecMul( v, k, v )
#define zVecDivDRC(v,k)     zVecDiv( v, k, v )
#define zVecAmpDRC(v,a)     zVecAmp( v, a, v )
#define zVecDemDRC(v,d)     zVecDem( v, d, v )
#define zVecCatDRC(v1,k,v2) zVecCat( v1, k, v2, v1 )

__ZM_EXPORT zVec zVecCats(zVec v, int n, ...);
__ZM_EXPORT zVec zVecLinearSum(zVec v, int n, ...);

/*! \brief interior division of two vectors.
 *
 * zVecInterDiv() calculates the interior division vector of two vectors \a v1 and
 * \a v2 with a division ratio \a ratio. The result is put into \a v,
 * i.e. \a v = (1-\a ratio)* \a v1 + \a ratio * \a v2.
 *
 * zVecInterDivDRC() replaces a vector \a v with the interior division with another
 * \a v2,
 * i.e. \a v = (1-\a ratio)* \a v + \a ratio * \a v2.
 * \return
 * zVecInterDiv() and zVecInterDivDRC() return a pointer \a v.
 */
__ZM_EXPORT zVec zVecInterDiv(const zVec v1, const zVec v2, double ratio, zVec v);
__ZM_EXPORT zVec zVecInterDivDRC(zVec v, const zVec v2, double ratio);

/*! \brief midpoint of two vectors.
 *
 * zVecMid() calculates the midpoint of two vectors \a v1 and \a v2.
 * The result is put into \a v.
 *
 * i.e. \a v = ( \a v1 + \a v2 ) / 2.
 * \return
 * zVecMid() returns a pointer \a v.
 */
__ZM_EXPORT zVec zVecMid(const zVec v1, const zVec v2, zVec v);

/*! \brief scale a vector with two boundary vectors.
 *
 * zVecScale() scales a vector \a src with the minimum and maximum boundary vectors \a min and \a max,
 * respectively, and puts it into \a dest. Namely, each component of \a dest is the corresponding
 * component of \a src multiplied by the corresponding components of \a max - \a min and offset by
 * that of \a min.
 *
 * zVecScaleUniform() uniformly scales \a src with the minimum and maximum boundary values \a min
 * and \a max, and puts it into \a dest.
 * \return
 * zVecScale() and zVecScaleUniform() return a pointer \a dest.
 */
__ZM_EXPORT zVec zVecScale(const zVec src, const zVec min, const zVec max, zVec dest);
__ZM_EXPORT zVec zVecScaleUniform(const zVec src, double min, double max, zVec dest);

/*! \brief inner product of vector.
 *
 * zVecInnerProdNC() and zVecInnerProd() calculates the inner products of the two vector \a v1 and \a v2.
 * \return
 * zVecInnerProdNC() and zVecInnerProd() return the inner product.
 * \notes
 * zVecInnerProdNC() does not check the size consistency between \a v1 and \a v2. If it is not urgent and
 * you are not hasty, you should use zVecInnerProd().
 */
__ZM_EXPORT double zVecInnerProdNC(const zVec v1, const zVec v2);
__ZM_EXPORT double zVecInnerProd(const zVec v1, const zVec v2);

/*! \brief normalize a vector.
 *
 * zVecSqrNorm() calculates the squared norm of the vector \a v. zVecNorm() calculates the norm of \a v.
 *
 * zVecNormalize() normalizes the vector \a src, namely, \a src is divided by the norm of itself. The
 * result is put into \a dest.
 * zVecNormalizeDRC() directly normalizes the vector \a v. If the norm of \a src is not greater than
 * \a tol, they do not normalize it, regarding it as a zero vector, and set all components of \a dest
 * for zeros. If zero or a negative value is given for \a tol, zTOL is adopted instead.
 *
 * zVecWSqrNorm() and zVecWNorm() calculate the squared weighted norm and the weighted norm of \a v with
 * the weight vector \a w, respectively.
 *
 * zVecSqrDist() calculates the squared distance between \a v1 and \a v2. zVecDist() calculates the
 * distance between the two.
 * zVecNorm(), zVecWNorm() and zVecDist() compute the values accurately even if the squared values underflow
 * or overflow.
 * \return
 * zVecSqrNorm(), zVecNorm(), zVecSqrDist() and zVecDist() return the value calculated.
 *
 * zVecNormalize() and zVecNormalizeDRC() return the pointer to the result, or the null pointer if the
 * norm of the vector is not greater than the tolerance or the sizes of \a src and \a dest are different.
 * \sa
 * zRawVecNorm, zRawVecNormalize
 */
__ZM_EXPORT double zVecSqrNorm(const zVec v);
__ZM_EXPORT double zVecNorm(const zVec v);
__ZM_EXPORT double zVecWSqrNormNC(const zVec v, const zVec w);
#define zVecWNormNC(v,w)    zRawVecWNorm( zVecBufNC(v), zVecBufNC(w), zVecSizeNC(v) )
__ZM_EXPORT double zVecWSqrNorm(const zVec v, const zVec w);
__ZM_EXPORT double zVecWNorm(const zVec v, const zVec w);
__ZM_EXPORT double zVecInfNorm(const zVec v);
__ZM_EXPORT zVec zVecNormalize(const zVec src, double tol, zVec dest);
#define zVecNormalizeDRC(v,tol) zVecNormalize(v,tol,v)
#define zVecSqrDist(v1,v2)  zRawVecSqrDist(zVecBuf(v1),zVecBuf(v2),zVecSizeNC(v1))
#define zVecDist(v1,v2)     zRawVecDist(zVecBuf(v1),zVecBuf(v2),zVecSizeNC(v1))

/*! \brief projection and orthogonalization of a vector.
 *
 * zVecProj() projects a vector \a v onto the line directed by \a n, and put the result into \a pv;
 * \a pv is parallel to \a n.
 *
 * zVecOrthogonalize() orthogonalizes \a v with respect to \a n, and puts it into \a ov. Namely,
 * \a ov is orthogonal to \a n. \a ov can be the same with \a v or \a n.
 * \return
 * zVecProj() returns a pointer \a pv.
 * zVecOrthogonalize() returns a pointer \a ov.
 * Both functions return the null pointer if sizes of given vectors are not equal.
 */
__ZM_EXPORT zVec zVecProj(const zVec v, const zVec n, zVec pv);
__ZM_EXPORT zVec zVecOrthogonalize(const zVec v, const zVec n, zVec ov);

/*! \brief distance from a vector to an edge.
 *
 * zVecEdgeDist() computes the distance from a vector \a v to an edge that connects two ends \a v1 and \a v2,
 * namely, the radius of a circle that centers \a v and is tangential to the edge.
 * \return
 * zVecEdgeDist() returns the computed distance from \a v to the edge \a v1 - \a v2.
 */
__ZM_EXPORT double zVecEdgeDist(const zVec v, const zVec v1, const zVec v2);

/* ********************************************************** */
/* I/O
 * ********************************************************** */

/*! \brief read a vector from a ZTK format processor. */
__ZM_EXPORT zVec zVecFromZTK(ZTK *ztk);

/*! \brief scan and print a vector.
 *
 * These functions scan/print a vector from/to a file.
 * The format is as follows:
 *  \a n ( \a x1 \a x2 \a x3 ... \a xn )
 * where \a n is the size of vector.
 *
 * zVecFScan() scans a sequence of double-precision floating-point values
 * from the current position of a file \a fp, and creates a new vector.
 * zVecScan() scans a sequence of double-precision floating-point values
 * from the standard input.
 *
 * zVecFPrint() prints the components of a vector \a v out to the current
 * position of a file \a fp.
 * zVecPrint() prints the components of \a v out to the standard output.
 * \return
 * zVecFScan() and zVecScan() return a pointer to the newly created vector.
 *
 * zVecFPrint() and zVecPrint() return no values.
 */
__ZM_EXPORT zVec zVecFScan(FILE *fp);
#define zVecScan()   zVecFScan( stdin )
__ZM_EXPORT void zVecFPrint(FILE *fp, const zVec v);
#define zVecPrint(v) zVecFPrint( stdout, v )

/*! \brief scan and print only components of a vector.
 *
 * zVecValueFScan() scans a sequence of double-precision floating-point values from the current
 * position of a file \a fp, and creates a new vector. The accepted format is only a sequence
 * of values without any parentheses and braces as
 *  \a x1 \a x2 \a x3 ... \a xn
 * zVecValueScan() scans the standard input in the same format and creates a vector.
 *
 * zVecValueFPrint() prints only components of a vector \a v out to the current position of a
 * file \a fp, each of which is preceded by a space, in the following format:
 *  \a x1 \a x2 \a x3 ... \a xn
 * It does not terminate the line, so that it can be followed by other values in the same line.
 * zVecValuePrint() prints components of \a v out to the standard output in the same format.
 * zVecValueNLFPrint() prints \a v to \a fp in the same format, and terminates it by the new line.
 * zVecValueNLPrint() prints \a v out to the standard output in the same format with
 * zVecValueNLFPrint().
 * If \a v is the null pointer, these functions print nothing.
 * \return
 * zVecValueFScan() and zVecValueScan() return the pointer to the newly created vector.
 *
 * zVecValueFPrint(), zVecValuePrint(), zVecValueNLFPrint() and zVecValueNLPrint() return no values.
 */
__ZM_EXPORT zVec zVecValueFScan(FILE *fp);
#define zVecValueScan() zVecValueFScan( stdin )
__ZM_EXPORT void zVecValueFPrint(FILE *fp, const zVec v);
#define zVecValuePrint(v) zVecValueFPrint( stdout, v )
__ZM_EXPORT void zVecValueNLFPrint(FILE *fp, const zVec v);
#define zVecValueNLPrint(v) zVecValueNLFPrint( stdout, v )

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace vec {
template<typename... Args> inline zVec setElemList(zVec v, Args... args){
  if( zVecSizeNC(v) != (int)sizeof...(args) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return NULL;
  }
  return zVecSetElemList( v, static_cast<double>( args )... );
}
inline zVec setElemVList(zVec v, va_list args){ return zVecSetElemVList( v, args ); }
inline zVec alloc(int size){ return zVecAlloc( size ); }
template<typename... Args> inline zVec createList(Args... args){ return zVecCreateList( (int)sizeof...(args), static_cast<double>( args )... ); }
inline void free(zVec v){ zVecFree( v ); }
template<typename... Vecs> inline void freeAtOnce(Vecs... vs){ zVecFreeAtOnce( (int)sizeof...(vs), static_cast<zVec>( vs )... ); }
inline zVec zero(zVec v){ return zVecZero( v ); }
inline zVec touchup(zVec v, double tol){ return zVecTouchup( v, tol ); }
inline zVec copy(const zVec src, zVec dest){ return zVecCopy( src, dest ); }
inline zVec copyArray(const double array[], int size, zVec v){ return zVecCopyArray( array, size, v ); }
inline zVec clone(const zVec src){ return zVecClone( src ); }
inline zVec cloneArray(const double array[], int size){ return zVecCloneArray( array, size ); }
inline zVec get(const zVec src, int pos, zVec dest){ return zVecGet( src, pos, dest ); }
inline zVec put(zVec dest, int pos, const zVec src){ return zVecPut( dest, pos, src ); }
inline zVec setAll(zVec v, double val){ return zVecSetAll( v, val ); }
inline zVec linspace(zVec v, double from, double to){ return zVecLinSpace( v, from, to ); }
inline zVec randUniform(zVec v, double min, double max){ return zVecRandUniform( v, min, max ); }
inline zVec rand(zVec v, const zVec min, const zVec max){ return zVecRand( v, min, max ); }
inline zVec shift(const zVec src, double k, zVec dest){ return zVecShift( src, k, dest ); }
inline zVec shift(zVec v, double k){ return zVecShiftDRC( v, k ); }
inline zVec swap(zVec v, int i1, int i2){ return zVecSwap( v, i1, i2 ); }
inline void sort(zVec v, zIndex index){ zVecSort( v, index ); }
inline zVec reorder(const zVec src, const zIndex index, zVec dest){ return zVecReorder( src, index, dest ); }
inline zVec reorder(zVec v, const zIndex index){ return zVecReorderDRC( v, index ); }
inline double elemMax(const zVec v, int *im){ return zVecElemMax( v, im ); }
inline double elemMin(const zVec v, int *im){ return zVecElemMin( v, im ); }
inline double elemAbsMax(const zVec v, int *im){ return zVecElemAbsMax( v, im ); }
inline double elemAbsMin(const zVec v, int *im){ return zVecElemAbsMin( v, im ); }
inline double elemSum(const zVec v){ return zVecElemSum( v ); }
inline double elemMean(const zVec v){ return zVecElemMean( v ); }
inline double elemVar(const zVec v){ return zVecElemVar( v ); }
inline bool equal(const zVec v1, const zVec v2, double tol){ return zVecEqual( v1, v2, tol ); }
inline bool match(const zVec v1, const zVec v2){ return zVecMatch( v1, v2 ); }
inline bool isTol(const zVec v, double tol){ return zVecIsTol( v, tol ); }
inline bool isTiny(const zVec v){ return zVecIsTiny( v ); }
inline bool isFinite(const zVec v){ return zVecIsFinite( v ); }
inline zVec resize(zVec v, int size){ return zVecResize( v, size ); }
inline zVec add(const zVec v1, const zVec v2, zVec v){ return zVecAdd( v1, v2, v ); }
inline zVec sub(const zVec v1, const zVec v2, zVec v){ return zVecSub( v1, v2, v ); }
inline zVec rev(const zVec v1, zVec v){ return zVecRev( v1, v ); }
inline zVec mul(const zVec v1, double k, zVec v){ return zVecMul( v1, k, v ); }
inline zVec div(const zVec v1, double k, zVec v){ return zVecDiv( v1, k, v ); }
inline zVec amp(const zVec v1, const zVec amp, zVec v){ return zVecAmp( v1, amp, v ); }
inline zVec dem(const zVec v1, const zVec dem, zVec v){ return zVecDem( v1, dem, v ); }
inline zVec cat(const zVec v1, double k, const zVec v2, zVec v){ return zVecCat( v1, k, v2, v ); }
inline zVec add(zVec v1, const zVec v2){ return zVecAddDRC( v1, v2 ); }
inline zVec sub(zVec v1, const zVec v2){ return zVecSubDRC( v1, v2 ); }
inline zVec rev(zVec v){ return zVecRevDRC( v ); }
inline zVec mul(zVec v, double k){ return zVecMulDRC( v, k ); }
inline zVec div(zVec v, double k){ return zVecDivDRC( v, k ); }
inline zVec amp(zVec v, const zVec amp){ return zVecAmpDRC( v, amp ); }
inline zVec dem(zVec v, const zVec dem){ return zVecDemDRC( v, dem ); }
inline zVec cat(zVec v1, double k, const zVec v2){ return zVecCatDRC( v1, k, v2 ); }
inline zVec _cats(zVec v){ return v; }
template<typename... Args> inline zVec _cats(zVec v, double k, const zVec v1, Args... args){
  return zVecCatDRC( v, k, v1 ) ? _cats( v, args... ) : NULL;
}
template<typename... Args> inline zVec cats(zVec v, Args... args){ return _cats( v, args... ); }
template<typename... Args> inline zVec linearSum(zVec v, Args... args){ return _cats( zVecZero( v ), args... ); }
inline zVec interDiv(const zVec v1, const zVec v2, double ratio, zVec v){ return zVecInterDiv( v1, v2, ratio, v ); }
inline zVec interDiv(zVec v, const zVec v2, double ratio){ return zVecInterDivDRC( v, v2, ratio ); }
inline zVec mid(const zVec v1, const zVec v2, zVec v){ return zVecMid( v1, v2, v ); }
inline zVec scale(const zVec src, const zVec min, const zVec max, zVec dest){ return zVecScale( src, min, max, dest ); }
inline zVec scaleUniform(const zVec src, double min, double max, zVec dest){ return zVecScaleUniform( src, min, max, dest ); }
inline double innerProd(const zVec v1, const zVec v2){ return zVecInnerProd( v1, v2 ); }
inline double sqrNorm(const zVec v){ return zVecSqrNorm( v ); }
inline double norm(const zVec v){ return zVecNorm( v ); }
inline double wSqrNorm(const zVec v, const zVec w){ return zVecWSqrNorm( v, w ); }
inline double wNorm(const zVec v, const zVec w){ return zVecWNorm( v, w ); }
inline double infNorm(const zVec v){ return zVecInfNorm( v ); }
inline zVec normalize(const zVec src, double tol, zVec dest){ return zVecNormalize( src, tol, dest ); }
inline zVec normalize(zVec v, double tol){ return zVecNormalizeDRC( v, tol ); }
inline double sqrDist(const zVec v1, const zVec v2){
  if( !zVecSizeEqual( v1, v2 ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return 0;
  }
  return zVecSqrDist( v1, v2 );
}
inline double dist(const zVec v1, const zVec v2){
  if( !zVecSizeEqual( v1, v2 ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return 0;
  }
  return zVecDist( v1, v2 );
}
inline zVec proj(const zVec v, const zVec n, zVec pv){ return zVecProj( v, n, pv ); }
inline zVec orthogonalize(const zVec v, const zVec n, zVec ov){ return zVecOrthogonalize( v, n, ov ); }
inline double edgeDist(const zVec v, const zVec v1, const zVec v2){ return zVecEdgeDist( v, v1, v2 ); }
inline zVec fromZTK(ZTK *ztk){ return zVecFromZTK( ztk ); }
inline zVec fscan(FILE *fp){ return zVecFScan( fp ); }
inline zVec scan(){ return zVecScan(); }
inline void fprint(FILE *fp, const zVec v){ zVecFPrint( fp, v ); }
inline void print(const zVec v){ zVecPrint( v ); }
inline zVec valueFScan(FILE *fp){ return zVecValueFScan( fp ); }
inline zVec valueScan(){ return zVecValueScan(); }
inline void valueFPrint(FILE *fp, const zVec v){ zVecValueFPrint( fp, v ); }
inline void valuePrint(const zVec v){ zVecValuePrint( v ); }
inline void valueNLFPrint(FILE *fp, const zVec v){ zVecValueNLFPrint( fp, v ); }
inline void valueNLPrint(const zVec v){ zVecValueNLPrint( v ); }
} } /* namespace zm::vec */

/* C++ methods */
inline void *zVecStruct::operator new(size_t size){
  void *ptr;
  if( !( ptr = zAlloc( char, size ) ) ){
    ZALLOCERROR();
    throw std::bad_alloc();
  }
  return ptr;
}
inline void *zVecStruct::operator new(size_t, void *ptr) noexcept{ return ptr; }
inline void zVecStruct::operator delete(void *ptr) noexcept{ free( ptr ); }
inline void zVecStruct::operator delete(void *, void *) noexcept{}
inline void zVecStruct::assignArray(int _size, double *_buf){ zVecAssignArray( this, _size, _buf ); }
inline double &zVecStruct::operator[](int pos){ return zVecElemNC( this, pos ); }
inline const double &zVecStruct::operator[](int pos) const{ return zVecElemNC( this, pos ); }
template<typename... Args> inline zVec zVecStruct::setList(Args... args){ return zm::vec::setElemList( this, args... ); }
inline zVec zVecStruct::zero(){ return zVecZero( this ); }
inline zVec zVecStruct::touchup(double tol=zTOL){ return zVecTouchup( this, tol ); }
inline void _zVecStructCheckSize(const zVecStruct &v1, const zVecStruct &v2, const char *op){
  if( !zVecSizeEqual( &v1, &v2 ) )
    throw zm::size_mismatch( std::string( "zVecStruct::operator" ) + op + ": size mismatch" );
}
inline void _zVecStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zVecStruct::operator" ) + op + ": division by zero" );
}
inline zVecStruct &zVecStruct::operator=(const zVecStruct &src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE ){
    zVecStruct tmp( src.size );
    zVecCopyNC( const_cast<zVec>(&src), &tmp );
    move( tmp );
  } else{
    _zVecStructCheckSize( *this, src, "=" );
    zVecCopyNC( const_cast<zVec>(&src), this );
  }
  return *this;
}
inline zVecStruct &zVecStruct::operator=(zVecStruct &&src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE )
    move( src );
  else{
    _zVecStructCheckSize( *this, src, "=" );
    zVecCopyNC( &src, this );
  }
  return *this;
}
inline zVecStruct &zVecStruct::operator+=(const zVecStruct &v){
  _zVecStructCheckSize( *this, v, "+=" );
  zVecAddNCDRC( this, const_cast<zVec>(&v) );
  return *this;
}
inline zVecStruct &zVecStruct::operator-=(const zVecStruct &v){
  _zVecStructCheckSize( *this, v, "-=" );
  zVecSubNCDRC( this, const_cast<zVec>(&v) );
  return *this;
}
inline zVecStruct &zVecStruct::operator*=(double k){
  zVecMulNCDRC( this, k );
  return *this;
}
inline zVecStruct &zVecStruct::operator/=(double k){
  _zVecStructCheckDiv( k, "/=" );
  zVecDivNCDRC( this, k );
  return *this;
}
inline zVec zVecStruct::copyArray(int _size, const double array[]){ return zVecCopyArray( array, _size, this ); }
inline zVec zVecStruct::clone() const{ return zVecClone( const_cast<zVec>(this) ); }
inline zVec zVecStruct::get(int pos, zVec dest) const{ return zVecGet( const_cast<zVec>(this), pos, dest ); }
inline zVec zVecStruct::put(int pos, const zVec src){ return zVecPut( this, pos, src ); }
inline zVec zVecStruct::setAll(double val){ return zVecSetAll( this, val ); }
inline zVec zVecStruct::linspace(double from, double to){ return zVecLinSpace( this, from, to ); }
inline zVec zVecStruct::randUniform(double min, double max){ return zVecRandUniform( this, min, max ); }
inline zVec zVecStruct::rand(const zVec min, const zVec max){ return zVecRand( this, min, max ); }
inline zVec zVecStruct::shift(double shift){ return zVecShiftDRC( this, shift ); }
inline zVec zVecStruct::swap(int i1, int i2){ return zVecSwap( this, i1, i2 ); }
inline void zVecStruct::sort(zIndex index){ zVecSort( this, index ); }
inline zVec zVecStruct::reorder(const zIndex index){ return zVecReorderDRC( this, index ); }
inline double zVecStruct::elemMax(int *im=nullptr) const{ return _zVecElemMax( const_cast<zVec>(this), im ); }
inline double zVecStruct::elemMin(int *im=nullptr) const{ return _zVecElemMin( const_cast<zVec>(this), im ); }
inline double zVecStruct::elemAbsMax(int *im=nullptr) const{ return _zVecElemAbsMax( const_cast<zVec>(this), im ); }
inline double zVecStruct::elemAbsMin(int *im=nullptr) const{ return _zVecElemAbsMin( const_cast<zVec>(this), im ); }
inline double zVecStruct::elemSum() const{ return _zVecElemSum( const_cast<zVec>(this) ); }
inline double zVecStruct::elemMean() const{ return _zVecElemMean( const_cast<zVec>(this) ); }
inline double zVecStruct::elemVar() const{ return _zVecElemVar( const_cast<zVec>(this) ); }
inline bool zVecStruct::isIncluded(double val, double tol=zTOL) const{ return zVecValIsIncluded( const_cast<zVec>(this), val, tol ); }
inline bool zVecStruct::isTol(double tol=zTOL) const{ return zVecIsTol( const_cast<zVec>(this), tol ); }
inline bool zVecStruct::isFinite() const{ return zVecIsFinite( const_cast<zVec>(this) ); }
inline zVec zVecStruct::scale(const zVec min, const zVec max){ return zVecScale( this, min, max, this ); }
inline zVec zVecStruct::scaleUniform(double min, double max){ return zVecScaleUniform( this, min, max, this ); }
inline double zVecStruct::sqrNorm() const{ return zVecSqrNorm( const_cast<zVec>(this) ); }
inline double zVecStruct::norm() const{ return zVecNorm( const_cast<zVec>(this) ); }
inline zVec zVecStruct::normalize(double tol){ return zVecNormalizeDRC( this, tol ); }
/* an rvalue owning its buffer is reused for the result; a borrowed one is not to overwrite the lent buffer. */
inline zVecStruct operator-(const zVecStruct &v){
  zVecStruct ret( v.size );
  zVecRevNC( const_cast<zVec>(&v), &ret );
  return ret;
}
inline zVecStruct operator-(zVecStruct &&v){
  if( !zArrayIsAllocated( &v ) ) return -static_cast<const zVecStruct &>( v );
  zVecRevNCDRC( &v );
  return std::move( v );
}
inline zVecStruct operator+(const zVecStruct &v1, const zVecStruct &v2){
  _zVecStructCheckSize( v1, v2, "+" );
  zVecStruct ret( v1.size );
  zVecAddNC( const_cast<zVec>(&v1), const_cast<zVec>(&v2), &ret );
  return ret;
}
inline zVecStruct operator+(zVecStruct &&v1, const zVecStruct &v2){
  if( !zArrayIsAllocated( &v1 ) ) return static_cast<const zVecStruct &>( v1 ) + v2;
  return std::move( v1 += v2 );
}
inline zVecStruct operator+(const zVecStruct &v1, zVecStruct &&v2){
  return std::move( v2 ) + v1;
}
inline zVecStruct operator+(zVecStruct &&v1, zVecStruct &&v2){
  return zArrayIsAllocated( &v1 ) ? std::move( v1 ) + static_cast<const zVecStruct &>( v2 ) : std::move( v2 ) + static_cast<const zVecStruct &>( v1 );
}
inline zVecStruct operator-(const zVecStruct &v1, const zVecStruct &v2){
  _zVecStructCheckSize( v1, v2, "-" );
  zVecStruct ret( v1.size );
  zVecSubNC( const_cast<zVec>(&v1), const_cast<zVec>(&v2), &ret );
  return ret;
}
inline zVecStruct operator-(zVecStruct &&v1, const zVecStruct &v2){
  if( !zArrayIsAllocated( &v1 ) ) return static_cast<const zVecStruct &>( v1 ) - v2;
  return std::move( v1 -= v2 );
}
inline zVecStruct operator-(const zVecStruct &v1, zVecStruct &&v2){
  if( !zArrayIsAllocated( &v2 ) ) return v1 - static_cast<const zVecStruct &>( v2 );
  _zVecStructCheckSize( v1, v2, "-" );
  zVecSubNC( const_cast<zVec>(&v1), &v2, &v2 );
  return std::move( v2 );
}
inline zVecStruct operator-(zVecStruct &&v1, zVecStruct &&v2){
  return zArrayIsAllocated( &v1 ) ? std::move( v1 ) - static_cast<const zVecStruct &>( v2 ) : static_cast<const zVecStruct &>( v1 ) - std::move( v2 );
}
inline zVecStruct operator*(const zVecStruct &v, double k){
  zVecStruct ret( v.size );
  zVecMulNC( const_cast<zVec>(&v), k, &ret );
  return ret;
}
inline zVecStruct operator*(zVecStruct &&v, double k){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zVecStruct &>( v ) * k;
  return std::move( v *= k );
}
inline zVecStruct operator*(double k, const zVecStruct &v){ return v * k; }
inline zVecStruct operator*(double k, zVecStruct &&v){ return std::move( v ) * k; }
inline zVecStruct operator/(const zVecStruct &v, double k){
  _zVecStructCheckDiv( k, "/" );
  zVecStruct ret( v.size );
  zVecDivNC( const_cast<zVec>(&v), k, &ret );
  return ret;
}
inline zVecStruct operator/(zVecStruct &&v, double k){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zVecStruct &>( v ) / k;
  return std::move( v /= k );
}
inline bool operator==(const zVecStruct &v1, const zVecStruct &v2){ return zVecMatch( const_cast<zVec>(&v1), const_cast<zVec>(&v2) ); }
inline bool operator!=(const zVecStruct &v1, const zVecStruct &v2){ return !( v1 == v2 ); }
inline std::ostream &operator<<(std::ostream &stream, const zVecStruct *v){
  stream << v->size;
  if( v->capacity != v->size )
    stream << '/' << v->capacity;
  stream << " (";
  for(int i=0; i<v->size; i++ ){
    if( i > 0 ) stream << ",";
    stream << ' ' << (*v)[i];
  }
  stream << " )" << std::endl;
  return stream;
}
#endif /* __cplusplus */

#include <zm/zm_vec_array.h> /* vector array */
#include <zm/zm_vec_list.h>  /* vector list */
#include <zm/zm_vec_tree.h>  /* vector tree */
#include <zm/zm_vec_ring.h>  /* vector ring */
#include <zm/zm_vec_data.h>  /* abstract set of vectors */

#endif /* __ZM_VEC_H__ */

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_cvec - complex vector class.
 */

#ifndef __ZM_CVEC_H__
#define __ZM_CVEC_H__

#include <zm/zm_vec.h>

/*! \struct zCVecStruct and zCVec
 * \brief complex number vector class.
 *
 * In C++, the same operators with zVecStruct are available for zCVecStruct (not for zCVec, which is
 * a pointer), and the assignment works in the same way. In addition, * and / by a complex number,
 * and *= and /= by a complex number are available. == and != check if two complex vectors exactly
 * match (see zCVecMatch()), and equal() checks if they are equal within a tolerance (see zCVecEqual()).
 * zCVecStruct(v) makes a complex vector from a real vector v (see zVecToCVec()).
 * stream << v prints a complex vector pointed by v (const zCVecStruct *) in the same format with
 * zVecStruct.
 * innerProd() returns the inner product of two complex vectors (see zCVecInnerProd()), and throws
 * zm::size_mismatch if the sizes do not match.
 * The functions on complex vectors are also available in the namespace zm::complexvec in the same
 * way with zm::vec (see zVecStruct), where zm::complexvec::mul() and zm::complexvec::div() are
 * also for zCVecCMul() and zCVecCDiv(), respectively. The scalar value zero has to be given as 0.0
 * for them, while 0 is ambiguous and rejected by the compiler.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zCVecStruct, zComplex );
struct zCVecStruct;
typedef zCVecStruct* zCVec;
struct zCVecStruct : public _zCVecStruct {
  zCVecStruct() {}
  explicit zCVecStruct(int _size) : _zCVecStruct( _size ) { if( _size > 0 && !buf ) throw std::bad_alloc(); }
  zCVecStruct(int _size, zComplex *_buf) : _zCVecStruct( _size, _buf ) {}
  explicit zCVecStruct(const zVecStruct &v);
  zCVecStruct(zCVecStruct &&src) noexcept : _zCVecStruct() { src.moveto( *this ); }
  ~zCVecStruct() {}
  static void *operator new(size_t size);
  static void *operator new(size_t size, void *ptr) noexcept;
  static void operator delete(void *ptr) noexcept;
  static void operator delete(void *ptr, void *place) noexcept;
  zComplex &operator[](int pos);
  const zComplex &operator[](int pos) const;
  zCVec zero();
  zCVec touchup(double tol=zTOL);
  zCVec randUniform(double rmin, double imin, double rmax, double imax);
  zCVecStruct &operator=(const zCVecStruct &src);
  zCVecStruct &operator=(zCVecStruct &&src);
  zCVecStruct &operator+=(const zCVecStruct &v);
  zCVecStruct &operator-=(const zCVecStruct &v);
  zCVecStruct &operator*=(double k);
  zCVecStruct &operator/=(double k);
  zCVecStruct &operator*=(const zComplex &z);
  zCVecStruct &operator/=(const zComplex &z);
  zCVec clone() const;
  bool equal(const zCVecStruct &v, double tol=zTOL) const;
  bool isTol(double tol=zTOL) const;
  bool isIncluded(const zComplex &c, double tol=zTOL) const;
  bool conjIsIncluded(const zComplex &c, double tol=zTOL) const;
  zCVec conjPair(double tol=zTOL);
  zComplex innerProd(const zCVecStruct &v) const;
  double sqrNorm() const;
  double norm() const;
  zCVec normalize(double tol=0);
};
#else
ZEDA_DEF_ARRAY_CLASS( zCVecStruct, zComplex );
typedef zCVecStruct* zCVec;
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief size of a complex vector.
 * \retval the size of a complex vector if \a v is not null.
 * \retval 0 if \a v is the null pointer.
 */
#define zCVecSizeNC(v)          zArraySize(v)
#define zCVecSize(v)            ( (v) ? zCVecSizeNC(v) : 0 )
/*! \brief set the size of a complex vector. */
#define zCVecSetSizeNC(v,s)     ( zCVecSizeNC(v) = (s) )
#define zCVecSetSize(v,s)       ( (v) ? zCVecSetSizeNC(v,s) : 0 )

/*! \brief check if the sizes of two complex vectors are equal. */
#define zCVecSizeEqual(v1,v2)   ( zCVecSizeNC(v1) == zCVecSizeNC(v2) )

/*! \brief array buffer of a complex vector. */
#define zCVecBufNC(v) zArrayBuf(v)
#define zCVecBuf(v)   ( (v) ? zCVecBufNC(v) : 0 )

/*! \brief abstract and set an element of a complex vector.
 *
 * zCVecElem() returns the \a i th component of a vector \a v.
 * zCVecSetElem() sets the \a i th component of \a v for a scalar value \a value.
 * \return
 * zCVecElem() and zCVecSetElem() return the \a i th component of \a v.
 */
#define zCVecElemNC(v,n)        zArrayElemNC(v,n)
#define zCVecElem(v,n)          zArrayElem(v,n)
#define zCVecSetElemNC(v,n,e)   zArraySetElemNC(v,n,e)
#define zCVecSetElem(v,n,e)     zArraySetElem(v,n,e)

/*! \brief allocate, free, zero and copy a complex vector.
 *
 * zCVecAlloc() allocates memory for a new vector with \a size.
 *
 * zCVecFree() frees memory allocated for a complex vector \a v.
 *
 * zCVecZero() sets all components of a complex vector \a v for zeros.
 *
 * zCVecTouchup() replaces real part or imaginary part of all components of a complex vector \a v
 * with zero if either value relative to the other part is smaller than \a tol.
 *
 * zCVecCopyNC() copies a complex vector \a src to another \a dest without checking the size
 * consistency between them.
 *
 * zCVecCopy() copies a complex vector \a src to another \a dest.
 *
 * zCVecClone() creates a clone of a complex vector \a src.
 * \return
 * zCVecAlloc() and zCVecClone() return a pointer to the newly allocated vector.
 *
 * zCVecFree() returns no values.
 *
 * zCVecZero() returns a pointer \a v.
 *
 * zCVecTouchup() returns a pointer \a v.
 *
 * zCVecCopyNC() returns a pointer \a dest.
 *
 * zCVecCopy() returns a pointer \a dest, or the null pointer if the sizes of \a src and \a dest
 * do not coincide.
 * \notes
 * Since zCVecCopyNC() does not check the size consistency, anything might happen if the sizes
 * of \a src and \a dest are different. If it is not urgent and you are not hasty, you should
 * use zCVecCopy() for safety.
 */
__ZM_EXPORT zCVec zCVecAlloc(int size);
__ZM_EXPORT void zCVecFree(zCVec v);
__ZM_EXPORT zCVec zCVecZero(zCVec v);
__ZM_EXPORT zCVec zCVecTouchup(zCVec v, double tol);
__ZM_EXPORT zCVec zCVecCopyNC(const zCVec src, zCVec dest);
__ZM_EXPORT zCVec zCVecCopy(const zCVec src, zCVec dest);
__ZM_EXPORT zCVec zCVecClone(const zCVec src);

/*! \brief convert a vector to a complex vector. */
__ZM_EXPORT zCVec zVecToCVec(const zVec v, zCVec cv);
/*! \brief abstract the real-part vector from a complex vector. */
__ZM_EXPORT zVec zCVecToReVec(const zCVec cv, zVec rv);
/*! \brief abstract the imaginary-part vector from a complex vector. */
__ZM_EXPORT zVec zCVecToImVec(const zCVec cv, zVec iv);

/*! \brief generate a uniformly random complex vector. */
__ZM_EXPORT zCVec zCVecRandUniform(zCVec v, double rmin, double imin, double rmax, double imax);

/*! \brief compare two complex vectors.
 *
 * zCVecMatch() checks if two complex vectors \a v1 and \a v2 exactly match with each other.
 * zCVecEqual() checks if \a v1 and \a v2 are equal. \a tol is the tolerance to regard two values as
 * the same.
 * \return
 * zCVecMatch() and zCVecEqual() return the true value if \a v1 matches or equals to \a v2, respectively,
 * or the false value otherwise.
 */
__ZM_EXPORT bool zCVecMatch(const zCVec v1, const zCVec v2);
__ZM_EXPORT bool zCVecEqual(const zCVec v1, const zCVec v2, double tol);

/*! \brief check if a complex vector is tiny.
 *
 * zCVecIsTol() returns the true value if all components of a complex vector \a v are less than
 * \a tol, or the false value otherwise.
 *
 * zCVecIsTiny() is the same with zCVecIsTol() except that it uses zTOL (defined in zeda_misc.h)
 * for the tolerance.
 * \return
 * zCVecIsTol() and zCVecIsTiny() return a boolean value.
 */
__ZM_EXPORT bool zCVecIsTol(const zCVec v, double tol);
#define zCVecIsTiny(v) zCVecIsTol( v, zTOL )

/*! \brief split a complex vector into real and imaginary vectors.
 *
 * zCVecToReImVec() splits a complex vector \a cvec into a vector of real numbers \a rvec and a complex
 * vector of the other numbers \a ivec, which are paired as conjugates by zCVecConjPair(). A component
 * of \a cvec is regarded as a real number by zComplexIsReal() with the tolerance \a tol, so that the
 * result does not depend on the scale of \a cvec.
 * \return
 * zCVecToReImVec() returns the false value if it fails to allocate memory or to pair the complex numbers.
 */
__ZM_EXPORT bool zCVecToReImVec(const zCVec cvec, zVec *rvec, zCVec *ivec, double tol);

/*! \brief reorder a complex vector as co-conjugate numbers are paired as adjacencies.
 *
 * zCVecConjPair() reorders a complex vector \a v so that conjugate numbers are adjacent to each other.
 * Two complex numbers are regarded as conjugate by zComplexCoconj() with the tolerance \a tol.
 * \return
 * zCVecConjPair() returns a pointer \a v, or the null pointer if the size of \a v is odd or a number
 * that has no conjugate counterpart is found.
 */
__ZM_EXPORT zCVec zCVecConjPair(zCVec v, double tol);

/*! \brief basic arithmetics for the complex vector.
 *
 * zCVecAddNC() and zCVecAdd() add two complex vectors \a v1 and \a v2, and puts the result into \a v.
 *
 * zCVecSubNC() and zCVecSub() subtract \a v2 from \a v1, and puts the result into \a v.
 *
 * zCVecRevNC() and zCVecRev() reverse \a v1, and puts the result into \a v.
 *
 * zCVecMulNC() and zCVecMul() multiply \a v1 by a scalar value \a k, and puts the result into \a v.
 *
 * zCVecDivNC() and zCVecDiv() divide \a v1 by a scalar value \a k, and puts the result into \a v.
 * zCVecDiv() returns the null pointer if \a k is exactly zero.
 *
 * zCVecCMulNC() and zCVecCMul() multiply \a v1 by a complex number \a z, and puts the result into \a v.
 *
 * zCVecCDivNC() and zCVecCDiv() divide \a v1 by a complex number \a z, and puts the result into \a v.
 * Each component is divided by zComplexCDiv(). They return the null pointer if \a z is zero.
 *
 * zCVecAddNCDRC() and zCVecAddDRC() directly add \a v2 to \a v1.
 *
 * zCVecSubNCDRC() and zCVecSubDRC() directly subtract \a v2 from \a v1.
 *
 * zCVecRevNCDRC() and zCVecRevDRC() directly reverse \a v.
 *
 * zCVecMulNCDRC() and zCVecMulDRC() directly multiply \a v by a scalar value \a k.
 *
 * zCVecDivNCDRC() and zCVecDivDRC() directly divide \a v by a scalar value \a k.
 *
 * zCVecCMulNCDRC() and zCVecCMulDRC() directly multiply \a v by a complex number \a z.
 *
 * zCVecCDivNCDRC() and zCVecCDivDRC() directly divide \a v by a complex number \a z.
 * \return
 * These functions return a pointer to the result.
 * \notes
 * The NC-type functions do not check the size consistency.
 * If it is not urgent and you are not hasty, you should not use them.
 */
__ZM_EXPORT zCVec zCVecAddNC(const zCVec v1, const zCVec v2, zCVec v);
__ZM_EXPORT zCVec zCVecSubNC(const zCVec v1, const zCVec v2, zCVec v);
__ZM_EXPORT zCVec zCVecRevNC(const zCVec v1, zCVec v);
__ZM_EXPORT zCVec zCVecMulNC(const zCVec v1, double k, zCVec v);
__ZM_EXPORT zCVec zCVecDivNC(const zCVec v1, double k, zCVec v);
__ZM_EXPORT zCVec zCVecCMulNC(const zCVec v1, const zComplex *z, zCVec v);
__ZM_EXPORT zCVec zCVecCDivNC(const zCVec v1, const zComplex *z, zCVec v);
__ZM_EXPORT zCVec zCVecCatNC(const zCVec v1, const zComplex *z, const zCVec v2, zCVec v);

__ZM_EXPORT zCVec zCVecAdd(const zCVec v1, const zCVec v2, zCVec v);
__ZM_EXPORT zCVec zCVecSub(const zCVec v1, const zCVec v2, zCVec v);
__ZM_EXPORT zCVec zCVecRev(const zCVec v1, zCVec v);
__ZM_EXPORT zCVec zCVecMul(const zCVec v1, double k, zCVec v);
__ZM_EXPORT zCVec zCVecDiv(const zCVec v1, double k, zCVec v);
__ZM_EXPORT zCVec zCVecCMul(const zCVec v1, const zComplex *z, zCVec v);
__ZM_EXPORT zCVec zCVecCDiv(const zCVec v1, const zComplex *z, zCVec v);
__ZM_EXPORT zCVec zCVecCat(const zCVec v1, const zComplex *z, const zCVec v2, zCVec v);

#define zCVecAddNCDRC(v1,v2)   zCVecAddNC( v1, v2, v1 )
#define zCVecSubNCDRC(v1,v2)   zCVecSubNC( v1, v2, v1 )
#define zCVecRevNCDRC(v)       zCVecRevNC( v, v )
#define zCVecMulNCDRC(v,z)     zCVecMulNC( v, z, v )
#define zCVecDivNCDRC(v,z)     zCVecDivNC( v, z, v )
#define zCVecCMulNCDRC(v,z)    zCVecCMulNC( v, z, v )
#define zCVecCDivNCDRC(v,z)    zCVecCDivNC( v, z, v )
#define zCVecCatNCDRC(v1,z,v2) zCVecCatNC( v1, z, v2, v1 )

#define zCVecAddDRC(v1,v2)     zCVecAdd( v1, v2, v1 )
#define zCVecSubDRC(v1,v2)     zCVecSub( v1, v2, v1 )
#define zCVecRevDRC(v)         zCVecRev( v, v )
#define zCVecMulDRC(v,z)       zCVecMul( v, z, v )
#define zCVecDivDRC(v,z)       zCVecDiv( v, z, v )
#define zCVecCMulDRC(v,z)      zCVecCMul( v, z, v )
#define zCVecCDivDRC(v,z)      zCVecCDiv( v, z, v )
#define zCVecCatDRC(v1,z,v2)   zCVecCat( v1, z, v2, v1 )

/*! \brief inner product of two complex vectors.
 *
 * \return
 * zCVecInnerProdNC() and zCVecInnerProd() calculates the inner products of two complex vectors
 * \a v1 and \a v2.
 * \notes
 * zCVecInnerProdNC() does not check the size consistency between \a v1 and \a v2. If it is not
 * urgent and you are not hasty, you should use zCVecInnerProd().
 */
__ZM_EXPORT zComplex *zCVecInnerProdNC(const zCVec v1, const zCVec v2, zComplex *z);
__ZM_EXPORT zComplex *zCVecInnerProd(const zCVec v1, const zCVec v2, zComplex *z);

/*! \brief normalize vector.
 *
 * zCVecSqrNorm() calculates the squared norm of a complex vector \a v. zCVecNorm() calculates
 * the norm of \a v. Even if the squared norm underflows or overflows, zCVecNorm() computes the norm
 * accurately by scaling \a v by a power of two.
 *
 * zCVecNormalize() normalizes a complex vector \a src, namely, divides it by the norm of itself,
 * and puts the result into \a dest.
 *
 * zCVecNormalizeDRC() directly normalizes a complex vector \a v.
 *
 * If the norm of \a src is not greater than \a tol, they do not normalize it, regarding it as a zero
 * vector, and set all components of \a dest for zeros. If zero or a negative value is given for \a tol,
 * zTOL is adopted instead. See also zRawVecNormalize().
 * \return
 * zCVecSqrNorm() and zCVecNorm() return the calculated value.
 *
 * zCVecNormalize() and zCVecNormalizeDRC() return a pointer to the result, or the null pointer if
 * the norm of the vector is not greater than the tolerance or the sizes of \a src and \a dest are
 * different.
 */
__ZM_EXPORT double zCVecSqrNorm(const zCVec v);
__ZM_EXPORT double zCVecNorm(const zCVec v);
__ZM_EXPORT zCVec zCVecNormalize(const zCVec src, double tol, zCVec dest);
#define zCVecNormalizeDRC(v,tol) zCVecNormalize(v,tol,v)

/*! \brief check if a complex number is included in a complex vector with a tolerance. */
#define zCVecValIsIncluded(v,c,tol) zComplexValIsIncluded( zCVecBufNC(v), zCVecSizeNC(v), c, tol )
/*! \brief check if conjugate of a complex number is included in a complex vector with a tolerance. */
#define zCVecValConjIsIncluded(v,c,tol) zComplexValConjIsIncluded( zCVecBufNC(v), zCVecSizeNC(v), c, tol )

/*! \brief print a complex vector.
 *
 * zCVecFPrint() prints components of a complex vector \a v to the current position of a file \a fp
 * in the following format:
 *  n ( z1 z2 z3 ... zn )
 *
 * zCVecPrint() prints components of \a v in the same format to the standard output.
 * \return
 * zCVecFPrint() and zCVecPrint() return no values.
 */
__ZM_EXPORT void zCVecFPrint(FILE *fp, const zCVec v);
#define zCVecPrint(v) zCVecFPrint( stdout, v )

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace complexvec {
inline zCVec alloc(int size){ return zCVecAlloc( size ); }
inline void free(zCVec v){ zCVecFree( v ); }
inline zCVec zero(zCVec v){ return zCVecZero( v ); }
inline zCVec touchup(zCVec v, double tol){ return zCVecTouchup( v, tol ); }
inline zCVec copy(const zCVec src, zCVec dest){ return zCVecCopy( src, dest ); }
inline zCVec clone(const zCVec src){ return zCVecClone( src ); }
inline zCVec vecToCVec(const zVec v, zCVec cv){ return zVecToCVec( v, cv ); }
inline zVec toReVec(const zCVec cv, zVec rv){ return zCVecToReVec( cv, rv ); }
inline zVec toImVec(const zCVec cv, zVec iv){ return zCVecToImVec( cv, iv ); }
inline bool toReImVec(const zCVec cv, zVec *rv, zCVec *iv, double tol){ return zCVecToReImVec( cv, rv, iv, tol ); }
inline zCVec randUniform(zCVec v, double rmin, double imin, double rmax, double imax){ return zCVecRandUniform( v, rmin, imin, rmax, imax ); }
inline bool match(const zCVec v1, const zCVec v2){ return zCVecMatch( v1, v2 ); }
inline bool equal(const zCVec v1, const zCVec v2, double tol){ return zCVecEqual( v1, v2, tol ); }
inline bool isTol(const zCVec v, double tol){ return zCVecIsTol( v, tol ); }
inline bool isTiny(const zCVec v){ return zCVecIsTiny( v ); }
inline zCVec conjPair(zCVec v, double tol){ return zCVecConjPair( v, tol ); }
inline zCVec add(const zCVec v1, const zCVec v2, zCVec v){ return zCVecAdd( v1, v2, v ); }
inline zCVec sub(const zCVec v1, const zCVec v2, zCVec v){ return zCVecSub( v1, v2, v ); }
inline zCVec rev(const zCVec v1, zCVec v){ return zCVecRev( v1, v ); }
inline zCVec mul(const zCVec v1, double k, zCVec v){ return zCVecMul( v1, k, v ); }
inline zCVec div(const zCVec v1, double k, zCVec v){ return zCVecDiv( v1, k, v ); }
inline zCVec mul(const zCVec v1, const zComplex *z, zCVec v){ return zCVecCMul( v1, z, v ); }
inline zCVec div(const zCVec v1, const zComplex *z, zCVec v){ return zCVecCDiv( v1, z, v ); }
inline zCVec cat(const zCVec v1, const zComplex *z, const zCVec v2, zCVec v){ return zCVecCat( v1, z, v2, v ); }
inline zCVec add(zCVec v1, const zCVec v2){ return zCVecAddDRC( v1, v2 ); }
inline zCVec sub(zCVec v1, const zCVec v2){ return zCVecSubDRC( v1, v2 ); }
inline zCVec rev(zCVec v){ return zCVecRevDRC( v ); }
inline zCVec mul(zCVec v, double k){ return zCVecMulDRC( v, k ); }
inline zCVec div(zCVec v, double k){ return zCVecDivDRC( v, k ); }
inline zCVec mul(zCVec v, const zComplex *z){ return zCVecCMulDRC( v, z ); }
inline zCVec div(zCVec v, const zComplex *z){ return zCVecCDivDRC( v, z ); }
inline zCVec cat(zCVec v1, const zComplex *z, const zCVec v2){ return zCVecCatDRC( v1, z, v2 ); }
inline zComplex *innerProd(const zCVec v1, const zCVec v2, zComplex *z){ return zCVecInnerProd( v1, v2, z ); }
inline double sqrNorm(const zCVec v){ return zCVecSqrNorm( v ); }
inline double norm(const zCVec v){ return zCVecNorm( v ); }
inline zCVec normalize(const zCVec src, double tol, zCVec dest){ return zCVecNormalize( src, tol, dest ); }
inline zCVec normalize(zCVec v, double tol){ return zCVecNormalizeDRC( v, tol ); }
inline void fprint(FILE *fp, const zCVec v){ zCVecFPrint( fp, v ); }
inline void print(const zCVec v){ zCVecPrint( v ); }
} } /* namespace zm::complexvec */

/* C++ methods */
inline void *zCVecStruct::operator new(size_t size){
  void *ptr;
  if( !( ptr = zAlloc( char, size ) ) ){
    ZALLOCERROR();
    throw std::bad_alloc();
  }
  return ptr;
}
inline void *zCVecStruct::operator new(size_t, void *ptr) noexcept{ return ptr; }
inline void zCVecStruct::operator delete(void *ptr) noexcept{ free( ptr ); }
inline void zCVecStruct::operator delete(void *, void *) noexcept{}
inline zCVecStruct::zCVecStruct(const zVecStruct &v) : zCVecStruct( v.size ){ zVecToCVec( const_cast<zVec>(&v), this ); }
inline zComplex &zCVecStruct::operator[](int pos){ return *zCVecElemNC( this, pos ); }
inline const zComplex &zCVecStruct::operator[](int pos) const{ return *zCVecElemNC( this, pos ); }
inline zCVec zCVecStruct::zero(){ return zCVecZero( this ); }
inline zCVec zCVecStruct::touchup(double tol){ return zCVecTouchup( this, tol ); }
inline zCVec zCVecStruct::randUniform(double rmin, double imin, double rmax, double imax){ return zCVecRandUniform( this, rmin, imin, rmax, imax ); }
inline void _zCVecStructCheckSize(const zCVecStruct &v1, const zCVecStruct &v2, const char *op){
  if( !zCVecSizeEqual( &v1, &v2 ) )
    throw zm::size_mismatch( std::string( "zCVecStruct::" ) + op + ": size mismatch" );
}
inline void _zCVecStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zCVecStruct::operator" ) + op + ": division by zero" );
}
inline void _zCVecStructCheckDiv(const zComplex &z, const char *op){
  if( z.re == 0 && z.im == 0 )
    throw zm::zero_division( std::string( "zCVecStruct::operator" ) + op + ": division by zero" );
}
inline zCVecStruct &zCVecStruct::operator=(const zCVecStruct &src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE ){
    zCVecStruct tmp( src.size );
    zCVecCopyNC( const_cast<zCVec>(&src), &tmp );
    tmp.moveto( *this );
  } else{
    _zCVecStructCheckSize( *this, src, "operator=" );
    zCVecCopyNC( const_cast<zCVec>(&src), this );
  }
  return *this;
}
inline zCVecStruct &zCVecStruct::operator=(zCVecStruct &&src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE )
    src.moveto( *this );
  else{
    _zCVecStructCheckSize( *this, src, "operator=" );
    zCVecCopyNC( &src, this );
  }
  return *this;
}
inline zCVecStruct &zCVecStruct::operator+=(const zCVecStruct &v){
  _zCVecStructCheckSize( *this, v, "operator+=" );
  zCVecAddNCDRC( this, const_cast<zCVec>(&v) );
  return *this;
}
inline zCVecStruct &zCVecStruct::operator-=(const zCVecStruct &v){
  _zCVecStructCheckSize( *this, v, "operator-=" );
  zCVecSubNCDRC( this, const_cast<zCVec>(&v) );
  return *this;
}
inline zCVecStruct &zCVecStruct::operator*=(double k){
  zCVecMulNCDRC( this, k );
  return *this;
}
inline zCVecStruct &zCVecStruct::operator/=(double k){
  _zCVecStructCheckDiv( k, "/=" );
  zCVecDivNCDRC( this, k );
  return *this;
}
inline zCVecStruct &zCVecStruct::operator*=(const zComplex &z){
  zCVecCMulNCDRC( this, &z );
  return *this;
}
inline zCVecStruct &zCVecStruct::operator/=(const zComplex &z){
  _zCVecStructCheckDiv( z, "/=" );
  zCVecCDivNCDRC( this, &z );
  return *this;
}
inline zCVec zCVecStruct::clone() const{ return zCVecClone( const_cast<zCVec>(this) ); }
inline bool zCVecStruct::equal(const zCVecStruct &v, double tol) const{ return zCVecEqual( const_cast<zCVec>(this), const_cast<zCVec>(&v), tol ); }
inline bool zCVecStruct::isTol(double tol) const{ return zCVecIsTol( const_cast<zCVec>(this), tol ); }
inline bool zCVecStruct::isIncluded(const zComplex &c, double tol) const{ return zCVecValIsIncluded( this, &c, tol ); }
inline bool zCVecStruct::conjIsIncluded(const zComplex &c, double tol) const{ return zCVecValConjIsIncluded( this, &c, tol ); }
inline zCVec zCVecStruct::conjPair(double tol){ return zCVecConjPair( this, tol ); }
inline zComplex zCVecStruct::innerProd(const zCVecStruct &v) const{
  zComplex z;
  _zCVecStructCheckSize( *this, v, "innerProd" );
  zCVecInnerProdNC( const_cast<zCVec>(this), const_cast<zCVec>(&v), &z );
  return z;
}
inline double zCVecStruct::sqrNorm() const{ return zCVecSqrNorm( const_cast<zCVec>(this) ); }
inline double zCVecStruct::norm() const{ return zCVecNorm( const_cast<zCVec>(this) ); }
inline zCVec zCVecStruct::normalize(double tol){ return zCVecNormalizeDRC( this, tol ); }
/* an rvalue owning its buffer is reused for the result; a borrowed one is not to overwrite the lent buffer. */
inline zCVecStruct operator-(const zCVecStruct &v){
  zCVecStruct ret( v.size );
  zCVecRevNC( const_cast<zCVec>(&v), &ret );
  return ret;
}
inline zCVecStruct operator-(zCVecStruct &&v){
  if( !zArrayIsAllocated( &v ) ) return -static_cast<const zCVecStruct &>( v );
  zCVecRevNCDRC( &v );
  return std::move( v );
}
inline zCVecStruct operator+(const zCVecStruct &v1, const zCVecStruct &v2){
  _zCVecStructCheckSize( v1, v2, "operator+" );
  zCVecStruct ret( v1.size );
  zCVecAddNC( const_cast<zCVec>(&v1), const_cast<zCVec>(&v2), &ret );
  return ret;
}
inline zCVecStruct operator+(zCVecStruct &&v1, const zCVecStruct &v2){
  if( !zArrayIsAllocated( &v1 ) ) return static_cast<const zCVecStruct &>( v1 ) + v2;
  return std::move( v1 += v2 );
}
inline zCVecStruct operator+(const zCVecStruct &v1, zCVecStruct &&v2){
  return std::move( v2 ) + v1;
}
inline zCVecStruct operator+(zCVecStruct &&v1, zCVecStruct &&v2){
  return zArrayIsAllocated( &v1 ) ? std::move( v1 ) + static_cast<const zCVecStruct &>( v2 ) : std::move( v2 ) + static_cast<const zCVecStruct &>( v1 );
}
inline zCVecStruct operator-(const zCVecStruct &v1, const zCVecStruct &v2){
  _zCVecStructCheckSize( v1, v2, "operator-" );
  zCVecStruct ret( v1.size );
  zCVecSubNC( const_cast<zCVec>(&v1), const_cast<zCVec>(&v2), &ret );
  return ret;
}
inline zCVecStruct operator-(zCVecStruct &&v1, const zCVecStruct &v2){
  if( !zArrayIsAllocated( &v1 ) ) return static_cast<const zCVecStruct &>( v1 ) - v2;
  return std::move( v1 -= v2 );
}
inline zCVecStruct operator-(const zCVecStruct &v1, zCVecStruct &&v2){
  if( !zArrayIsAllocated( &v2 ) ) return v1 - static_cast<const zCVecStruct &>( v2 );
  _zCVecStructCheckSize( v1, v2, "operator-" );
  zCVecSubNC( const_cast<zCVec>(&v1), &v2, &v2 );
  return std::move( v2 );
}
inline zCVecStruct operator-(zCVecStruct &&v1, zCVecStruct &&v2){
  return zArrayIsAllocated( &v1 ) ? std::move( v1 ) - static_cast<const zCVecStruct &>( v2 ) : static_cast<const zCVecStruct &>( v1 ) - std::move( v2 );
}
inline zCVecStruct operator*(const zCVecStruct &v, double k){
  zCVecStruct ret( v.size );
  zCVecMulNC( const_cast<zCVec>(&v), k, &ret );
  return ret;
}
inline zCVecStruct operator*(zCVecStruct &&v, double k){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zCVecStruct &>( v ) * k;
  return std::move( v *= k );
}
inline zCVecStruct operator*(double k, const zCVecStruct &v){ return v * k; }
inline zCVecStruct operator*(double k, zCVecStruct &&v){ return std::move( v ) * k; }
inline zCVecStruct operator/(const zCVecStruct &v, double k){
  _zCVecStructCheckDiv( k, "/" );
  zCVecStruct ret( v.size );
  zCVecDivNC( const_cast<zCVec>(&v), k, &ret );
  return ret;
}
inline zCVecStruct operator/(zCVecStruct &&v, double k){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zCVecStruct &>( v ) / k;
  return std::move( v /= k );
}
inline zCVecStruct operator*(const zCVecStruct &v, const zComplex &z){
  zCVecStruct ret( v.size );
  zCVecCMulNC( const_cast<zCVec>(&v), &z, &ret );
  return ret;
}
inline zCVecStruct operator*(zCVecStruct &&v, const zComplex &z){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zCVecStruct &>( v ) * z;
  return std::move( v *= z );
}
inline zCVecStruct operator*(const zComplex &z, const zCVecStruct &v){ return v * z; }
inline zCVecStruct operator*(const zComplex &z, zCVecStruct &&v){ return std::move( v ) * z; }
inline zCVecStruct operator/(const zCVecStruct &v, const zComplex &z){
  _zCVecStructCheckDiv( z, "/" );
  zCVecStruct ret( v.size );
  zCVecCDivNC( const_cast<zCVec>(&v), &z, &ret );
  return ret;
}
inline zCVecStruct operator/(zCVecStruct &&v, const zComplex &z){
  if( !zArrayIsAllocated( &v ) ) return static_cast<const zCVecStruct &>( v ) / z;
  return std::move( v /= z );
}
inline bool operator==(const zCVecStruct &v1, const zCVecStruct &v2){ return zCVecMatch( const_cast<zCVec>(&v1), const_cast<zCVec>(&v2) ); }
inline bool operator!=(const zCVecStruct &v1, const zCVecStruct &v2){ return !( v1 == v2 ); }
inline std::ostream &operator<<(std::ostream &stream, const zCVecStruct *v){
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

#endif /* __ZM_CVEC_H__ */

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_cmat - complex matrix class.
 */

#ifndef __ZM_CMAT_H__
#define __ZM_CMAT_H__

#include <zm/zm_mat.h>
#include <zm/zm_cvec.h>

/*! \struct zCMatStruct and zCMat
 * \brief complex matrix class.
 * \notes each element of a matrix (size=r*c) is in (0 - r-1,0 - c-1).
 *
 * In C++, the same operators with zCVecStruct are available for zCMatStruct (not for zCMat, which is
 * a pointer), and the assignment works in the same way. In addition, m * v and m1 * m2 return the
 * products of a complex matrix and a complex vector and of two complex matrices, respectively.
 * zCMatStruct(m) makes a complex matrix from a real matrix m (see zMatToCMat()).
 * stream << m prints a complex matrix pointed by m (const zCMatStruct *) in the same format with
 * zMatStruct.
 * The functions on complex matrices are also available in the namespace zm::complexmat in the
 * same way with zm::complexvec (see zCVecStruct), where zm::complexmat::mul() is also for
 * zCMulMatVec() and zCMulMatMat().
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY2_CLASS( _zCMatStruct, zComplex );
struct zCMatStruct;
typedef zCMatStruct* zCMat;
struct zCMatStruct : public _zCMatStruct {
  zCMatStruct() {}
  zCMatStruct(int _rowsize, int _colsize) : _zCMatStruct( _rowsize, _colsize ) { if( _rowsize > 0 && _colsize > 0 && !buf ) throw std::bad_alloc(); }
  zCMatStruct(int _rowsize, int _colsize, zComplex *_buf) : _zCMatStruct( _rowsize, _colsize, _buf ) {}
  explicit zCMatStruct(const zMatStruct &m);
  zCMatStruct(zCMatStruct &&src) noexcept;
  ~zCMatStruct() {}
  static void *operator new(size_t size);
  static void *operator new(size_t size, void *ptr) noexcept;
  static void operator delete(void *ptr) noexcept;
  static void operator delete(void *ptr, void *place) noexcept;
  bool isSqr() const;
  zComplex *operator[](int rowpos);
  const zComplex *operator[](int rowpos) const;
  zCMat zero();
  zCMat touchup(double tol=zTOL);
  zCMat randUniform(double rmin, double imin, double rmax, double imax);
  zCMatStruct &operator=(const zCMatStruct &src);
  zCMatStruct &operator=(zCMatStruct &&src);
  zCMatStruct &operator+=(const zCMatStruct &m);
  zCMatStruct &operator-=(const zCMatStruct &m);
  zCMatStruct &operator*=(double k);
  zCMatStruct &operator/=(double k);
  zCMatStruct &operator*=(const zComplex &z);
  zCMatStruct &operator/=(const zComplex &z);
  zCMat clone() const;
  zCVec getRow(int rowpos, zCVec v) const;
  zCVec getCol(int colpos, zCVec v) const;
  zCMat putRow(int rowpos, const zCVec v);
  zCMat putCol(int colpos, const zCVec v);
  bool equal(const zCMatStruct &m, double tol=zTOL) const;
  bool isTol(double tol=zTOL) const;
};
#else
ZEDA_DEF_ARRAY2_CLASS( zCMatStruct, zComplex );
typedef zCMatStruct* zCMat;
#endif /* __cplusplus */

__BEGIN_DECLS

#define zCMatRowSizeNC(m)        zArray2RowSize(m)
#define zCMatRowSize(m)          ( (m) ? zCMatRowSizeNC(m) : 0 )
#define zCMatColSizeNC(m)        zArray2ColSize(m)
#define zCMatColSize(m)          ( (m) ? zCMatColSizeNC(m) : 0 )
#define zCMatSetRowSizeNC(m,r)   ( zCMatRowSizeNC(m) = (r) )
#define zCMatSetRowSize(m,r)     ( (m) ? zCMatSetRowSizeNC(m,r) : 0 )
#define zCMatSetColSizeNC(m,c)   ( zCMatColSizeNC(m) = (c) )
#define zCMatSetColSize(m,c)     ( (m) ? zCMatSetColSizeNC(m,c) : 0 )

#define zCMatSetSizeNC(m,r,c) do{\
  zCMatSetRowSizeNC(m,r);\
  zCMatSetColSizeNC(m,c);\
} while(0)
#define zCMatSetSize(m,r,c) do{\
  zCMatSetRowSize(m,r);\
  zCMatSetColSize(m,c);\
} while(0)

#define zCMatRowSizeEqual(m1,m2)    ( zCMatRowSizeNC(m1) == zCMatRowSizeNC(m2) )
#define zCMatColSizeEqual(m1,m2)    ( zCMatColSizeNC(m1) == zCMatColSizeNC(m2) )
#define zCMatSizeEqual(m1,m2)       ( zCMatRowSizeEqual(m1,m2) && zCMatColSizeEqual(m1,m2) )
#define zCMatColCVecSizeEqual(m,v)  ( zCMatColSizeNC(m) == zCVecSizeNC(v) )
#define zCMatRowCVecSizeEqual(m,v)  ( zCMatRowSizeNC(m) == zCVecSizeNC(v) )
#define zCMatRowColSizeEqual(m1,m2) ( zCMatRowSizeNC(m1) == zCMatColSizeNC(m2) )
#define zCMatColRowSizeEqual(m1,m2) zCMatRowColSizeEqual(m2,m1)
#define zCMatIsSqr(m)               zCMatRowColSizeEqual(m,m)

/*! \brief pointer to the array buffer of a complex matrix. */
#define zCMatBufNC(m)      zArrayBuf(m)
#define zCMatBuf(m)        ( (m) ? zCMatBufNC(m) : NULL )
/*! \brief pointer to the \a r th row array buffer of a complex matrix. */
#define zCMatRowBufNC(m,r) zArray2RowBufNC( m, r )
#define zCMatRowBuf(m,r)   ( (m) ? zCMatRowBufNC(m,r) : NULL )

/*! \brief retrieve and set an element of a complex matrix.
 *
 * zCMatElem() returns the component at \a r th row and \a c th column of a complex matrix \a m.
 *
 * zCMatSetElem() sets the component at \a r th row and \a c th column of a complex matrix \a m
 * for a scalar value \a value.
 * \return
 * zCMatElem() and zCMatSetElem() return the address of the component at \a r th row and \a c th
 * column of \a m.
 */
#define zCMatElemNC(m,r,c)      zArray2ElemNC(m,r,c)
#define zCMatElem(m,r,c)        zArray2Elem(m,r,c)
#define zCMatSetElemNC(m,r,c,e) zArray2SetElemNC(m,r,c,e)
#define zCMatSetElem(m,r,c,e)   zArray2SetElem(m,r,c,e)

/*! \brief allocate, free and zero a complex matrix.
 *
 * zCMatAlloc() allocates memory for a new matrix with the size \a row times \a col.
 *
 * zCMatAllocSqr() allocates memory for a new square complex matrix with the size \a size times \a size.
 *
 * zCMatFree() frees the memory allocated for a complex matrix \a m.
 *
 * zCMatZero() sets all components of a complex matrix \a m for zeros.
 * \return
 * zCMatAlloc() and zCMatAllocSqr() return a pointer to the newly allocated memory area.
 *
 * zCMatFree() returns no value.
 *
 * zCMatZero() returns a pointer \a m.
 */
__ZM_EXPORT zCMat zCMatAlloc(int row, int col);
#define zCMatAllocSqr(s) zCMatAlloc( (s), (s) )
__ZM_EXPORT void zCMatFree(zCMat m);
__ZM_EXPORT zCMat zCMatZero(zCMat m);

/*! \brief touchup a complex matrix.
 *
 * zCVecTouchup() replaces real part or imaginary part of all components of a complex matrix \a m
 * with zero if either value relative to the other part is smaller than \a tol.
 * \return
 * zCMatTouchup() returns the pointer \a m.
 */
__ZM_EXPORT zCMat zCMatTouchup(zCMat m, double tol);

/*! \brief create a random complex matrix with a uniform range. */
__ZM_EXPORT zCMat zCMatRandUniform(zCMat m, double rmin, double imin, double rmax, double imax);
/*! \brief create a complex random matrix with range matrices. */
__ZM_EXPORT zCMat zCMatRand(zCMat m, zCMat min, zCMat max);

/*! \brief copy a complex  matrix.
 *
 * zCMatCopyNC() copies a complex matrix \a src to the other \a dest without checking the size
 * consistency between \a src and \a dest.
 *
 * zCMatCopy() copies a complex matrix \a src to the other \a dest.
 *
 * zCMatClone() creates a clone of a complex matrix \a m, namely, allocates memory and copies \a m to it.
 * \return
 * zCMatCopyNC() returns a pointer \a dest.
 *
 * zCMatCopy() returns a pointer \a dest if succeedings, or the null pointer if the size of \a src and
 * \a dest are different.
 *
 * zCMatClone() returns a pointer to the newly created matrix.
 * \notes
 * Since zCMatCopyNC() does not check the size consistency, anything might happen if the size of \a src
 * and \a dest are different. If it is not urgent and you are not hasty, you should use zCMatCopy() for
 * safety.
 */
__ZM_EXPORT zCMat zCMatCopyNC(const zCMat src, zCMat dest);
__ZM_EXPORT zCMat zCMatCopy(const zCMat src, zCMat dest);
__ZM_EXPORT zCMat zCMatClone(const zCMat src);

/*! \brief convert a real matrix to a complex matrix. */
__ZM_EXPORT zCMat zMatToCMat(const zMat m, zCMat cm);

/*! \brief abstract and put row/column vector of a complex matrix.
 *
 * zCMatRowNC() abstracts the \a row th row vector of a complex matrix \a m and puts it into a complex
 * vector \a v without checking the size.
 * zCMatRow() abstracts the \a row th row vector of \a m and puts it into \a v.
 *
 * zCMatColNC() abstracts the \a col th column vector of \a m and puts it into \a v without checking
 * the size.
 * zCMatCol() abstracts the \a col th column vector of \a m and puts it into \a v.
 *
 * zCMatPutRowNC() puts the \a row th row vector of \a m for \a v without checking the size.
 * zCMatPutRow() puts the \a row th row vector of \a m for \a v.
 *
 * zCMatPutColNC() puts the \a col th column vector of \a m for \a v without checking the size.
 * zCMatPutCol() puts the \a col th column vector of \a m for \a v.
 * \return
 * zCMatRowNC(), zCMatColNC(), zCMatRow(), and zCMatCol() return a pointer to the abstracted vector.
 *
 * zCMatPutRowNC(), zCMatPutColNC(), zCMatPutRow(), and zCMatPutCol() return a pointer \a m.
 * \notes
 * If it is not urgent and you are not hasty, you'd better not use NC functions for safety.
 */
__ZM_EXPORT zCVec zCMatGetRowNC(const zCMat m, int row, zCVec v);
__ZM_EXPORT zCVec zCMatGetColNC(const zCMat m, int col, zCVec v);
__ZM_EXPORT zCVec zCMatGetRow(const zCMat m, int row, zCVec v);
__ZM_EXPORT zCVec zCMatGetCol(const zCMat m, int col, zCVec v);
__ZM_EXPORT zCMat zCMatPutRowNC(zCMat m, int row, const zCVec v);
__ZM_EXPORT zCMat zCMatPutColNC(zCMat m, int col, const zCVec v);
__ZM_EXPORT zCMat zCMatPutRow(zCMat m, int row, const zCVec v);
__ZM_EXPORT zCMat zCMatPutCol(zCMat m, int col, const zCVec v);

/*! \brief compare two complex matrices.
 *
 * zCMatMatch() checks if two complex matrices \a m1 and \a m2 exactly match with each other.
 * zCMatEqual() checks if \a m1 and \a m2 are equal. \a tol is the tolerance to regard two values as
 * the same.
 * \return
 * zCMatMatch() and zCMatEqual() return the true value if \a m1 matches or equals to \a m2, respectively,
 * or the false value otherwise.
 */
__ZM_EXPORT bool zCMatMatch(const zCMat m1, const zCMat m2);
__ZM_EXPORT bool zCMatEqual(const zCMat m1, const zCMat m2, double tol);

/*! \brief check if a complex matrix is tiny.
 *
 * zCMatIsTol() returns the true value if all components of a complex matrix \a m are less than \a tol.
 * Otherwise, the false value is returned.
 *
 * zCMatIsTiny() is the same with zCMatIsTol() except that it compares each component with zTOL, which
 * is defined in zm_misc.h as the tolerance.
 * \return
 * zCMatIsTol() and zCMatIsTiny() return a boolean value.
 */
__ZM_EXPORT bool zCMatIsTol(const zCMat m, double tol);
#define zCMatIsTiny(m) zCMatIsTol( (m), zTOL )

/*! \brief basic arithmetics for the complex matrix.
 *
 * zCMatAddNC() and zCMatAdd() add two complex matrices \a m1 and \a m2, and put the result into \a m.
 *
 * zCMatSubNC() and zCMatSub() subtract \a m2 from \a m1, and put the result into \a m.
 *
 * zCMatRevNC() and zCMatRev() reverse \a m1, and put the result into \a m.
 *
 * zCMatMulNC() and zCMatMul() multiply \a m1 by a real scalar value \a k, and put the result into \a m.
 *
 * zCMatDivNC() and zCMatDiv() divide \a m1 by \a k, and put the result into \a m.
 * zCMatDiv() returns the null pointer if \a k is exactly zero.
 *
 * zCMatCMulNC() and zCMatCMul() multiply \a m1 by a complex scalar value \a z, and put the result into \a m.
 *
 * zCMatCDivNC() and zCMatCDiv() divide \a m1 by \a z, and put the result into \a m.
 * Each component is divided by zComplexCDiv(). They return the null pointer if \a z is zero.
 *
 * zCMatAddNCDRC() and zCMatAddDRC() directly add \a m2 to \a m1.
 *
 * zCMatSubNCDRC() and zCMatSubDRC() directly subtract \a m2 from \a m1.
 *
 * zCMatRevNCDRC() and zCMatRevDRC() directly reverse \a m.
 *
 * zCMatMulNCDRC() and zCMatMulDRC() directly multiply \a m by \a k.
 *
 * zCMatDivNCDRC() and zCMatDivDRC() directly divide \a m by \a k.
 *
 * zCMatCMulNCDRC() and zCMatCMulDRC() directly multiply \a m by \a z.
 *
 * zCMatCDivNCDRC() and zCMatCDivDRC() directly divide \a m by \a z.
 * \return
 * These functions return a pointer to the result.
 * \notes
 * NC-type functions do calculation without checking the size consistency. If it is not urgent and
 * you are not hasty, you should not use them.
 */
__ZM_EXPORT zCMat zCMatAddNC(const zCMat m1, const zCMat m2, zCMat m);
__ZM_EXPORT zCMat zCMatSubNC(const zCMat m1, const zCMat m2, zCMat m);
__ZM_EXPORT zCMat zCMatRevNC(const zCMat m1, zCMat m);
__ZM_EXPORT zCMat zCMatMulNC(const zCMat m1, double k, zCMat m);
__ZM_EXPORT zCMat zCMatDivNC(const zCMat m1, double k, zCMat m);
__ZM_EXPORT zCMat zCMatCMulNC(const zCMat m1, const zComplex *z, zCMat m);
__ZM_EXPORT zCMat zCMatCDivNC(const zCMat m1, const zComplex *z, zCMat m);

__ZM_EXPORT zCMat zCMatAdd(const zCMat m1, const zCMat m2, zCMat m);
__ZM_EXPORT zCMat zCMatSub(const zCMat m1, const zCMat m2, zCMat m);
__ZM_EXPORT zCMat zCMatRev(const zCMat m1, zCMat m);
__ZM_EXPORT zCMat zCMatMul(const zCMat m1, double k, zCMat m);
__ZM_EXPORT zCMat zCMatDiv(const zCMat m1, double k, zCMat m);
__ZM_EXPORT zCMat zCMatCMul(const zCMat m1, const zComplex *z, zCMat m);
__ZM_EXPORT zCMat zCMatCDiv(const zCMat m1, const zComplex *z, zCMat m);

#define zCMatAddNCDRC(m1,m2) zCMatAddNC( (m1), (m2), (m1) )
#define zCMatSubNCDRC(m1,m2) zCMatSubNC( (m1), (m2), (m1) )
#define zCMatRevNCDRC(m)     zCMatRevNC( (m), (m) )
#define zCMatMulNCDRC(m,k)   zCMatMulNC( (m), (k) , (m) )
#define zCMatDivNCDRC(m,k)   zCMatDivNC( (m), (k) , (m) )
#define zCMatCMulNCDRC(m,z)  zCMatCMulNC( (m), (z) , (m) )
#define zCMatCDivNCDRC(m,z)  zCMatCDivNC( (m), (z) , (m) )

#define zCMatAddDRC(m1,m2)   zCMatAdd( (m1), (m2), (m1) )
#define zCMatSubDRC(m1,m2)   zCMatSub( (m1), (m2), (m1) )
#define zCMatRevDRC(m)       zCMatRev( (m), (m) )
#define zCMatMulDRC(m,k)     zCMatMul( (m), (k), (m) )
#define zCMatDivDRC(m,k)     zCMatDiv( (m), (k), (m) )
#define zCMatCMulDRC(m,z)    zCMatCMul( (m), (z), (m) )
#define zCMatCDivDRC(m,z)    zCMatCDiv( (m), (z), (m) )

/*! \brief multiply a complex matrix and a complex vector, or of two matrices.
 *
 * zCMulMatVecNC() and zCMulMatVec() multiply a column complex vector \a v1 by a complex matrix \a m,
 * and put the result into \a v.
 * zCMulMatMatNC() and zCMulMatMat() multiply a complex matrix \a m2 by another \a m1 from leftside,
 * and put the result into \a m.
 * zCMulMatVecNC() and zCMulMatMatNC() do calculation without checking size consistency of vectors and
 * matrices.
 * \a v has to be different from \a v1, and \a m has to be different from \a m1 and \a m2.
 * \return
 * These functions return a pointer to the result. zCMulMatVec() and zCMulMatMat() return the null
 * pointer if the sizes are not consistent.
 */
__ZM_EXPORT zCVec zCMulMatVecNC(const zCMat m, const zCVec v1, zCVec v);
__ZM_EXPORT zCVec zCMulMatVec(const zCMat m, const zCVec v1, zCVec v);
__ZM_EXPORT zCMat zCMulMatMatNC(const zCMat m1, const zCMat m2, zCMat m);
__ZM_EXPORT zCMat zCMulMatMat(const zCMat m1, const zCMat m2, zCMat m);

/*! \brief print a complex matrix to a file.
 *
 * zCMatFPrint() prints contents of a complex matrix \a m to current position of the file \a f in the
 * following format:
 *  (r, c) {
 *   z11 z12 ... z1c
 *   z21 z22 ... z2c
 *    .   .  .    .
 *    .   .   .   .
 *    .   .    .  .
 *   zr1 zr2 ... zrc
 *  }
 * where \a r and \a c are row and column size of matrix respectively.
 *
 * zCMatPrint() prints the contents of a complex matrix \a m to the standard output.
 * \return
 * zCMatFPrint() and zCMatPrint() return no values.
 */
__ZM_EXPORT void zCMatFPrint(FILE *fp, const zCMat m);
#define zCMatPrint(m) zCMatFPrint( stdout, (m) )

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace complexmat {
inline zCMat alloc(int rowsize, int colsize){ return zCMatAlloc( rowsize, colsize ); }
inline zCMat allocSqr(int size){ return zCMatAllocSqr( size ); }
inline void free(zCMat m){ zCMatFree( m ); }
inline zCMat zero(zCMat m){ return zCMatZero( m ); }
inline zCMat touchup(zCMat m, double tol){ return zCMatTouchup( m, tol ); }
inline zCMat randUniform(zCMat m, double rmin, double imin, double rmax, double imax){ return zCMatRandUniform( m, rmin, imin, rmax, imax ); }
inline zCMat rand(zCMat m, const zCMat min, const zCMat max){ return zCMatRand( m, min, max ); }
inline zCMat copy(const zCMat src, zCMat dest){ return zCMatCopy( src, dest ); }
inline zCMat clone(const zCMat src){ return zCMatClone( src ); }
inline zCMat matToCMat(const zMat m, zCMat cm){ return zMatToCMat( m, cm ); }
inline zCVec getRow(const zCMat m, int row, zCVec v){ return zCMatGetRow( m, row, v ); }
inline zCVec getCol(const zCMat m, int col, zCVec v){ return zCMatGetCol( m, col, v ); }
inline zCMat putRow(zCMat m, int row, const zCVec v){ return zCMatPutRow( m, row, v ); }
inline zCMat putCol(zCMat m, int col, const zCVec v){ return zCMatPutCol( m, col, v ); }
inline bool match(const zCMat m1, const zCMat m2){ return zCMatMatch( m1, m2 ); }
inline bool equal(const zCMat m1, const zCMat m2, double tol){ return zCMatEqual( m1, m2, tol ); }
inline bool isTol(const zCMat m, double tol){ return zCMatIsTol( m, tol ); }
inline bool isTiny(const zCMat m){ return zCMatIsTiny( m ); }
inline zCMat add(const zCMat m1, const zCMat m2, zCMat m){ return zCMatAdd( m1, m2, m ); }
inline zCMat sub(const zCMat m1, const zCMat m2, zCMat m){ return zCMatSub( m1, m2, m ); }
inline zCMat rev(const zCMat m1, zCMat m){ return zCMatRev( m1, m ); }
inline zCMat mul(const zCMat m1, double k, zCMat m){ return zCMatMul( m1, k, m ); }
inline zCMat div(const zCMat m1, double k, zCMat m){ return zCMatDiv( m1, k, m ); }
inline zCMat mul(const zCMat m1, const zComplex *z, zCMat m){ return zCMatCMul( m1, z, m ); }
inline zCMat div(const zCMat m1, const zComplex *z, zCMat m){ return zCMatCDiv( m1, z, m ); }
inline zCMat add(zCMat m1, const zCMat m2){ return zCMatAddDRC( m1, m2 ); }
inline zCMat sub(zCMat m1, const zCMat m2){ return zCMatSubDRC( m1, m2 ); }
inline zCMat rev(zCMat m){ return zCMatRevDRC( m ); }
inline zCMat mul(zCMat m, double k){ return zCMatMulDRC( m, k ); }
inline zCMat div(zCMat m, double k){ return zCMatDivDRC( m, k ); }
inline zCMat mul(zCMat m, const zComplex *z){ return zCMatCMulDRC( m, z ); }
inline zCMat div(zCMat m, const zComplex *z){ return zCMatCDivDRC( m, z ); }
inline zCVec mul(const zCMat m, const zCVec v1, zCVec v){ return zCMulMatVec( m, v1, v ); }
inline zCMat mul(const zCMat m1, const zCMat m2, zCMat m){ return zCMulMatMat( m1, m2, m ); }
inline void fprint(FILE *fp, const zCMat m){ zCMatFPrint( fp, m ); }
inline void print(const zCMat m){ zCMatPrint( m ); }
} } /* namespace zm::complexmat */

/* C++ methods */
inline void *zCMatStruct::operator new(size_t size){
  void *ptr;
  if( !( ptr = zAlloc( char, size ) ) ){
    ZALLOCERROR();
    throw std::bad_alloc();
  }
  return ptr;
}
inline void *zCMatStruct::operator new(size_t, void *ptr) noexcept{ return ptr; }
inline void zCMatStruct::operator delete(void *ptr) noexcept{ free( ptr ); }
inline void zCMatStruct::operator delete(void *, void *) noexcept{}
inline zCMatStruct::zCMatStruct(const zMatStruct &m) : zCMatStruct( m.size[0], m.size[1] ){ zMatToCMat( const_cast<zMat>(&m), this ); }
inline bool zCMatStruct::isSqr() const{ return zCMatIsSqr( this ); }
inline zComplex *zCMatStruct::operator[](int rowpos){ return zCMatRowBufNC( this, rowpos ); }
inline const zComplex *zCMatStruct::operator[](int rowpos) const{ return zCMatRowBufNC( this, rowpos ); }
inline zCMat zCMatStruct::zero(){ return zCMatZero( this ); }
inline zCMat zCMatStruct::touchup(double tol){ return zCMatTouchup( this, tol ); }
inline zCMat zCMatStruct::randUniform(double rmin, double imin, double rmax, double imax){ return zCMatRandUniform( this, rmin, imin, rmax, imax ); }
inline void _zCMatStructCheckSize(const zCMatStruct &m1, const zCMatStruct &m2, const char *op){
  if( !zCMatSizeEqual( &m1, &m2 ) )
    throw zm::size_mismatch( std::string( "zCMatStruct::operator" ) + op + ": size mismatch" );
}
inline void _zCMatStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zCMatStruct::operator" ) + op + ": division by zero" );
}
inline void _zCMatStructCheckDiv(const zComplex &z, const char *op){
  if( z.re == 0 && z.im == 0 )
    throw zm::zero_division( std::string( "zCMatStruct::operator" ) + op + ": division by zero" );
}
inline void _zCMatStructMove(zCMatStruct &src, zCMatStruct &dest) noexcept{
  zArray2Free( &dest );
  dest.mode = src.mode;
  dest.capacity[0] = src.capacity[0]; dest.capacity[1] = src.capacity[1];
  dest.size[0] = src.size[0]; dest.size[1] = src.size[1];
  dest.buf = src.buf;
  zArray2Init( &src );
}
inline zCMatStruct::zCMatStruct(zCMatStruct &&src) noexcept : _zCMatStruct(){ _zCMatStructMove( src, *this ); }
inline zCMatStruct &zCMatStruct::operator=(const zCMatStruct &src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE ){
    zCMatStruct tmp( src.size[0], src.size[1] );
    zCMatCopyNC( const_cast<zCMat>(&src), &tmp );
    _zCMatStructMove( tmp, *this );
  } else{
    _zCMatStructCheckSize( *this, src, "=" );
    zCMatCopyNC( const_cast<zCMat>(&src), this );
  }
  return *this;
}
inline zCMatStruct &zCMatStruct::operator=(zCMatStruct &&src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE )
    _zCMatStructMove( src, *this );
  else{
    _zCMatStructCheckSize( *this, src, "=" );
    zCMatCopyNC( &src, this );
  }
  return *this;
}
inline zCMatStruct &zCMatStruct::operator+=(const zCMatStruct &m){
  _zCMatStructCheckSize( *this, m, "+=" );
  zCMatAddNCDRC( this, const_cast<zCMat>(&m) );
  return *this;
}
inline zCMatStruct &zCMatStruct::operator-=(const zCMatStruct &m){
  _zCMatStructCheckSize( *this, m, "-=" );
  zCMatSubNCDRC( this, const_cast<zCMat>(&m) );
  return *this;
}
inline zCMatStruct &zCMatStruct::operator*=(double k){
  zCMatMulNCDRC( this, k );
  return *this;
}
inline zCMatStruct &zCMatStruct::operator/=(double k){
  _zCMatStructCheckDiv( k, "/=" );
  zCMatDivNCDRC( this, k );
  return *this;
}
inline zCMatStruct &zCMatStruct::operator*=(const zComplex &z){
  zCMatCMulNCDRC( this, &z );
  return *this;
}
inline zCMatStruct &zCMatStruct::operator/=(const zComplex &z){
  _zCMatStructCheckDiv( z, "/=" );
  zCMatCDivNCDRC( this, &z );
  return *this;
}
inline zCMat zCMatStruct::clone() const{ return zCMatClone( const_cast<zCMat>(this) ); }
inline zCVec zCMatStruct::getRow(int rowpos, zCVec v) const{ return zCMatGetRow( const_cast<zCMat>(this), rowpos, v ); }
inline zCVec zCMatStruct::getCol(int colpos, zCVec v) const{ return zCMatGetCol( const_cast<zCMat>(this), colpos, v ); }
inline zCMat zCMatStruct::putRow(int rowpos, const zCVec v){ return zCMatPutRow( this, rowpos, v ); }
inline zCMat zCMatStruct::putCol(int colpos, const zCVec v){ return zCMatPutCol( this, colpos, v ); }
inline bool zCMatStruct::equal(const zCMatStruct &m, double tol) const{ return zCMatEqual( const_cast<zCMat>(this), const_cast<zCMat>(&m), tol ); }
inline bool zCMatStruct::isTol(double tol) const{ return zCMatIsTol( const_cast<zCMat>(this), tol ); }
/* an rvalue owning its buffer is reused for the result; a borrowed one is not to overwrite the lent buffer. */
inline zCMatStruct operator-(const zCMatStruct &m){
  zCMatStruct ret( m.size[0], m.size[1] );
  zCMatRevNC( const_cast<zCMat>(&m), &ret );
  return ret;
}
inline zCMatStruct operator-(zCMatStruct &&m){
  if( !zArrayIsAllocated( &m ) ) return -static_cast<const zCMatStruct &>( m );
  zCMatRevNCDRC( &m );
  return std::move( m );
}
inline zCMatStruct operator+(const zCMatStruct &m1, const zCMatStruct &m2){
  _zCMatStructCheckSize( m1, m2, "+" );
  zCMatStruct ret( m1.size[0], m1.size[1] );
  zCMatAddNC( const_cast<zCMat>(&m1), const_cast<zCMat>(&m2), &ret );
  return ret;
}
inline zCMatStruct operator+(zCMatStruct &&m1, const zCMatStruct &m2){
  if( !zArrayIsAllocated( &m1 ) ) return static_cast<const zCMatStruct &>( m1 ) + m2;
  return std::move( m1 += m2 );
}
inline zCMatStruct operator+(const zCMatStruct &m1, zCMatStruct &&m2){
  return std::move( m2 ) + m1;
}
inline zCMatStruct operator+(zCMatStruct &&m1, zCMatStruct &&m2){
  return zArrayIsAllocated( &m1 ) ? std::move( m1 ) + static_cast<const zCMatStruct &>( m2 ) : std::move( m2 ) + static_cast<const zCMatStruct &>( m1 );
}
inline zCMatStruct operator-(const zCMatStruct &m1, const zCMatStruct &m2){
  _zCMatStructCheckSize( m1, m2, "-" );
  zCMatStruct ret( m1.size[0], m1.size[1] );
  zCMatSubNC( const_cast<zCMat>(&m1), const_cast<zCMat>(&m2), &ret );
  return ret;
}
inline zCMatStruct operator-(zCMatStruct &&m1, const zCMatStruct &m2){
  if( !zArrayIsAllocated( &m1 ) ) return static_cast<const zCMatStruct &>( m1 ) - m2;
  return std::move( m1 -= m2 );
}
inline zCMatStruct operator-(const zCMatStruct &m1, zCMatStruct &&m2){
  if( !zArrayIsAllocated( &m2 ) ) return m1 - static_cast<const zCMatStruct &>( m2 );
  _zCMatStructCheckSize( m1, m2, "-" );
  zCMatSubNC( const_cast<zCMat>(&m1), &m2, &m2 );
  return std::move( m2 );
}
inline zCMatStruct operator-(zCMatStruct &&m1, zCMatStruct &&m2){
  return zArrayIsAllocated( &m1 ) ? std::move( m1 ) - static_cast<const zCMatStruct &>( m2 ) : static_cast<const zCMatStruct &>( m1 ) - std::move( m2 );
}
inline zCMatStruct operator*(const zCMatStruct &m, double k){
  zCMatStruct ret( m.size[0], m.size[1] );
  zCMatMulNC( const_cast<zCMat>(&m), k, &ret );
  return ret;
}
inline zCMatStruct operator*(zCMatStruct &&m, double k){
  if( !zArrayIsAllocated( &m ) ) return static_cast<const zCMatStruct &>( m ) * k;
  return std::move( m *= k );
}
inline zCMatStruct operator*(double k, const zCMatStruct &m){ return m * k; }
inline zCMatStruct operator*(double k, zCMatStruct &&m){ return std::move( m ) * k; }
inline zCMatStruct operator/(const zCMatStruct &m, double k){
  _zCMatStructCheckDiv( k, "/" );
  zCMatStruct ret( m.size[0], m.size[1] );
  zCMatDivNC( const_cast<zCMat>(&m), k, &ret );
  return ret;
}
inline zCMatStruct operator/(zCMatStruct &&m, double k){
  if( !zArrayIsAllocated( &m ) ) return static_cast<const zCMatStruct &>( m ) / k;
  return std::move( m /= k );
}
inline zCMatStruct operator*(const zCMatStruct &m, const zComplex &z){
  zCMatStruct ret( m.size[0], m.size[1] );
  zCMatCMulNC( const_cast<zCMat>(&m), &z, &ret );
  return ret;
}
inline zCMatStruct operator*(zCMatStruct &&m, const zComplex &z){
  if( !zArrayIsAllocated( &m ) ) return static_cast<const zCMatStruct &>( m ) * z;
  return std::move( m *= z );
}
inline zCMatStruct operator*(const zComplex &z, const zCMatStruct &m){ return m * z; }
inline zCMatStruct operator*(const zComplex &z, zCMatStruct &&m){ return std::move( m ) * z; }
inline zCMatStruct operator/(const zCMatStruct &m, const zComplex &z){
  _zCMatStructCheckDiv( z, "/" );
  zCMatStruct ret( m.size[0], m.size[1] );
  zCMatCDivNC( const_cast<zCMat>(&m), &z, &ret );
  return ret;
}
inline zCMatStruct operator/(zCMatStruct &&m, const zComplex &z){
  if( !zArrayIsAllocated( &m ) ) return static_cast<const zCMatStruct &>( m ) / z;
  return std::move( m /= z );
}
inline zCVecStruct operator*(const zCMatStruct &m, const zCVecStruct &v){
  if( !zCMatColCVecSizeEqual( &m, &v ) )
    throw zm::size_mismatch( "zCMatStruct::operator*: size mismatch" );
  zCVecStruct ret( m.size[0] );
  zCMulMatVecNC( const_cast<zCMat>(&m), const_cast<zCVec>(&v), &ret );
  return ret;
}
inline zCMatStruct operator*(const zCMatStruct &m1, const zCMatStruct &m2){
  if( m1.size[1] != m2.size[0] )
    throw zm::size_mismatch( "zCMatStruct::operator*: size mismatch" );
  zCMatStruct ret( m1.size[0], m2.size[1] );
  zCMulMatMatNC( const_cast<zCMat>(&m1), const_cast<zCMat>(&m2), &ret );
  return ret;
}
inline bool operator==(const zCMatStruct &m1, const zCMatStruct &m2){ return zCMatMatch( const_cast<zCMat>(&m1), const_cast<zCMat>(&m2) ); }
inline bool operator!=(const zCMatStruct &m1, const zCMatStruct &m2){ return !( m1 == m2 ); }
inline std::ostream &operator<<(std::ostream &stream, const zCMatStruct *m){
  stream << '(' << m->size[0];
  if( m->capacity[0] != m->size[0] )
    stream << '/' << m->capacity[0];
  stream << ", " << m->size[1];
  if( m->capacity[1] != m->size[1] )
    stream << '/' << m->capacity[1];
  stream << ") {" << std::endl;
  for(int i=0; i<m->size[0]; i++ ){
    for(int j=0; j<m->size[1]; j++ ){
      if( j > 0 ) stream << ", ";
      stream << (*m)[i][j];
    }
    stream << std::endl;
  }
  stream << '}' << std::endl;
  return stream;
}
#endif /* __cplusplus */

#endif /* __ZM_CMAT_H__ */

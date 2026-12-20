/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat - matrix class.
 */

#ifndef __ZM_MAT_H__
#define __ZM_MAT_H__

#include <zm/zm_vec.h>

/*! \struct zMatStruct and zMat
 * \brief double-precision floating-point value matrix class.
 * \notes each element of a matrix (size=r*c) is at (0 - r-1,0 - c-1).
 *
 * In C++, the same operators with zVecStruct are available for zMatStruct (not for zMat, which
 * is a pointer), and the assignment works in the same way. In addition, m * v and m1 * m2 return
 * the products of a matrix and a vector and of two matrices, respectively.
 * stream << m, where m is a pointer to a matrix (const zMatStruct *), prints the matrix in the
 * following format with a newline:
 *  (r, c) {
 *  m11, m12, ..., m1c
 *  ...
 *  mr1, mr2, ..., mrc
 *  }
 * where r and c are the row and column sizes, followed by the capacities as r/capacity and
 * c/capacity if they are different.
 *
 * The functions on matrices are also available in the namespace zm::mat in the same way with
 * zm::vec (see zVecStruct), except the following ones.
 *  - zm::mat::transpose() for zMatT(), and zMatTDRC() with one argument.
 *  - zm::mat::cloneT(), zm::mat::getT() and zm::mat::putT() for zMatTClone(), zMatTGet() and
 *    zMatTPut(), respectively.
 *  - zm::mat::dyad() for zVecDyad().
 *  - zm::mat::mul() for zMulMatVec() and zMulMatMat(), and zMulMatVecDRC() with two arguments.
 *  - zm::mat::mulT() for zMulMatTVec() and zMulMatTMat(), and zMulMatTVecDRC() with two arguments.
 *  - zm::mat::mulMatT() for zMulMatMatT().
 *  - zm::mat::addMul() and zm::mat::subMul() for zVecAddMulMatVec() and zVecSubMulMatVec(), and
 *    the destructive versions with three arguments.
 *  - zm::mat::quad() for zMatQuad() and zMulMatMatMatT().
 *  - zm::mat::quadT() for zMatTQuad() and zMulMatTMatMat().
 *  - zm::mat::mulInv() for zMulInvMatMat() and zLESolveGauss().
 *  - zm::mat::mulMatInv() for zMulMatInvMat().
 *  - zm::mat::mulMPInv() for zMulMPInvMatMat() and zLESolveMP() without weights.
 * Since zm::mat::mul() is overloaded for a scalar value, a vector and a matrix, the scalar value
 * zero has to be given as 0.0, while 0 is ambiguous and rejected by the compiler.
 * zm::mat::createList(), zm::mat::setElemList() and setList() return the null pointer if the number
 * of values does not match the number of components of the matrix.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY2_CLASS( _zMatStruct, double );
struct zMatStruct;
typedef zMatStruct* zMat;
struct zMatStruct : public _zMatStruct {
  zMatStruct() {}
  zMatStruct(int _rowsize, int _colsize) : _zMatStruct( _rowsize, _colsize ) { if( _rowsize > 0 && _colsize > 0 && !buf ) throw std::bad_alloc(); }
  zMatStruct(int _rowsize, int _colsize, double *_buf) : _zMatStruct( _rowsize, _colsize, _buf ) {}
  zMatStruct(zMatStruct &&src) noexcept;
  ~zMatStruct() {}
  static void *operator new(size_t size);
  static void *operator new(size_t size, void *ptr) noexcept;
  static void operator delete(void *ptr) noexcept;
  static void operator delete(void *ptr, void *place) noexcept;
  bool isSqr() const;
  void assignArray(int _rowsize, int _colsize, double *_buf);
  double *operator[](int rowpos);
  const double *operator[](int rowpos) const;
  template<typename... Args> zMat setList(Args... args);
  zMat zero();
  zMat touchup(double tol);
  zMat ident();
  zMat diag(const zVec d);
  zMat randUniform(double min, double max);
  zMat rand(const zMat min, const zMat max);
  zMatStruct &operator=(const zMatStruct &src);
  zMatStruct &operator=(zMatStruct &&src);
  zMatStruct &operator+=(const zMatStruct &m);
  zMatStruct &operator-=(const zMatStruct &m);
  zMatStruct &operator*=(double k);
  zMatStruct &operator/=(double k);
  zMat copyArray(int _rowsize, int _colsize, const double array[]);
  zMat clone() const;
  zMat get(int rowpos, int colpos, zMat dest) const;
  zMat getT(int rowpos, int colpos, zMat dest) const;
  zMat put(int rowpos, int colpos, zMat dest) const;
  zMat putT(int rowpos, int colpos, zMat dest) const;
  zVec getRow(int rowpos, zVec v) const;
  zVec getCol(int colpos, zVec v) const;
  zMat putRow(int rowpos, const zVec v);
  zMat putCol(int colpos, const zVec v);
  zMat swapRow(int row1, int row2);
  zMat swapCol(int col1, int col2);
  void shiftDiag(double shift);
  double elemMax(int &ir, int &ic) const;
  double elemMin(int &ir, int &ic) const;
  double elemAbsMax(int &ir, int &ic) const;
  double elemAbsMin(int &ir, int &ic) const;
  bool isTol(double tol) const;
  bool isDiag(double tol) const;
  bool isIdent(double tol) const;
  bool isSymmetric() const;
  zMat rowResize(int size);
  zMat colResize(int size);
  zMat resize(int _rowsize, int _colsize);
  double sqrNorm() const;
  double norm() const;
  double infNorm() const;
  zMat transpose(zMat tmat) const;
  double trace() const;
};
#else
ZEDA_DEF_ARRAY2_CLASS( zMatStruct, double );
typedef zMatStruct* zMat;
#endif /* __cplusplus */

__BEGIN_DECLS

/*! \brief row/column capacity of a matrix. */
#define zMatRowCapacity(m)       zArray2RowCapacity(m)
#define zMatColCapacity(m)       zArray2ColCapacity(m)

/*! \brief row size of a matrix.
 * \retval the row size of a matrix if \a m is not null.
 * \retval 0 if \a m is the null pointer.
 */
#define zMatRowSizeNC(m)         zArray2RowSize(m)
#define zMatRowSize(m)           ( (m) ? zMatRowSizeNC(m) : 0 )
/*! \brief column size of a matrix.
 * \retval the column size of a matrix if \a m is not null.
 * \retval 0 if \a m is the null pointer.
 */
#define zMatColSizeNC(m)         zArray2ColSize(m)
#define zMatColSize(m)           ( (m) ? zMatColSizeNC(m) : 0 )

/*! \brief minimum of row size and column size of a matrix. */
#define zMatMinSizeNC(m)         zMin( zMatRowSizeNC(m), zMatColSizeNC(m) )
#define zMatMinSize(m)           ( (m) ? zMatMinSizeNC(m) : 0 )

/*! \brief set the row size of a matrix. */
#define zMatSetRowSizeNC(m,size) zArray2SetRowSize( m, size )
#define zMatSetRowSize(m,size)   ( (m) ? zMatSetRowSizeNC(m,size) : 0 )
/*! \brief set the column size of a matrix. */
#define zMatSetColSizeNC(m,size) zArray2SetColSize( m, size )
#define zMatSetColSize(m,size)   ( (m) ? zMatSetColSizeNC(m,size) : 0 )

#define zMatSetSizeNC(m,rowsize,colsize) do{\
  zMatSetRowSizeNC(m,rowsize);\
  zMatSetColSizeNC(m,colsize);\
} while(0)
#define zMatSetSize(m,rowsize,colsize) do{\
  zMatSetRowSize(m,rowsize);\
  zMatSetColSize(m,colsize);\
} while(0)

/*! \brief reset size of a matrix up to its capacity. */
#define zMatResetSize(mat) zArray2ResetSize( mat )

#define zMatRowSizeEqual(m1,m2)    ( zMatRowSizeNC(m1) == zMatRowSizeNC(m2) )
#define zMatColSizeEqual(m1,m2)    ( zMatColSizeNC(m1) == zMatColSizeNC(m2) )
#define zMatSizeEqual(m1,m2)       ( zMatRowSizeEqual(m1,m2) && zMatColSizeEqual(m1,m2) )
#define zMatColVecSizeEqual(m,v)   ( zMatColSizeNC(m) == zVecSizeNC(v) )
#define zMatRowVecSizeEqual(m,v)   ( zMatRowSizeNC(m) == zVecSizeNC(v) )
#define zMatRowColSizeEqual(m1,m2) ( zMatRowSizeNC(m1) == zMatColSizeNC(m2) )
#define zMatColRowSizeEqual(m1,m2) zMatRowColSizeEqual(m2,m1)
#define zMatIsSqr(m)               zMatRowColSizeEqual(m,m)

/*! \brief pointer to the array buffer of double-precision floating-point values in a matrix. */
#define zMatBufNC(m)      zArray2Buf( m )
#define zMatBuf(m)        ( (m) ? zMatBufNC(m) : NULL )
/*! \brief pointer to the \a r th row array buffer of double-precision floating-point values in a matrix. */
#define zMatRowBufNC(m,r) zArray2RowBufNC( m, r )
#define zMatRowBuf(m,r)   ( (m) ? zArray2RowBuf( m, r ) : NULL )

/*! \brief assign a buffer of double-precision floating-point values to a matrix.
 *
 * zMatAssignArray() makes a matrix \a mat borrow a buffer \a array of \a rowsize x \a colsize values.
 * The buffer is neither freed by zMatFree() nor by the destructor in C++, and the matrix cannot be
 * reallocated. In C++, zMatStruct(rowsize, colsize, buf) also makes a matrix that borrows a buffer.
 */
#define zMatAssignArray(mat,rowsize,colsize,array) zArray2Assign(mat,rowsize,colsize,array)

/*! \brief check if the specified row and column of a matrix is valid. */
#define zMatPosIsValid(m,r,c) zArray2PosIsValid(m,r,c)

/*! \brief get an element at the specified row and column of a matrix without checking the size. */
#define zMatElemNC(m,r,c)      zMatRowBufNC(m,r)[c]
/*! \brief get an element at the specified row and column of a matrix. */
#define zMatElem(m,r,c)        ( zMatPosIsValid(m,r,c) ? zMatElemNC(m,r,c) : 0 )
/*! \brief set an alement at the specified row and column of a matrix without checking the size. */
#define zMatSetElemNC(m,r,c,e) ( zMatElemNC(m,r,c) = (e) )
/*! \brief set an alement at the specified row and column of a matrix. */
#define zMatSetElem(m,r,c,e)   ( zMatPosIsValid(m,r,c) ? zMatSetElemNC(m,r,c,e) : 0 )

/*! \brief set elements of a matrix for values in the argument list.
 *
 * zMatSetElemVList() sets all elements of a matrix \a m for values given by the variable argument list \a args.
 * zMatSetElemList() sets all elements of a matrix \a m for values given by the argument list.
 * \return
 * zVecSetElemVList() and zVecSetElemList() returns a pointer \a m.
 */
__ZM_EXPORT zMat zMatSetElemVList(zMat m, va_list args);
__ZM_EXPORT zMat zMatSetElemList(zMat m, ... );

/*! \brief create, destroy and cleanup a matrix.
 *
 * zMatAlloc() allocates memory for a new matrix with the size \a row times \a col.
 * zMatAllocSqr() allocates memory for a square matrix with the size \a size times \a size.
 *
 * zMatCreateList() creates a new matrix from the values given by the argument list.
 * \a row and \a col are the sizes of row and column, respectively.
 *
 * zMatFree() frees the matrix \a m.
 *
 * zMatFreeAtOnce() frees multiple matrices given by the argument list at once. \a n is the number
 * of matrices to be freed.
 *
 * zMatZero() sets all components of a matrix \a m for zeros.
 *
 * zMatTouchup() replaces all components smaller than \a tol of \a m with zeros.
 * \return
 * zMatAlloc() and zMatAllocSqr() return a pointer to the newly allocated memory.
 *
 * zMatFree() and zMatFreeAtOnce() return no values.
 *
 * zMatZero() and zMatTouchup() return a pointer \a m.
 * \notes
 * In C++, a matrix can also be created by new (e.g. new zMatStruct{ row, col }), or as a variable
 * (e.g. zMatStruct m{ row, col }). If it fails to allocate memory, it throws std::bad_alloc, while
 * zMatAlloc() returns the null pointer.
 *
 * Because of a bug in glibc, the following call does not work as expected.
 *   v = zVecCreateList( 3, 1, 2, 3 );
 * It should be written as follows.
 *   v = zVecCreateList( 3, 1.0, 2.0, 3.0 );
 */
__ZM_EXPORT zMat zMatAlloc(int row, int col);
#define zMatAllocSqr(s) zMatAlloc( (s), (s) )
__ZM_EXPORT zMat zMatCreateList(int row, int col, ...);
__ZM_EXPORT void zMatFree(zMat m);
__ZM_EXPORT void zMatFreeAtOnce(int num, ...);
__ZM_EXPORT zMat zMatZero(zMat m);
__ZM_EXPORT zMat zMatTouchup(zMat m, double tol);

/*! \brief identity matrix, diagonal matrix and random matrix.
 *
 * zMatIdentNC() and zMatIdent() make an identity matrix:
 *  | 1.0 0.0 .  .  .     |
 *  | 0.0 1.0             |
 *  | .       .           |
 *  | .          .        |
 *  | .             . 0.0 |
 *  | .           0.0 1.0 |
 *
 * zMatDiagNC() and zMatDiag() make a diagonal matrix, where the elements are given by a vector \a d:
 *  | d_1 0.0 .  .  .     |
 *  | 0.0 d_2             |
 *  | .       .           |
 *  | .          .        |
 *  | .             . 0.0 |
 *  | .           0.0 d_n |
 *
 * zMatRand() makes a random matrix, all elements of which are within the range from \a min to \a max.
 *
 * zMatIdentNC(), zMatDiagNC() and zMatRandNC() do the same operation but without checking the size
 * consistency.
 * \return
 * zMatIdentNC(), zMatDiagNC(), zMatIdent(), zMatDiag() and zMatRand() return a pointer \a m.
 * \notes
 * Since zMatIdentNC() and zMatDiagNC() does not check the size consistency, anything might happen
 * if \a m is not a square matrix. If it is not urgent and you are not hasty, you'd better use
 * zMatIdent() and zMatDiag() for safety.
 */
__ZM_EXPORT zMat zMatIdentNC(zMat m);
__ZM_EXPORT zMat zMatIdent(zMat m);
__ZM_EXPORT zMat zMatDiagNC(zMat m, const zVec d);
__ZM_EXPORT zMat zMatDiag(zMat m, const zVec d);
__ZM_EXPORT zMat zMatRandUniform(zMat m, double min, double max);
__ZM_EXPORT zMat zMatRand(zMat m, const zMat min, const zMat max);

/*! \brief copy and clone a matrix.
 *
 * zMatCopy() copies the matrix \a src to the other \a dest.
 * zMatCopyNC() also copies \a src to the other \a dest but without checking the size consistency.
 *
 * zMatCopyArray() copies elements of an array with the size \a rowsize x \a colsize to \a m.
 *
 * zMatClone() creates a clone of \a m.
 * zMatCloneArray() creates a clone of \a array with the size \a rowsize x \a colsize.
 * \return
 * zMatCopyNC() returns a pointer \a dest.
 *
 * zMatCopy() returns a pointer \a dest, or the null pointer if the size of \a src and \a dest
 * are not consistent.
 *
 * zMatCopyArray() returns a pointer \a m.
 *
 * zMatClone() and zMatCloneArray() returns a pointer to the newly created matrix.
 * \notes
 * Since zMatCopyNC() does not check the size consistency, anything might happen if the sizes of
 * \a src and \a dest are inconsistent. If it is not urgent and you are not hasty, you'd better
 * use zMatCopy() for safety.
 *
 * In C++, a matrix created by new and one created by zMatAlloc(), zMatClone(), zMatCloneArray() or
 * the member function clone() can be freed by either of zMatFree() and delete.
 */
__ZM_EXPORT zMat zMatCopyNC(const zMat src, zMat dest);
__ZM_EXPORT zMat zMatCopy(const zMat src, zMat dest);
__ZM_EXPORT zMat zMatCopyArray(const double array[], int rowsize, int colsize, zMat m);
__ZM_EXPORT zMat zMatClone(const zMat src);
__ZM_EXPORT zMat zMatCloneArray(const double array[], int rowsize, int colsize);

/*! \brief partially copy a matrix.
 *
 * zMatGet() gets a submatrix of \a src from (\a r, \a c) to \a dest, while zMatPut() puts \a src
 * to \a dest as a submatrix at (\a r, \a c).
 *
 * It is expected that \a dest for zMatGet() (or \a src for zMatPut()) has larger size than \a r +
 * the row size of \a src (or \a dest) times \a c + the column size of \a src (or \a dest).
 * \return
 * zMatGetNC() and zMatPutNC() always return a pointer \a dest without checking the size consistency
 * between \a src and \a dest, while zMatGet() and zMatPut() return the null pointer if the sizes of
 * \a src and \a dest are inconsistent.
 * \sa
 * zRawMatGet, zRawMatPut
 */
__ZM_EXPORT zMat zMatGetNC(const zMat src, int r, int c, zMat dest);
__ZM_EXPORT zMat zMatGet(const zMat src, int r, int c, zMat dest);
__ZM_EXPORT zMat zMatTGetNC(const zMat src, int r, int c, zMat dest);
__ZM_EXPORT zMat zMatTGet(const zMat src, int r, int c, zMat dest);
__ZM_EXPORT zMat zMatPutNC(zMat dest, int r, int c, const zMat src);
__ZM_EXPORT zMat zMatPut(zMat dest, int r, int c, const zMat src);
__ZM_EXPORT zMat zMatTPutNC(zMat dest, int r, int c, const zMat src);
__ZM_EXPORT zMat zMatTPut(zMat dest, int r, int c, const zMat src);

/*! \brief abstract, put and swap row/column vector of a matrix.
 *
 * zMatRowNC() abstracts the \a row th row vector of a matrix \a m and puts it into a vector \a v
 * without checking the size.
 * zMatRow() abstracts the \a row th row vector of \a m and puts it into \a v.
 *
 * zMatColNC() abstracts the \a col th column vector of \a m and puts it into \a v without checking
 * the size.
 * zMatCol() abstracts the \a col th column vector of \a m and puts it into \a v.
 *
 * zMatPutRowNC() puts the \a row th row vector of \a m for \a v without checking the size.
 * zMatPutRow() puts the \a row th row vector of \a m for \a v.
 *
 * zMatPutColNC() puts the \a col th column vector of \a m for \a v without checking the size.
 * zMatPutCol() puts the \a col th column vector of \a m for \a v.
 *
 * zMatSwapRowNC() swaps \a row1 th row and \a row2 th row of \a m without checking the size.
 * zMatSwapRow() swaps \a row1 th row and \a row2 th row of \a m.
 * zMatSwapColNC() swaps \a col1 th column and \a col2 th column of \a m without checking the size.
 * zMatSwapCol() swaps \a col1 th column and \a col2 th column of \a m.
 * \return
 * zMatRowNC(), zMatColNC(), zMatRow() and zMatCol() return a pointer to the abstracted vector.
 *
 * zMatPutRowNC(), zMatPutColNC(), zMatPutRow(), zMatPutCol(), zMatSwapRow() and zMatSwapCol()
 * return a pointer \a m.
 * \notes
 * If it is not urgent and you are not hasty, you'd better not use NC functions for safety.
 */
__ZM_EXPORT zVec zMatGetRowNC(const zMat m, int row, zVec v);
__ZM_EXPORT zVec zMatGetRow(const zMat m, int row, zVec v);
__ZM_EXPORT zVec zMatGetColNC(const zMat m, int col, zVec v);
__ZM_EXPORT zVec zMatGetCol(const zMat m, int col, zVec v);
__ZM_EXPORT zMat zMatPutRowNC(zMat m, int row, const zVec v);
__ZM_EXPORT zMat zMatPutRow(zMat m, int row, const zVec v);
__ZM_EXPORT zMat zMatPutColNC(zMat m, int col, const zVec v);
__ZM_EXPORT zMat zMatPutCol(zMat m, int col, const zVec v);
__ZM_EXPORT zMat zMatSwapRowNC(zMat m, int row1, int row2);
__ZM_EXPORT zMat zMatSwapRow(zMat m, int row1, int row2);
__ZM_EXPORT zMat zMatSwapColNC(zMat m, int col1, int col2);
__ZM_EXPORT zMat zMatSwapCol(zMat m, int col1, int col2);

/*! \brief shift diagonal values of a matrix.
 *
 * zMatShift() add the specified value \a shift to diagonal elements of a matrix \a m as offsets.
 * \return
 * zMatShift() returns no value.
 */
__ZM_EXPORT void zMatShift(zMat m, double shift);

/*! \brief maximum and minimum of matrix elements.
 *
 * zMatElemMax() and zMatElemMin() find the maximum and minimum component of all components of a matrix
 * \a m, respectively.
 * zMatElemAbsMax() and zMatElemAbsMin() find the component of \a m whose absolute value is the maximum
 * and minimum, respectively.
 * For those four functions, the row and column indices that gives the maximum/minimum are stored where
 * pointed by \a ir and \a ic, respectively, unless the null pointers are assigned for them.
 * \return
 * zMatElemMax(), zMatElemMin(), zMatElemAbsMax(), and zMatElemAbsMin() return the results.
 */
#define ZM_MAT_DEF_ELEM_SEARCH_METHOD_PROTOTYPE(refer) \
  double zMatElem##refer(const zMat m, int *ir, int *ic)

__ZM_EXPORT ZM_MAT_DEF_ELEM_SEARCH_METHOD_PROTOTYPE( Max );
__ZM_EXPORT ZM_MAT_DEF_ELEM_SEARCH_METHOD_PROTOTYPE( Min );
__ZM_EXPORT ZM_MAT_DEF_ELEM_SEARCH_METHOD_PROTOTYPE( AbsMax );
__ZM_EXPORT ZM_MAT_DEF_ELEM_SEARCH_METHOD_PROTOTYPE( AbsMin );

/*! \brief check if two matrices are equal.
 *
 * zMatEqual() checks if the given two matrices \a m1 and \a m2 are equal to each other.
 * \a tol is the tolerance to regard two values as the same.
 *
 * zMatMatch() checks fi the given two matrices \a m1 and \a m2 exactly match with each other.
 * \return
 * zMatEqual() returns the true value if \a m1 and \a m2 are equal, or the false value otherwise.
 * zMatMatch() returns the true value if \a m1 exactly matches with \a m2, or the false value otherwise.
 */
__ZM_EXPORT bool zMatEqual(const zMat m1, const zMat m2, double tol);
__ZM_EXPORT bool zMatMatch(const zMat m1, const zMat m2);

/*! \brief check if a matrix is tiny.
 *
 * zMatIsTol() checks if all elements of a matrix \a m is smaller than the tolerance \a tol.
 *
 * zMatIsTiny() checks if all elements of \a m is smaller than zTOL (defined in zm_misc.h).
 * \return
 * zMatIsTol() and zMatIsTiny() return the result as a boolean value.
 */
__ZM_EXPORT bool zMatIsTol(const zMat m, double tol);
#define zMatIsTiny(m) zMatIsTol( (m), zTOL )

/*! \brief check if a matrix is diagonal.
 *
 * zMatIsDiag() checks if a matrix \a m is diagonal, mamely, the absolute values of all non-diagonal
 * components of \a m are smaller than \a tol.
 * \return
 * zMatIsDiag() returns the true value if \a m is diagonal. Otherwise, it returns the false value.
 */
__ZM_EXPORT bool zMatIsDiag(zMat m, double tol);

/*! \brief check if a matrix is the identity matrix.
 *
 * zMatIsIdent() checks if a matrix \a m is the identity matrix, namely, all diagonal components of \a m
 * are 1 and all non-diagonal components of \a m are 0.
 * \a tol is the tolerance.
 * \return
 * zMatIsIdent() returns the true value if \a m is the identity matrix. Otherwise, it returns the false value.
 */
__ZM_EXPORT bool zMatIsIdent(zMat m, double tol);

/*! \brief check if a matrix is square and symmetric.
 *
 * zMatIsSymmetric() checks if a matrix \a m is square and symmetric.
 * \return
 * zMatIsSymmetric() returns the result as a boolean value.
 */
__ZM_EXPORT bool zMatIsSymmetric(const zMat m);

/*! \brief resize a matrix.
 *
 * zMatRowResize() resizes the row of a matrix \a m to \a size. \a size must be smaller than or equal
 * to the row capacity of \a m.
 *
 * zMatColResize() resizes the column of a matrix \a m to \a size. \a size must be smaller than or equal
 * to the column capacity of \a m.
 *
 * zMatResize() resizes both the row and column of a matrix \a m to \a rowsize and \a colsize, respectively.
 * \a rowsize and \a colsize must be smaller than or equal to the row and column capacities of \a m,
 * respectively.
 *
 * If either \a rowsize or \a colsize is larger than the corresponding capacity of \a m, they do nothing.
 * \return
 * zMatRowResize(), zMatColResize() and zMatResize() return a pointer \a m if they succeed. Otherwise,
 * they return the null pointer.
 */
__ZM_EXPORT zMat zMatRowResize(zMat m, int size);
__ZM_EXPORT zMat zMatColResize(zMat m, int size);
__ZM_EXPORT zMat zMatResize(zMat mat, int rowsize, int colsize);

/*! \brief basic arithmetics for matrix.
 *
 * zMatAddNC() and zMatAdd() add two matrices \a m1 and \a m2. The result is put into \a m.
 *
 * zMatSubNC() and zMatSub() subtract \a m2 from \a m1. The result is put into \a m.
 *
 * zMatRevNC() and zMatRev() reverse \a m1. The result is put into \a m.
 *
 * zMatMulNC() and zMatMul() multiply \a m1 by a scalar value \a k. The result is put into \a m.
 *
 * zMatDivNC() and zMatDiv() divide \a m1 by \a k. The result is put into \a m. zMatDiv() returns
 * the null pointer if \a k is exactly zero.
 *
 * zMatCatNC() and zMatCat() concatenate \a m1 by \a m2 multiplied by \a k. The result is put into \a m.
 *
 * zMatAddNCDRC() and zMatAddDRC() directly add \a m2 to \a m1.
 *
 * zMatSubNCDRC() and zMatSubDRC() directly subtract \a m2 from \a m1.
 *
 * zMatRevNCDRC() and zMatRevDRC() directly reverse \a m.
 *
 * zMatMulNCDRC() and zMatMulDRC() directly multiply \a m by \a k.
 *
 * zMatDivNCDRC() and zMatDivDRC() directly divide \a m by \a k.
 *
 * zMatCatNCDRC() and zMatCatDRC() directly concatenate \a m1 by \a m2 multiplied by \a k.
 * \return
 * These functions return a pointer to the result.
 * \notes
 * NC-type functions calculate without checking the size consistency. If it is not urgent and
 * you are not hasty, you'd better not use them.
 */
__ZM_EXPORT zMat zMatAddNC(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMatSubNC(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMatRevNC(const zMat m1, zMat m);
__ZM_EXPORT zMat zMatMulNC(const zMat m1, double k, zMat m);
__ZM_EXPORT zMat zMatDivNC(const zMat m1, double k, zMat m);
__ZM_EXPORT zMat zMatCatNC(const zMat m1, double k, const zMat m2, zMat m);

#define zMatAddNCDRC(m1,m2)   zMatAddNC( (m1), (m2), (m1) )
#define zMatSubNCDRC(m1,m2)   zMatSubNC( (m1), (m2), (m1) )
#define zMatRevNCDRC(m)       zMatRevNC( (m), (m) )
#define zMatMulNCDRC(m,k)     zMatMulNC( (m), (k) , (m) )
#define zMatDivNCDRC(m,k)     zMatDivNC( (m), (k) , (m) )
#define zMatCatNCDRC(m1,k,m2) zMatCatNC( (m1), (k) , (m2), (m1) )

__ZM_EXPORT zMat zMatAdd(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMatSub(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMatRev(const zMat m1, zMat m);
__ZM_EXPORT zMat zMatMul(const zMat m1, double k, zMat m);
__ZM_EXPORT zMat zMatDiv(const zMat m1, double k, zMat m);
__ZM_EXPORT zMat zMatCat(const zMat m1, double k, const zMat m2, zMat m);

#define zMatAddDRC(m1,m2)     zMatAdd( (m1), (m2), (m1) )
#define zMatSubDRC(m1,m2)     zMatSub( (m1), (m2), (m1) )
#define zMatRevDRC(m)         zMatRev( (m), (m) )
#define zMatMulDRC(m,k)       zMatMul( (m), (k), (m) )
#define zMatDivDRC(m,k)       zMatDiv( (m), (k), (m) )
#define zMatCatDRC(m1,k,m2)   zMatCat( (m1), (k), (m2), (m1) )

/*! \brief calculate the norm of a matrix.
 *
 * \return
 * zMatSqrNorm() returns the squared norm of a matrix \a m.
 * \return
 * zMatNorm() returns the norm of \a m. See also zRawMatNorm().
 */
__ZM_EXPORT double zMatSqrNorm(const zMat m);
__ZM_EXPORT double zMatNorm(const zMat m);

__ZM_EXPORT double zMatInfNorm(const zMat m);

/*! \brief transpose a matrix.
 *
 * zMatTNC() and zMatT() transpose a matrix \a m. The result is put into \a tm.
 *
 * zMatTDRC() directly transposes \a m.
 * \return
 * zMatTNC() and zMatT() return a pointer \a tm.
 * zMatTDRC() returns a pointer \a m.
 * \notes
 * zMatTNC() does not check the size consistency. If it is not urgent and you are not hasty, you'd
 * better not use it.
 */
__ZM_EXPORT zMat zMatTNC(const zMat m, zMat tm);
__ZM_EXPORT zMat zMatT(const zMat m, zMat tm);
__ZM_EXPORT zMat zMatTDRC(zMat m);
__ZM_EXPORT zMat zMatTClone(const zMat src);

/*! \brief dyadic product of two vectors.
 *
 * zVecDyadNC() and zVecDyad() calculate the dyadic product of two vectors \a v1 and \a v2, namely,
 * \a v1 \a v2^T. The result is put into \a dyad.
 *
 * zMatAddDyadNC() and zMatAddDyad() add the dyadic product of \a v1 and \a v2 to \a m.
 * zMatSubDyadNC() and zMatSubDyad() subtract the dyad product of \a v1 and \a v2 from \a m.
 * zMatCatDyadNC() and zMatCatDyad() add the dyadic product of \a v1 and \a v2 multiplied by a scalar
 * value \a k to \a m.
 * \return
 * zVecDyadNC() and zVecDyad() return a pointer \a dyad.
 *
 * zMatAddDyad(), zMatSubDyad() and zMatCatDyad() return a pointer \a m.
 * \notes
 * NC-type functions do not check the size consistency between the vectors. If it is not urgent and
 * you are not hasty, you'd better not use them.
 */
__ZM_EXPORT zMat zVecDyadNC(const zVec v1, const zVec v2, zMat dyad);
__ZM_EXPORT zMat zVecDyad(const zVec v1, const zVec v2, zMat dyad);
__ZM_EXPORT zMat zMatAddDyadNC(zMat m, const zVec v1, const zVec v2);
__ZM_EXPORT zMat zMatAddDyad(zMat m, const zVec v1, const zVec v2);
__ZM_EXPORT zMat zMatSubDyadNC(zMat m, const zVec v1, const zVec v2);
__ZM_EXPORT zMat zMatSubDyad(zMat m, const zVec v1, const zVec v2);
__ZM_EXPORT zMat zMatCatDyadNC(zMat m, double k, const zVec v1, const zVec v2);
__ZM_EXPORT zMat zMatCatDyad(zMat m, double k, const zVec v1, const zVec v2);

/*! \brief trace of a matrix.
 *
 * \return
 * zMatTraceNC() and zMatTrace() return the trace value of a matrix \a m, i.e., the sum of diagonal components.
 * zMatTrace() returns 0 if \a m is not square.
 * \notes
 * \a m must be a square matrix.
 * zMatTraceNC() does not check if \a m is square.
 */
__ZM_EXPORT double zMatTraceNC(const zMat m);
__ZM_EXPORT double zMatTrace(const zMat m);

/*! \brief multiply a vector by a matrix.
 *
 * zMulMatVec() multiplies a vector \a v1 by a matrix \a m from leftside.
 * zMulMatTVec() multiplies a vector \a v1 by the transpose of a matrix \a m from leftside.
 * These functions put the result into \a v.
 *
 * zMulMatVecNC() and zMulMatTVecNC() do the same computations with zMulMatVec() and zMulMatTVec(), respectively,
 * without checking size consistency.
 *
 * zMulMatVecDRC() multiplies \a v directly by \a m from leftside.
 * zMulMatTVecDRC() multiplies \a v directly by the transpose of \a m from leftside.
 * \notes
 * zMulMatVecDRC() and zMulMatTVecDRC() take more time for calculation than zMulMatVec() and zMulMatTVec()
 * because they internally allocate temporary memory.
 * \return
 * These functions return a pointer \a v.
 */
__ZM_EXPORT zVec zMulMatVecNC(const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zMulMatTVecNC(const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zMulMatVec(const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zMulMatTVec(const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zMulMatVecDRC(const zMat m, zVec v);
__ZM_EXPORT zVec zMulMatTVecDRC(const zMat m, zVec v);

/*! \brief add/subtract a vector multiplied by a matrix to/from another vector.
 *
 * zVecAddMulMatVec() adds a vector \a v1 multiplied by a matrix \a m to another vector \a v0.
 * zVecSubMulMatVec() subtracts a vector \a v1 multiplied by a matrix \a m from another vector \a v0.
 * zVecAddMulMatVecNC() and zVecSubMulMatVecNC() do the same computations with zVecAddMulMatVec() and
 * zVecSubMulMatVec(), respectively, without checking size consistency.
 * These functions put results into \a v1.
 *
 * zVecAddMulMatVecDRC() adds a vector \a v1 multiplied by a matrix \a m directly to another vector \a v0.
 * zVecSubMulMatVecDRC() subtracts a vector \a v1 multiplied by a matrix \a m directly from another vector \a v0.
 * zVecAddMulMatVecNCDRC() and zVecSubMulMatVecNCDRC() do the same computations with zVecAddMulMatVecDRC()
 * and zVecSubMulMatVecDRC(), respectively, without checking size consistency.
 * These functions modify elements of \a v0.
 * \return
 * zVecAddMulMatVec(), zVecSubMulMatVec(), zVecAddMulMatVecNC(), and zVecSubMulMatVecNC() return a pointer \a v.
 *
 * zVecAddMulMatVecDRC(), zVecSubMulMatVecDRC(), zVecAddMulMatVecNCDRC(), and zVecSubMulMatVecNCDRC() return
 * a pointer \a v0.
 */
__ZM_EXPORT zVec zVecAddMulMatVecNC(const zVec v0, const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zVecSubMulMatVecNC(const zVec v0, const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zVecAddMulMatVec(const zVec v0, const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zVecSubMulMatVec(const zVec v0, const zMat m, const zVec v1, zVec v);
__ZM_EXPORT zVec zVecAddMulMatVecNCDRC(zVec v0, const zMat m, const zVec v1);
__ZM_EXPORT zVec zVecSubMulMatVecNCDRC(zVec v0, const zMat m, const zVec v1);
__ZM_EXPORT zVec zVecAddMulMatVecDRC(zVec v0, const zMat m, const zVec v1);
__ZM_EXPORT zVec zVecSubMulMatVecDRC(zVec v0, const zMat m, const zVec v1);

/*! \brief multiply two matrices.
 *
 * zMulMatMat() multiplies a matrix \a m2 by another matrix \a m1 from leftside.
 * zMulMatMatT() multiplies the transpose of a matrix \a m2 by another matrix \a m1 from leftside.
 * zMulMatTMat() multiplies a matrix \a m2 by the transpose of another matrix \a m1 from leftside.
 * These functions put the result into \a m.
 *
 * zMulMatMatNC(), zMulMatMatTNC(), and zMulMatTMatNC() do the same computations with zMulMatMat(),
 * zMulMatMatT(), and zMulMatTMat(), respectively, without checking size consistency.
 * \return
 * These functions return a pointer \a m.
 */
__ZM_EXPORT zMat zMulMatMatNC(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatMatTNC(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatTMatNC(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatMat(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatMatT(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatTMat(const zMat m1, const zMat m2, zMat m);

/*! \brief quadratic multiplication of matrices and a weighting vector.
 *
 * zMatQuadNC() and zMatQuad() calculate a quadratic multiplication of a matrix \a a amplified by a
 * matrix diagonalizing a vector \a w.
 * The result matrix \a q forms as \a q = \a a diag{\a w} \a a^T.
 *
 * zMatTQuadNC() and zMatTQuad() calculate a quadratic multiplication of the transpose of \a a amplified
 * by a matrix diagonalizing \a w.
 * The result matrix \a q forms as \a q = \a a^T diag{\a w} \a a.
 *
 * zMatQuad() and zMatTQuad() check if the sizes of \a a, \a w and \a q are consistent, while neither
 * zMatQuadNC() nor zMatTQuadNC() do.
 * \return
 * zMatQuadNC() and zMatTQuadNC() return a pointer \a q.
 * zMatQuad() and zMatTQuad() also return a pointer \a q, if they succeed.
 * Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zMat zMatQuadNC(const zMat a, const zVec w, zMat q);
__ZM_EXPORT zMat zMatQuad(const zMat a, const zVec w, zMat q);
__ZM_EXPORT zMat zMatTQuadNC(const zMat a, const zVec w, zMat q);
__ZM_EXPORT zMat zMatTQuad(const zMat a, const zVec w, zMat q);

/*! \brief quadratic multiplication of matrices.
 *
 * zMulMatMatMatTNC and zMulMatMatMatT() calculate a quadratic multiplication of a matrix \a a amplified
 * by another matrix \a q. The result matrix \a m forms as \a m = \a a \a q \a a^T.
 *
 * zMulMatTMatMatNC and zMulMatTMatMat() calculate a quadratic multiplication of a matrix \a a amplified
 * by another matrix \a q. The result matrix \a m forms as \a m = \a a^T \a q \a a.
 *
 * zMulMatMatMatT() and zMulMatTMatMat() check if the sizes of \a a, \a q and \a m are consistent, while
 * neither zMulMatMatMatTNC() nor zMulMatTMatMatNC() do.
 * \return
 * zMulMatMatMatTNC() and zMulMatTMatMatNC() return a pointer \a m.
 * zMulMatMatMatT() and zMulMatTMatMat() also return a pointer \a m, if they succeed.
 * Otherwise, the null pointer is returned.
 */
__ZM_EXPORT zMat zMulMatMatMatTNC(const zMat a, const zMat q, zMat m);
__ZM_EXPORT zMat zMulMatMatMatT(const zMat a, const zMat q, zMat m);
__ZM_EXPORT zMat zMulMatTMatMatNC(const zMat a, const zMat q, zMat m);
__ZM_EXPORT zMat zMulMatTMatMat(const zMat a, const zMat q, zMat m);

/*! \brief read a matrix from a ZTK format processor. */
__ZM_EXPORT zMat zMatFromZTK(ZTK *ztk);

/*! \brief scan and print a matrix.
 *
 * zMatFScan() scans a 2-dim sequence of double floating-point values from the current position of
 * a file \a fp, and create a new matrix. The format is as follows:
 *  (r, c) {
 *   x11 x12 ... x1c
 *   x21 x22 ... x2c
 *    .   .  .    .
 *    .   .   .   .
 *    .   .    .  .
 *   xr1 xr2 ... xrc
 *  }
 * where \a r and \a c are row and column size of matrix respectively.
 *
 * zMatScan() scans a 2-dim sequence of double values according to the above same format from the
 * standard input.
 *
 * zMatFPrint() prints a matrix \a m to the current position of a file \a fp in the above format.
 *
 * zMatPrint() prints \a m to the standard output.
 *
 * zMatImg() visualizes \a m using one-charactor collage, grading each component into nine groups
 * represented by '@Oo. ,x*M' in the ascent order. This function is particularly for debug.
 * \return
 * zMatFScan() and zMatScan() return a pointer to the newly created matrix.
 *
 * zMatFPrint() and zMatPrint() return no values.
 */
__ZM_EXPORT zMat zMatFScan(FILE *fp);
__ZM_EXPORT void zMatFPrint(FILE *fp, const zMat m);
#define zMatScan()   zMatFScan( stdin )
#define zMatPrint(m) zMatFPrint( stdout, (m) )
__ZM_EXPORT void zMatImg(const zMat m);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace mat {
template<typename... Args> inline zMat setElemList(zMat m, Args... args){
  if( zMatRowSizeNC(m) * zMatColSizeNC(m) != (int)sizeof...(args) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zMatSetElemList( m, static_cast<double>( args )... );
}
inline zMat setElemVList(zMat m, va_list args){ return zMatSetElemVList( m, args ); }
inline zMat alloc(int rowsize, int colsize){ return zMatAlloc( rowsize, colsize ); }
inline zMat allocSqr(int size){ return zMatAllocSqr( size ); }
template<typename... Args> inline zMat createList(int rowsize, int colsize, Args... args){
  if( rowsize * colsize != (int)sizeof...(args) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH );
    return NULL;
  }
  return zMatCreateList( rowsize, colsize, static_cast<double>( args )... );
}
inline void free(zMat m){ zMatFree( m ); }
template<typename... Mats> inline void freeAtOnce(Mats... ms){ zMatFreeAtOnce( (int)sizeof...(ms), static_cast<zMat>( ms )... ); }
inline zMat zero(zMat m){ return zMatZero( m ); }
inline zMat touchup(zMat m, double tol){ return zMatTouchup( m, tol ); }
inline zMat ident(zMat m){ return zMatIdent( m ); }
inline zMat diag(zMat m, const zVec d){ return zMatDiag( m, d ); }
inline zMat randUniform(zMat m, double min, double max){ return zMatRandUniform( m, min, max ); }
inline zMat rand(zMat m, const zMat min, const zMat max){ return zMatRand( m, min, max ); }
inline zMat copy(const zMat src, zMat dest){ return zMatCopy( src, dest ); }
inline zMat copyArray(const double array[], int rowsize, int colsize, zMat m){ return zMatCopyArray( array, rowsize, colsize, m ); }
inline zMat clone(const zMat src){ return zMatClone( src ); }
inline zMat cloneArray(const double array[], int rowsize, int colsize){ return zMatCloneArray( array, rowsize, colsize ); }
inline zMat get(const zMat src, int row, int col, zMat dest){ return zMatGet( src, row, col, dest ); }
inline zMat getT(const zMat src, int row, int col, zMat dest){ return zMatTGet( src, row, col, dest ); }
inline zMat put(zMat dest, int row, int col, const zMat src){ return zMatPut( dest, row, col, src ); }
inline zMat putT(zMat dest, int row, int col, const zMat src){ return zMatTPut( dest, row, col, src ); }
inline zVec getRow(const zMat m, int row, zVec v){ return zMatGetRow( m, row, v ); }
inline zVec getCol(const zMat m, int col, zVec v){ return zMatGetCol( m, col, v ); }
inline zMat putRow(zMat m, int row, const zVec v){ return zMatPutRow( m, row, v ); }
inline zMat putCol(zMat m, int col, const zVec v){ return zMatPutCol( m, col, v ); }
inline zMat swapRow(zMat m, int row1, int row2){ return zMatSwapRow( m, row1, row2 ); }
inline zMat swapCol(zMat m, int col1, int col2){ return zMatSwapCol( m, col1, col2 ); }
inline void shift(zMat m, double k){ zMatShift( m, k ); }
inline double elemMax(const zMat m, int *ir, int *ic){ return zMatElemMax( m, ir, ic ); }
inline double elemMin(const zMat m, int *ir, int *ic){ return zMatElemMin( m, ir, ic ); }
inline double elemAbsMax(const zMat m, int *ir, int *ic){ return zMatElemAbsMax( m, ir, ic ); }
inline double elemAbsMin(const zMat m, int *ir, int *ic){ return zMatElemAbsMin( m, ir, ic ); }
inline bool equal(const zMat m1, const zMat m2, double tol){ return zMatEqual( m1, m2, tol ); }
inline bool match(const zMat m1, const zMat m2){ return zMatMatch( m1, m2 ); }
inline bool isTol(const zMat m, double tol){ return zMatIsTol( m, tol ); }
inline bool isTiny(const zMat m){ return zMatIsTiny( m ); }
inline bool isDiag(const zMat m, double tol){ return zMatIsDiag( m, tol ); }
inline bool isIdent(const zMat m, double tol){ return zMatIsIdent( m, tol ); }
inline bool isSymmetric(const zMat m){ return zMatIsSymmetric( m ); }
inline zMat rowResize(zMat m, int size){ return zMatRowResize( m, size ); }
inline zMat colResize(zMat m, int size){ return zMatColResize( m, size ); }
inline zMat resize(zMat m, int rowsize, int colsize){ return zMatResize( m, rowsize, colsize ); }
inline zMat add(const zMat m1, const zMat m2, zMat m){ return zMatAdd( m1, m2, m ); }
inline zMat sub(const zMat m1, const zMat m2, zMat m){ return zMatSub( m1, m2, m ); }
inline zMat rev(const zMat m1, zMat m){ return zMatRev( m1, m ); }
inline zMat mul(const zMat m1, double k, zMat m){ return zMatMul( m1, k, m ); }
inline zMat div(const zMat m1, double k, zMat m){ return zMatDiv( m1, k, m ); }
inline zMat cat(const zMat m1, double k, const zMat m2, zMat m){ return zMatCat( m1, k, m2, m ); }
inline zMat add(zMat m1, const zMat m2){ return zMatAddDRC( m1, m2 ); }
inline zMat sub(zMat m1, const zMat m2){ return zMatSubDRC( m1, m2 ); }
inline zMat rev(zMat m){ return zMatRevDRC( m ); }
inline zMat mul(zMat m, double k){ return zMatMulDRC( m, k ); }
inline zMat div(zMat m, double k){ return zMatDivDRC( m, k ); }
inline zMat cat(zMat m1, double k, const zMat m2){ return zMatCatDRC( m1, k, m2 ); }
inline double sqrNorm(const zMat m){ return zMatSqrNorm( m ); }
inline double norm(const zMat m){ return zMatNorm( m ); }
inline double infNorm(const zMat m){ return zMatInfNorm( m ); }
inline zMat transpose(const zMat m, zMat tm){ return zMatT( m, tm ); }
inline zMat transpose(zMat m){ return zMatTDRC( m ); }
inline zMat cloneT(const zMat src){ return zMatTClone( src ); }
inline zMat dyad(const zVec v1, const zVec v2, zMat dyad){ return zVecDyad( v1, v2, dyad ); }
inline zMat addDyad(zMat m, const zVec v1, const zVec v2){ return zMatAddDyad( m, v1, v2 ); }
inline zMat subDyad(zMat m, const zVec v1, const zVec v2){ return zMatSubDyad( m, v1, v2 ); }
inline zMat catDyad(zMat m, double k, const zVec v1, const zVec v2){ return zMatCatDyad( m, k, v1, v2 ); }
inline double trace(const zMat m){ return zMatTrace( m ); }
inline zVec mul(const zMat m, const zVec v1, zVec v){ return zMulMatVec( m, v1, v ); }
inline zVec mul(const zMat m, zVec v){ return zMulMatVecDRC( m, v ); }
inline zMat mul(const zMat m1, const zMat m2, zMat m){ return zMulMatMat( m1, m2, m ); }
inline zVec mulT(const zMat m, const zVec v1, zVec v){ return zMulMatTVec( m, v1, v ); }
inline zVec mulT(const zMat m, zVec v){ return zMulMatTVecDRC( m, v ); }
inline zMat mulT(const zMat m1, const zMat m2, zMat m){ return zMulMatTMat( m1, m2, m ); }
inline zMat mulMatT(const zMat m1, const zMat m2, zMat m){ return zMulMatMatT( m1, m2, m ); }
inline zVec addMul(const zVec v0, const zMat m, const zVec v1, zVec v){ return zVecAddMulMatVec( v0, m, v1, v ); }
inline zVec subMul(const zVec v0, const zMat m, const zVec v1, zVec v){ return zVecSubMulMatVec( v0, m, v1, v ); }
inline zVec addMul(zVec v0, const zMat m, const zVec v1){ return zVecAddMulMatVecDRC( v0, m, v1 ); }
inline zVec subMul(zVec v0, const zMat m, const zVec v1){ return zVecSubMulMatVecDRC( v0, m, v1 ); }
inline zMat quad(const zMat a, const zVec w, zMat q){ return zMatQuad( a, w, q ); }
inline zMat quad(const zMat a, const zMat q, zMat m){ return zMulMatMatMatT( a, q, m ); }
inline zMat quadT(const zMat a, const zVec w, zMat q){ return zMatTQuad( a, w, q ); }
inline zMat quadT(const zMat a, const zMat q, zMat m){ return zMulMatTMatMat( a, q, m ); }
inline zMat fromZTK(ZTK *ztk){ return zMatFromZTK( ztk ); }
inline zMat fscan(FILE *fp){ return zMatFScan( fp ); }
inline zMat scan(){ return zMatScan(); }
inline void fprint(FILE *fp, const zMat m){ zMatFPrint( fp, m ); }
inline void print(const zMat m){ zMatPrint( m ); }
inline void img(const zMat m){ zMatImg( m ); }
} } /* namespace zm::mat */

/* C++ methods */
inline void *zMatStruct::operator new(size_t size){
  void *ptr;
  if( !( ptr = zAlloc( char, size ) ) ){
    ZALLOCERROR();
    throw std::bad_alloc();
  }
  return ptr;
}
inline void *zMatStruct::operator new(size_t, void *ptr) noexcept{ return ptr; }
inline void zMatStruct::operator delete(void *ptr) noexcept{ free( ptr ); }
inline void zMatStruct::operator delete(void *, void *) noexcept{}
inline bool zMatStruct::isSqr() const{ return zMatIsSqr( const_cast<zMat>(this) ); }
inline void zMatStruct::assignArray(int _rowsize, int _colsize, double *_buf){ zMatAssignArray( this, _rowsize, _colsize, _buf ); }
inline double *zMatStruct::operator[](int rowpos){ return zMatRowBufNC(this,rowpos); }
inline const double *zMatStruct::operator[](int rowpos) const{ return zMatRowBufNC(this,rowpos); }
template<typename... Args> inline zMat zMatStruct::setList(Args... args){ return zm::mat::setElemList( this, args... ); }
inline zMat zMatStruct::zero(){ return zMatZero( this ); }
inline zMat zMatStruct::touchup(double tol = zTOL){ return zMatTouchup( this, tol ); }
inline zMat zMatStruct::ident(){ return zMatIdent( this ); }
inline zMat zMatStruct::diag(const zVec d){ return zMatDiag( this, d ); }
inline zMat zMatStruct::randUniform(double min, double max){ return zMatRandUniform( this, min, max ); }
inline zMat zMatStruct::rand(const zMat min, const zMat max){ return zMatRand( this, min, max ); }
inline void _zMatStructCheckSize(const zMatStruct &m1, const zMatStruct &m2, const char *op){
  if( !zMatSizeEqual( &m1, &m2 ) )
    throw zm::size_mismatch( std::string( "zMatStruct::operator" ) + op + ": size mismatch" );
}
inline void _zMatStructCheckDiv(double k, const char *op){
  if( k == 0 )
    throw zm::zero_division( std::string( "zMatStruct::operator" ) + op + ": division by zero" );
}
inline void _zMatStructMove(zMatStruct &src, zMatStruct &dest) noexcept{
  zArray2Free( &dest );
  dest.mode = src.mode;
  dest.capacity[0] = src.capacity[0]; dest.capacity[1] = src.capacity[1];
  dest.size[0] = src.size[0]; dest.size[1] = src.size[1];
  dest.buf = src.buf;
  zArray2Init( &src );
}
inline zMatStruct::zMatStruct(zMatStruct &&src) noexcept : _zMatStruct(){ _zMatStructMove( src, *this ); }
inline zMatStruct &zMatStruct::operator=(const zMatStruct &src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE ){
    zMatStruct tmp( src.size[0], src.size[1] );
    zMatCopyNC( const_cast<zMat>(&src), &tmp );
    _zMatStructMove( tmp, *this );
  } else{
    _zMatStructCheckSize( *this, src, "=" );
    zMatCopyNC( const_cast<zMat>(&src), this );
  }
  return *this;
}
inline zMatStruct &zMatStruct::operator=(zMatStruct &&src){
  if( this == &src ) return *this;
  if( mode == ZEDA_ARRAY_NONE )
    _zMatStructMove( src, *this );
  else{
    _zMatStructCheckSize( *this, src, "=" );
    zMatCopyNC( &src, this );
  }
  return *this;
}
inline zMatStruct &zMatStruct::operator+=(const zMatStruct &m){
  _zMatStructCheckSize( *this, m, "+=" );
  zMatAddNCDRC( this, const_cast<zMat>(&m) );
  return *this;
}
inline zMatStruct &zMatStruct::operator-=(const zMatStruct &m){
  _zMatStructCheckSize( *this, m, "-=" );
  zMatSubNCDRC( this, const_cast<zMat>(&m) );
  return *this;
}
inline zMatStruct &zMatStruct::operator*=(double k){
  zMatMulNCDRC( this, k );
  return *this;
}
inline zMatStruct &zMatStruct::operator/=(double k){
  _zMatStructCheckDiv( k, "/=" );
  zMatDivNCDRC( this, k );
  return *this;
}
inline zMat zMatStruct::copyArray(int _rowsize, int _colsize, const double array[]){ return zMatCopyArray( array, _rowsize, _colsize, this ); }
inline zMat zMatStruct::clone() const{ return zMatClone( const_cast<zMat>(this) ); }
inline zMat zMatStruct::get(int rowpos, int colpos, zMat dest) const{ return zMatGet( const_cast<zMat>(this), rowpos, colpos, dest ); }
inline zMat zMatStruct::getT(int rowpos, int colpos, zMat dest) const{ return zMatTGet( const_cast<zMat>(this), rowpos, colpos, dest ); }
inline zMat zMatStruct::put(int rowpos, int colpos, zMat dest) const{ return zMatPut( dest, rowpos, colpos, const_cast<zMat>(this) ); }
inline zMat zMatStruct::putT(int rowpos, int colpos, zMat dest) const{ return zMatTPut( dest, rowpos, colpos, const_cast<zMat>(this) ); }
inline zVec zMatStruct::getRow(int rowpos, zVec v) const{ return zMatGetRow( const_cast<zMat>(this), rowpos, v ); }
inline zVec zMatStruct::getCol(int colpos, zVec v) const{ return zMatGetCol( const_cast<zMat>(this), colpos, v ); }
inline zMat zMatStruct::putRow(int rowpos, const zVec v){ return zMatPutRow( this, rowpos, v ); }
inline zMat zMatStruct::putCol(int colpos, const zVec v){ return zMatPutCol( this, colpos, v ); }
inline zMat zMatStruct::swapRow(int row1, int row2){ return zMatSwapRow( this, row1, row2 ); }
inline zMat zMatStruct::swapCol(int col1, int col2){ return zMatSwapCol( this, col1, col2 ); }
inline void zMatStruct::shiftDiag(double shift){ zMatShift( this, shift ); }
inline double zMatStruct::elemMax(int &ir, int &ic) const{ return zMatElemMax( const_cast<zMat>(this), &ir, &ic ); }
inline double zMatStruct::elemMin(int &ir, int &ic) const{ return zMatElemMin( const_cast<zMat>(this), &ir, &ic ); }
inline double zMatStruct::elemAbsMax(int &ir, int &ic) const{ return zMatElemAbsMax( const_cast<zMat>(this), &ir, &ic ); }
inline double zMatStruct::elemAbsMin(int &ir, int &ic) const{ return zMatElemAbsMin( const_cast<zMat>(this), &ir, &ic ); }
inline bool zMatStruct::isTol(double tol = zTOL) const{ return zMatIsTol( const_cast<zMat>(this), tol ); }
inline bool zMatStruct::isDiag(double tol = zTOL) const{ return zMatIsDiag( const_cast<zMat>(this), tol ); }
inline bool zMatStruct::isIdent(double tol = zTOL) const{ return zMatIsIdent( const_cast<zMat>(this), tol ); }
inline bool zMatStruct::isSymmetric() const{ return zMatIsSymmetric( const_cast<zMat>(this) ); }
inline zMat zMatStruct::rowResize(int _size){ return zMatRowResize( this, _size ); }
inline zMat zMatStruct::colResize(int _size){ return zMatColResize( this, _size ); }
inline zMat zMatStruct::resize(int _rowsize, int _colsize){ return zMatResize( this, _rowsize, _colsize ); }
inline double zMatStruct::sqrNorm() const{ return zMatSqrNorm( const_cast<zMat>(this) ); }
inline double zMatStruct::norm() const{ return zMatNorm( const_cast<zMat>(this) ); }
inline double zMatStruct::infNorm() const{ return zMatInfNorm( const_cast<zMat>(this) ); }
inline zMat zMatStruct::transpose(zMat tmat) const{ return zMatT( const_cast<zMat>(this), tmat ); }
inline double zMatStruct::trace() const{ return zMatTrace( const_cast<zMat>(this) ); }
/* an rvalue owning its buffer is reused for the result; a borrowed one is not to overwrite the lent buffer. */
inline zMatStruct operator-(const zMatStruct &m){
  zMatStruct ret( m.size[0], m.size[1] );
  zMatRevNC( const_cast<zMat>(&m), &ret );
  return ret;
}
inline zMatStruct operator-(zMatStruct &&m){
  if( !zArray2IsAllocated( &m ) ) return -static_cast<const zMatStruct &>( m );
  zMatRevNCDRC( &m );
  return std::move( m );
}
inline zMatStruct operator+(const zMatStruct &m1, const zMatStruct &m2){
  _zMatStructCheckSize( m1, m2, "+" );
  zMatStruct ret( m1.size[0], m1.size[1] );
  zMatAddNC( const_cast<zMat>(&m1), const_cast<zMat>(&m2), &ret );
  return ret;
}
inline zMatStruct operator+(zMatStruct &&m1, const zMatStruct &m2){
  if( !zArray2IsAllocated( &m1 ) ) return static_cast<const zMatStruct &>( m1 ) + m2;
  return std::move( m1 += m2 );
}
inline zMatStruct operator+(const zMatStruct &m1, zMatStruct &&m2){
  return std::move( m2 ) + m1;
}
inline zMatStruct operator+(zMatStruct &&m1, zMatStruct &&m2){
  return zArray2IsAllocated( &m1 ) ? std::move( m1 ) + static_cast<const zMatStruct &>( m2 ) : std::move( m2 ) + static_cast<const zMatStruct &>( m1 );
}
inline zMatStruct operator-(const zMatStruct &m1, const zMatStruct &m2){
  _zMatStructCheckSize( m1, m2, "-" );
  zMatStruct ret( m1.size[0], m1.size[1] );
  zMatSubNC( const_cast<zMat>(&m1), const_cast<zMat>(&m2), &ret );
  return ret;
}
inline zMatStruct operator-(zMatStruct &&m1, const zMatStruct &m2){
  if( !zArray2IsAllocated( &m1 ) ) return static_cast<const zMatStruct &>( m1 ) - m2;
  return std::move( m1 -= m2 );
}
inline zMatStruct operator-(const zMatStruct &m1, zMatStruct &&m2){
  if( !zArray2IsAllocated( &m2 ) ) return m1 - static_cast<const zMatStruct &>( m2 );
  _zMatStructCheckSize( m1, m2, "-" );
  zMatSubNC( const_cast<zMat>(&m1), &m2, &m2 );
  return std::move( m2 );
}
inline zMatStruct operator-(zMatStruct &&m1, zMatStruct &&m2){
  return zArray2IsAllocated( &m1 ) ? std::move( m1 ) - static_cast<const zMatStruct &>( m2 ) : static_cast<const zMatStruct &>( m1 ) - std::move( m2 );
}
inline zMatStruct operator*(const zMatStruct &m, double k){
  zMatStruct ret( m.size[0], m.size[1] );
  zMatMulNC( const_cast<zMat>(&m), k, &ret );
  return ret;
}
inline zMatStruct operator*(zMatStruct &&m, double k){
  if( !zArray2IsAllocated( &m ) ) return static_cast<const zMatStruct &>( m ) * k;
  return std::move( m *= k );
}
inline zMatStruct operator*(double k, const zMatStruct &m){ return m * k; }
inline zMatStruct operator*(double k, zMatStruct &&m){ return std::move( m ) * k; }
inline zMatStruct operator/(const zMatStruct &m, double k){
  _zMatStructCheckDiv( k, "/" );
  zMatStruct ret( m.size[0], m.size[1] );
  zMatDivNC( const_cast<zMat>(&m), k, &ret );
  return ret;
}
inline zMatStruct operator/(zMatStruct &&m, double k){
  if( !zArray2IsAllocated( &m ) ) return static_cast<const zMatStruct &>( m ) / k;
  return std::move( m /= k );
}
inline zVecStruct operator*(const zMatStruct &m, const zVecStruct &v){
  if( !zMatColVecSizeEqual( &m, &v ) )
    throw zm::size_mismatch( "zMatStruct::operator*: size mismatch" );
  zVecStruct ret( m.size[0] );
  zMulMatVecNC( const_cast<zMat>(&m), const_cast<zVec>(&v), &ret );
  return ret;
}
inline zMatStruct operator*(const zMatStruct &m1, const zMatStruct &m2){
  if( m1.size[1] != m2.size[0] )
    throw zm::size_mismatch( "zMatStruct::operator*: size mismatch" );
  zMatStruct ret( m1.size[0], m2.size[1] );
  zMulMatMatNC( const_cast<zMat>(&m1), const_cast<zMat>(&m2), &ret );
  return ret;
}
inline bool operator==(const zMatStruct &m1, const zMatStruct &m2){ return zMatMatch( const_cast<zMat>(&m1), const_cast<zMat>(&m2) ); }
inline bool operator!=(const zMatStruct &m1, const zMatStruct &m2){ return !( m1 == m2 ); }
inline std::ostream &operator<<(std::ostream &stream, const zMatStruct *m){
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

#endif /* __ZM_MAT_H__ */

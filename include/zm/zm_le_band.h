/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_le_band - linear equation: band matrix equation.
 */

#ifndef __ZM_LE_BAND_H__
#define __ZM_LE_BAND_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief tridiagonal equation solver.
 *
 * zLETridiagSolve() solves a linear tridiagonal equation m x = d, where
 *  m = | b0 c0  0  .    .      0   |
 *      | a1 b1 c1  .    .      0   |
 *      |  0 a2 b2 c2    .      0   |
 *      |  0  0 a3  .    .      .   |
 *      |     .          .      .   |
 *      |     .          .      .   |
 *      |  0  0  .  . a(n-1) b(n-1) |
 *  d = [ d0 d1 ... d(n-1) ]^T
 * Vectors \a a, \a b, \a c, and \a d store the above (a0, ..., a(n-1)), (b0, ..., b(n-1)), (c0, ..., c(n-1)),
 * and (d0, ..., d(n-1)), respectively. Note that the first component of \a a and the last component of
 * \a c does not have any meanings.
 * The answer will be set in \a ans.
 * The equation is solved based on Gaussian elimination with partial pivoting, which works for matrices
 * that are not diagonally dominant.
 *
 * zLETridiagSolveDST() destructively modifies \a a, \a b and \a d during solving the equation, while
 * \a c is not modified.
 * \return
 * zLETridiagSolve() and zLETridiagSolveDST() return a pointer \a ans if they succeed. Otherwise, they
 * return the null pointer.
 */
__ZM_EXPORT zVec zLETridiagSolveDST(zVec a, zVec b, zVec c, zVec d, zVec ans);
__ZM_EXPORT zVec zLETridiagSolve(const zVec a, const zVec b, const zVec c, const zVec d, zVec ans);

/*! \brief Cholesky decomposition of a symmetric band matrix and linear equation solver with it.
 *
 * zMatBandDecompCholesky() decomposes a positive definite symmetric band matrix A into U^T U, where U is
 * an upper triangular band matrix. If A is an n x n matrix whose (i,j) component is zero for |i-j| > w,
 * it is represented by an n x (w+1) matrix \a m that stores the upper half of the band as
 *  m = | a(0,0)     a(0,1)     .  a(0,w)   |
 *      | a(1,1)     a(1,2)     .  a(1,w+1) |
 *      |   .          .              .     |
 *      | a(n-2,n-2) a(n-2,n-1) .     *     |
 *      | a(n-1,n-1)   *        .     *     |
 * namely, the (i,k) component of \a m is a(i,i+k). The components denoted by * are not referred.
 * U is put into \a u in the same format. \a m and \a u can be the same matrix.
 *
 * A is regarded as not positive definite if a pivot is not greater than zTOL times the original diagonal
 * component in the same row, so that the result does not depend on the scale of each variable.
 * Rows and columns are not exchanged in order to keep the band. Use zMatDecompCholesky() for positive
 * semi-definite matrices.
 *
 * zLEBandSolveCholesky() solves a linear equation A x = \a b, where \a u is the factor of A obtained by
 * zMatBandDecompCholesky(). The answer is put into \a ans. \a b and \a ans can be the same vector.
 * \return
 * zMatBandDecompCholesky() returns the true value if it succeeds. If the sizes of \a m and \a u mismatch
 * or A is not positive definite, it returns the false value. In the latter case, \a u is broken.
 *
 * zLEBandSolveCholesky() returns a pointer \a ans if it succeeds. If the sizes of \a u, \a b and \a ans
 * mismatch, it returns the null pointer.
 */
__ZM_EXPORT bool zMatBandDecompCholesky(const zMat m, zMat u);
__ZM_EXPORT zVec zLEBandSolveCholesky(const zMat u, const zVec b, zVec ans);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace mat {
inline bool bandDecompCholesky(const zMat m, zMat u){ return zMatBandDecompCholesky( m, u ); }
} } /* namespace zm::mat */
namespace zm { namespace le {
inline zVec tridiagSolveDST(zVec a, zVec b, zVec c, zVec d, zVec ans){ return zLETridiagSolveDST( a, b, c, d, ans ); }
inline zVec tridiagSolve(const zVec a, const zVec b, const zVec c, const zVec d, zVec ans){ return zLETridiagSolve( a, b, c, d, ans ); }
inline zVec bandSolveCholesky(const zMat u, const zVec b, zVec ans){ return zLEBandSolveCholesky( u, b, ans ); }
} } /* namespace zm::le */
#endif /* __cplusplus */

#endif /* __ZM_LE_BAND_H__ */

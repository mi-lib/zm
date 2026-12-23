/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_le - linear equation.
 */

#ifndef __ZM_LE_H__
#define __ZM_LE_H__

#include <zm/zm_mat_decomp.h>

__BEGIN_DECLS

/*! \brief make a pair of matrix and vector balanced.
 *
 * zMatColBalancingDST() destructively makes a matrix column-balanced. Namely, each column of \a m is
 * divided by the power of two not greater than the absolute-maximum component in the same column.
 *
 * zMatVecRowBalancingDST() destructively makes a pair of matrix \a m and vector \a v row-balanced.
 * Namely, each row of \a m and the corresponding component of \a v are divided by the power of two not
 * greater than the absolute-maximum component in the row.
 *
 * Since the balancing factors are powers of two, the balancing is exact unless the components
 * underflow, and the absolute-maximum component in each column or row of the result is in [1,2).
 *
 * zMatVecBalancingDST() destructively makes a pair of matrix \a m and vector \a v both column- and row-
 * balanced.
 *
 * zMatVecBalancing() makes \a morg and \a vorg balanced, and puts the result into \a m and \a v.
 *
 * They work as preprocesses of a linear equation solver. Actually, zLESolveGaussDST() internally calls
 * zMatVecBalancingDST().
 *
 * The column-balancing factors are stored in \a s for all the functions if it is not the null pointer,
 * where the factor of a column of which all the components are zero is one.
 * It is used for re-balancing. For the original equation \a morg x = \a vorg, the balanced equation is
 * \a m \a s x = v. Thus, the solution \a y of \a m y = v has to be amplified by \a s in such a way as
 * zVecAmpDRC( y, s ).
 * \return
 * zMatColBalancingDST(), zMatVecRowBalancingDST(), and zMatVecBalancingDST() return no values.
 *
 * zMatVecBalancing() returns the false value if size-mismatch happens among arguments. Otherwise, it
 * returns the true value.
 * \sa
 * zLESolveGaussDST
 */
__ZM_EXPORT void zMatColBalancingDST(zMat m, zVec s);
__ZM_EXPORT void zMatVecRowBalancingDST(zMat m, zVec v);
__ZM_EXPORT void zMatVecBalancingDST(zMat m, zVec v, zVec s);
__ZM_EXPORT bool zMatVecBalancing(const zMat morg, const zVec vorg, zMat m, zVec v, zVec s);

/*! \brief make a pair of matrices balanced.
 *
 * zMatMatRowBalancingDST() destructively makes a pair of matrices \a m1 and \a m2 row-balanced
 * simultaneously. Namely, each row of \a m1 and the corresponding row of \a m2 are divided by the power
 * of two not greater than the absolute-maximum component in the row of \a m1.
 *
 * zMatMatBalancingDST() destructively makes a pair of matrices \a m1 and \a m2 both column- and row-
 * balanced.
 *
 * The column-balancing factors are stored in \a s to be used for re-balancing, if it is not the null
 * pointer.
 * \return
 * zMatMatRowBalancingDST() and zMatMatBalancingDST() do not return any value.
 * \sa
 * zMatVecBalancingDST
 */
__ZM_EXPORT void zMatMatRowBalancingDST(zMat m1, zMat m2);
__ZM_EXPORT void zMatMatBalancingDST(zMat m1, zMat m2, zVec s);

/*! \brief directly make a pair of matrices and a vector balanced.
 *
 * zMatMatVecRowBalancingDST() destructively makes a pair of matrices \a m1 and \a m2 and a vector \a v
 * row-balanced simultaneously.
 *
 * zMatMatVecBalancingDST() destructively makes a pair of matrices \a m1 and \a m2 and a vector \a v
 * both column- and row- balanced simultaneously.
 * The column-balancing factors are stored in \a s to be used for re-balancing, if it is not the null
 * pointer.
 * \return
 * zMatMatVecRowBalancingDST() and zMatMatVecBalancingDST() do not return any value.
 * \sa
 * zMatVecBalancingDST, zMatMatBalancingDST
 */
__ZM_EXPORT void zMatMatVecRowBalancingDST(zMat m1, zMat m2, zVec v);
__ZM_EXPORT void zMatMatVecBalancingDST(zMat m1, zMat m2, zVec v, zVec s);

/*! \brief residual b - a x.
 *
 * \notes Sizes are not checked. It is not recommended to use this function in user programs.
 */
__ZM_EXPORT zVec zLEResidual(const zMat a, const zVec b, const zVec x, zVec res);

/*! \brief linear equation solver by Gauss elimination method.
 *
 * zLESolveGauss() solves linear equation \a a x = \a b based on Gaussian elimination.
 * The answer is put into \a ans.
 *
 * zLESolveGaussDST() destructively modifies \a a and \a b while calculating.
 * \a index is a workspace to store the order of pivots.
 * \a s is used for column-balancing, if it is not the null pointer.
 * \a a is regarded as singular if the maximum absolute value of the candidates of a pivot is not greater
 * than zTOL times the maximum absolute component of \a a balanced by zMatVecBalancingDST().
 * \return
 * zLESolveGaussDST() and zLESolveGauss() return a pointer \a ans if they succeed.
 * When \a a is a singular matrix, the equation does not have a unique answer and they return the null pointer.
 */
__ZM_EXPORT zVec zLESolveGaussDST(zMat a, zVec b, zVec ans, zIndex index, zVec s);
__ZM_EXPORT zVec zLESolveGauss(const zMat a, const zVec b, zVec ans);

/*! \brief linear equation solver by LU decomposition method.
 *
 * zLESolveLU() solves linear equation \a l \a u x = \a b based on LU decomposition, where \a l and \a u
 * are supposed to be a lower and an upper triangular matrices, respectively. The answer is put into
 * \a ans.
 * \a index is an index vector for order discription.
 * \a l y = \a b and \a u x = y are solved by zLESolveL() and zLESolveU(), respectively.
 *
 * zLESolveL() needs the pivot index since zLUDecomp() pivots the original coefficient matrix.
 *
 * zLESolveUCP() solves \a u x = \a b, where \a u is an upper triangular matrix with columns permuted by
 * an index vector \a index, namely, the components of \a u at the pivots are one, which are found in
 * the columns \a index[0], \a index[1], ... of \a u in this order. Such \a u is obtained by the LU
 * decomposition with complete pivoting zMatDecompLUCP(), where \a index corresponds to its column index.
 * \return
 * zLESolveLU(), zLESolveL(), zLESolveU() and zLESolveUCP() return a pointer \a ans, if succeeding. Otherwise, they
 * return the null pointer if the original matrix is singular.
 * \sa
 * zLUDecomp
 */
__ZM_EXPORT zVec zLESolveL(const zMat l, const zVec b, zVec ans, const zIndex index);
__ZM_EXPORT zVec zLESolveU(const zMat u, const zVec b, zVec ans);
__ZM_EXPORT zVec zLESolveUCP(const zMat u, const zVec b, zVec ans, const zIndex index);
__ZM_EXPORT zVec zLESolveLU(const zMat l, const zMat u, const zVec b, zVec ans, const zIndex index);

/*! \brief linear equation solver by Cholesky decomposition method.
 *
 * zLESolveCholesky() and zLESolveCholeskyGen() solve linear equation \a l \a l ^T x = \a b, where \a l is
 * the Cholesky factor of a positive semi-definite symmetric matrix obtained by zMatDecompCholesky(),
 * namely, the rows \a index[0], \a index[1], ... of \a l are lower triangular in this order. The answer
 * is put into \a ans. \a b and \a ans can be the same vector.
 * If the matrix is degenerated, the column size of \a l is the rank r of the matrix, which is smaller
 * than the row size. Then, zLESolveCholeskyGen() sets the components \a index[r], \a index[r+1], ... of
 * the answer, which correspond to the dependent rows, for zero, and finds the other components from the
 * equations of the rows \a index[0], ..., \a index[r-1]. Note that it is not the minimum-norm solution,
 * and that the equations of the dependent rows are not satisfied unless \a b is consistent with them.
 * The factor \a l in the same format is also obtained by the LQ decomposition of a matrix m by
 * zMatDecompLQ(), where \a l \a l ^T = m m^T.
 * zLESolveCholesky() does not accept a rank-deficient \a l, which is known from the column size of \a l.
 * \return
 * zLESolveCholesky() and zLESolveCholeskyGen() return a pointer \a ans if they succeed. If the sizes of
 * \a l, \a b, \a ans and \a index mismatch or the column size of \a l is larger than the row size, they
 * return the null pointer. zLESolveCholesky() also returns the null pointer if \a l is rank-deficient,
 * where \a ans is not modified.
 * \sa
 * zMatDecompCholesky, zMatDecompLQ
 */
__ZM_EXPORT zVec zLESolveCholesky(const zMat l, const zVec b, zVec ans, const zIndex index);
__ZM_EXPORT zVec zLESolveCholeskyGen(const zMat l, const zVec b, zVec ans, const zIndex index);

/*! \brief linear equation solver by LU decomposition method and residual iteration.
 *
 * zLESolveLURI() solves linear equation \a a x = \a b based on LU decomposition and improves accuracy
 * by residual iteration. The answer is put into \a ans.
 * The equation is balanced by zMatVecBalancingDST() before the decomposition, so that the regularity of
 * \a a is judged regardless of the scales of the rows and columns.
 * The residual is computed as accurately as in twice the working precision by Dot2 algorithm (T. Ogita,
 * S. M. Rump and S. Oishi, Accurate Sum and Dot Product, SIAM J. Sci. Comput., 26(6), pp. 1955-1988,
 * 2005), so that the error of the answer decreases through the iteration even for an ill-conditioned
 * matrix unless the condition number is comparable to the inverse of the machine epsilon.
 * \return
 * zLESolveLURI() returns a pointer \a ans if succeeds.
 * If \a a is not a regular matrix, meaning that the equation does not have a unique answer, it returns
 * the null pointer.
 */
__ZM_EXPORT zVec zLESolveLURI(const zMat a, const zVec b, zVec ans);

/*! \brief linear equation solver by Gauss-Seidel method.
 *
 * zLESolveGaussSeidel() solves linear equation \a a x = \a b based on Gauss-Seidel's method.
 * The answer (x in the equation) is put into \a ans.
 * The iteration is regarded as converged if the maximum absolute change of the components of the
 * answer in an iteration is not greater than zTOL times the maximum absolute component of the answer.
 * It is typically utilized for sparse equation, namely, an equation with a sparse coefficient matrix \a a.
 * \return
 * zLESolveGaussSeidel() returns a pointer \a ans if succeeds or the iteration does not converge within
 * ZM_MAX_ITER_NUM times (defined in zm_misc.h).
 *
 * If the sizes of \a a, \b, and \a ans do not match, or it fails to allocate working memory, it returns
 * the null pointer.
 * \notes
 * Since Gauss-Seidel's method is an iterating computation, it might not converge to a certain vector.
 * Iteration is executed up to ZM_MAX_ITER_NUM times. If the iteration does not finish even after trying
 * over ZM_MAX_ITER_NUM times, the function gives it up to calculate.
 */
__ZM_EXPORT zVec zLESolveGaussSeidel(const zMat a, const zVec b, zVec ans);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace le {
inline void matColBalancingDST(zMat m, zVec s){ zMatColBalancingDST( m, s ); }
inline void matVecRowBalancingDST(zMat m, zVec v){ zMatVecRowBalancingDST( m, v ); }
inline void matVecBalancingDST(zMat m, zVec v, zVec s){ zMatVecBalancingDST( m, v, s ); }
inline bool matVecBalancing(const zMat morg, const zVec vorg, zMat m, zVec v, zVec s){ return zMatVecBalancing( morg, vorg, m, v, s ); }
inline void matMatRowBalancingDST(zMat m1, zMat m2){ zMatMatRowBalancingDST( m1, m2 ); }
inline void matMatBalancingDST(zMat m1, zMat m2, zVec s){ zMatMatBalancingDST( m1, m2, s ); }
inline void matMatVecRowBalancingDST(zMat m1, zMat m2, zVec v){ zMatMatVecRowBalancingDST( m1, m2, v ); }
inline void matMatVecBalancingDST(zMat m1, zMat m2, zVec v, zVec s){ zMatMatVecBalancingDST( m1, m2, v, s ); }
inline zVec residual(const zMat a, const zVec b, const zVec x, zVec res){ return zLEResidual( a, b, x, res ); }
inline zVec solveGaussDST(zMat a, zVec b, zVec ans, zIndex index, zVec s){ return zLESolveGaussDST( a, b, ans, index, s ); }
inline zVec solveGauss(const zMat a, const zVec b, zVec ans){ return zLESolveGauss( a, b, ans ); }
inline zVec solveL(const zMat l, const zVec b, zVec ans, const zIndex index){ return zLESolveL( l, b, ans, index ); }
inline zVec solveU(const zMat u, const zVec b, zVec ans){ return zLESolveU( u, b, ans ); }
inline zVec solveUCP(const zMat u, const zVec b, zVec ans, const zIndex index){ return zLESolveUCP( u, b, ans, index ); }
inline zVec solveLU(const zMat l, const zMat u, const zVec b, zVec ans, const zIndex index){ return zLESolveLU( l, u, b, ans, index ); }
inline zVec solveCholesky(const zMat l, const zVec b, zVec ans, const zIndex index){ return zLESolveCholesky( l, b, ans, index ); }
inline zVec solveCholeskyGen(const zMat l, const zVec b, zVec ans, const zIndex index){ return zLESolveCholeskyGen( l, b, ans, index ); }
inline zVec solveLURI(const zMat a, const zVec b, zVec ans){ return zLESolveLURI( a, b, ans ); }
inline zVec solveGaussSeidel(const zMat a, const zVec b, zVec ans){ return zLESolveGaussSeidel( a, b, ans ); }
} } /* namespace zm::le */
#endif /* __cplusplus */

#include <zm/zm_mat_inv.h>      /* determinant and inverse matrix */
#include <zm/zm_le_tridiag.h>   /* tridiagonal equation */

#endif /* __ZM_LE_H__ */

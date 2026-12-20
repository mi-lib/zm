/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat_inv - determinant, inverse matrix and Moore-Penrose inverse matrix.
 */

#ifndef __ZM_MAT_INV_H__
#define __ZM_MAT_INV_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief determinant and inverse of matrix.
 *
 * zMatDet() calculates the determinant value of the matrix \a m.
 * zMatDetDST() destructively modifies \a m when calculating the determinant.
 * \a index is an index vector for calculation, which has to be ordered by zIndexOrder() before
 * calling zMatDetDST().
 *
 * zMatAdj() calculates the adjoint matrix of \a m. The result is put into \a adj.
 * \a m must be a square matrix.
 *
 * zMulInvMatMat() calculates a multiplication of the inverse matrix of \a m1 and \a m2. The result
 * is put into \a m, i.e. \a m = \a m1^-1 \a m2
 *
 * zMulMatInvMat() calculates a multiplication of \a m1 and the inverse matrix of \a m2. The result
 * is put into \a m, i.e. \a m = \a m1 \a m2^-1
 *
 * zMatInv() calculates the inverse matrix of \a m and set it into \a im.
 *
 * The inverse matrices are computed by Gaussian elimination as well as zLESolveGauss(), where the
 * matrix to be inverted is regarded as singular in the same way with zLESolveGauss().
 * \return
 * zMatDet() and zMatDetDST() return the determinant of the given matrix.
 *
 * zMatAdj() returns a pointer \a adj.
 *
 * zMulInvMatMat() and zMulMatInvMat() return a pointer \a m, if succeeding. The null pointer is
 * returned if \a m1 (\a m2 for zMulMatInvMat()) is singular.
 *
 * zMatInv() returns a pointer \a im, if succeeding. The null pointer is returned if \a m is singular.
 * \sa
 * zMatInvHotelling
 */
__ZM_EXPORT double zMatDetDST(zMat m, zIndex index);
__ZM_EXPORT double zMatDet(const zMat m);
__ZM_EXPORT zMat zMatAdj(const zMat m, zMat adj);
__ZM_EXPORT zMat zMulInvMatMat(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMulMatInvMat(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT zMat zMatInv(const zMat m, zMat im);

/*! \brief multiplication of inverse matrix and matrix.
 *
 * zMulInvMatMatAndVecDST(), zMulInvMatMatAndVecNC(), and zMulInvMatMatAndVec() multiplies a matrix
 * \a m2 and a vector \a v by an inverse of a matrix \a m1 simultaneously.
 * zMulInvMatMatAndVecDST() destructively modifies \a m1.
 * zMulInvMatMatAndVecNC() does not check sizes of \a m1, \a m2, and \a v.
 * \return
 * zMulInvMatMatAndVecDST(), zMulInvMatMatAndVecNC(), and zMulInvMatMatAndVec() return the pointer \a m1,
 * if they succeed.
 * zMulInvMatMatAndVecDST() returns the null pointer if \a m1 is singular (judged in the same way with
 * zLESolveGauss()).
 * zMulInvMatMatAndVecNC() returns the null pointer if it fails to allocate matrices and vectors for
 * internal workspace.
 * zMulInvMatMatAndVec() returns the null pointer if sizes of \a m1, \a m2, and \a v are not consistent.
 * \sa
 * zMulInvMatMat, zLESolveGaussDST, zLESolveGauss
 */
__ZM_EXPORT zMat zMulInvMatMatAndVecDST(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans, zIndex idx, zVec s);
__ZM_EXPORT zMat zMulInvMatMatAndVecNC(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans);
__ZM_EXPORT zMat zMulInvMatMatAndVec(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans);

/*! \brief inverse matrix by Hotelling's method.
 *
 * zMatInvHotelling() computes the inverse matrix of a given matrix \a m by Hotelling's method.
 * The result is put into \a im, if it succeeds.
 * \a tol is the tollerance of iteration.
 * \a iter is the maximum number of iteration. If zero is given for it, Z_MAX_ITER_NUM defined in
 * "zm_misc.h" is used instead.
 * \return
 * zMatInvHotelling() returns the pointer \a im if succeeds. If it fails to allocate for working
 * memories, or \a m is not a square matrix, or the sizes of \a m'and \a im do not match, the
 * null pointer is returned.
 * \sa
 * zMatInv
 */
__ZM_EXPORT zMat zMatInvHotelling(const zMat m, zMat im, double tol, int iter);

/*! \brief Moore-Penrose inverse matrix.
 *
 * zMatMPInv() calculates the Moore-Penrose inverse (MP-inverse) matrix of an arbitrary matrix \a m.
 * The result is put into \a mp. Suppose a matrix B is the MP-inverse matrix of a matrix A. The
 * following relations are satisfied.
 *   A B A = A
 *   B A B = B
 *   ( A B )^T = A B
 *   ( B A )^T = B A
 * It is computed with the LQ decomposition \a m = L Q (see zMatDecompLQReorth()) as \a mp = Q^T L#, where
 * L# is the MP-inverse matrix of the column-full-rank matrix L, which is found by forward substitution
 * if L is square, or with the QR decomposition of L based on Householder's method otherwise. The rank
 * is detected in the LQ decomposition, and the directions regarded as degenerated are discarded.
 *
 * zMatMPInvNull() calculates the MP-inverse matrix \a mp of \a m, and simultaneously the null-space
 * projector \a mn = \a mp \a m - I, where I is the identity matrix.
 *
 * zMulMPInvMatMat() multiplies the MP-inverse matrix of \a m1 by \a m2 from the left side without
 * forming the MP-inverse matrix explicitly, and puts the result into \a m. \a m2 and \a m can be the
 * same matrix.
 *
 * zMatMPInvPenrose() calculates the MP-inverse matrix \a mp of \a m based on Penrose's iterative method.
 * \return
 * zMatMPInv(), zMatMPInvNull() and zMatMPInvPenrose() return the rank of \a m. zMatMPInv() and
 * zMatMPInvNull() return -1 if the sizes of the matrices do not match or they fail to allocate
 * internal workspace.
 * zMulMPInvMatMat() returns a pointer \a m if it succeeds, or the null pointer otherwise.
 */
__ZM_EXPORT int zMatMPInv(const zMat m, zMat mp);
__ZM_EXPORT int zMatMPInvNull(const zMat m, zMat mp, zMat mn);
__ZM_EXPORT zMat zMulMPInvMatMat(const zMat m1, const zMat m2, zMat m);
__ZM_EXPORT int zMatMPInvPenrose(const zMat m, zMat mp);

__END_DECLS

#ifdef __cplusplus
namespace zm { namespace matrix {
inline double detDST(zMat m, zIndex index){ return zMatDetDST( m, index ); }
inline double det(const zMat m){ return zMatDet( m ); }
inline zMat adj(const zMat m, zMat adj){ return zMatAdj( m, adj ); }
inline zMat mulInvMatMat(const zMat m1, const zMat m2, zMat m){ return zMulInvMatMat( m1, m2, m ); }
inline zMat mulMatInvMat(const zMat m1, const zMat m2, zMat m){ return zMulMatInvMat( m1, m2, m ); }
inline zMat inv(const zMat m, zMat im){ return zMatInv( m, im ); }
inline zMat mulInvMatMatAndVecDST(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans, zIndex idx, zVec s){ return zMulInvMatMatAndVecDST( m1, m2, v, mat_ans, vec_ans, idx, s ); }
inline zMat mulInvMatMatAndVecNC(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans){ return zMulInvMatMatAndVecNC( m1, m2, v, mat_ans, vec_ans ); }
inline zMat mulInvMatMatAndVec(const zMat m1, const zMat m2, const zVec v, zMat mat_ans, zVec vec_ans){ return zMulInvMatMatAndVec( m1, m2, v, mat_ans, vec_ans ); }
inline zMat invHotelling(const zMat m, zMat im, double tol, int iter){ return zMatInvHotelling( m, im, tol, iter ); }
inline int mpInv(const zMat m, zMat mp){ return zMatMPInv( m, mp ); }
inline int mpInvNull(const zMat m, zMat mp, zMat mn){ return zMatMPInvNull( m, mp, mn ); }
inline zMat mulMPInvMatMat(const zMat m1, const zMat m2, zMat m){ return zMulMPInvMatMat( m1, m2, m ); }
inline int mpInvPenrose(const zMat m, zMat mp){ return zMatMPInvPenrose( m, mp ); }
} } /* namespace zm::matrix */
#endif /* __cplusplus */

#endif /* __ZM_MAT_INV_H__ */

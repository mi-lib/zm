/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_mat_decomp_schur - matrix decomposition: Hessenberg matrix and real Schur decomposition.
 */

#ifndef __ZM_MAT_DECOMP_SCHUR_H__
#define __ZM_MAT_DECOMP_SCHUR_H__

/* NOTE: never include this header file in user programs. */

#include <zm/zm_cmat.h>

__BEGIN_DECLS

/*! \brief transform a matrix to a Hessenberg matrix.
 *
 * zMatToHessenberg() transforms a matrix \a m to an upper Hessenberg matrix using Householder's method:
 *  A. S. Householder, Unitary Triangularization of a Nonsymmetric Matrix, Journal of the ACM,
 *  5(4):339-342, 1958.
 * The result is put into \a h.
 * Particularly, \a h will be a tridiagonal matrix when \a m is symmetric.
 *
 * If \a h is the null pointer, \a m is directly transformed into an upper Hessenberg matrix.
 *
 * When \a p is not the null pointer, the transformation matrix is put into \a p, namely,
 *  \a p \a h \a p^T = \a m
 * Each Householder reflection is skipped only if the column to be reduced is exactly zero, so that
 * the result does not depend on the scale of \a m.
 * \return
 * zMatToHessenberg() returns a pointer \a h, or \a m if \a h is the null pointer. If \a m is not
 * a square matrix, the sizes of matrices mismatch, or it fails to allocate internal working memory,
 * the null pointer is returned.
 */
__ZM_EXPORT zMat zMatToHessenberg(const zMat m, zMat h, zMat p);

/*! \brief real Schur decomposition of a matrix.
 *
 * zMatDecompSchur() decomposes a real square matrix \a m into a quasi-upper triangular matrix \a t and
 * an orthogonal matrix \a u as
 *  \a m = \a u \a t \a u^T,
 * which is called the real Schur decomposition. \a t is block upper triangular, and each diagonal
 * block of \a t is either a 1x1 block of a real eigenvalue of \a m or a 2x2 block of a pair of complex
 * conjugate eigenvalues. The columns of \a u are called the Schur vectors.
 * It is computed by the implicit double-shift QR method, which is the same with zMatEigDQR().
 *
 * \a iter is the maximum number of iterations to find each eigenvalue (or each pair of complex
 * conjugate eigenvalues). When zero is given for \a iter, ZM_MAX_ITER_NUM is adopted instead.
 * \return
 * zMatDecompSchur() returns the false value if \a m is not a square matrix, the sizes of \a t and \a u
 * do not coincide with that of \a m, it fails to allocate internal working memory, or the iteration
 * does not converge within \a iter times for an eigenvalue. Otherwise, it returns the true value.
 * \sa
 * zMatEigDQR
 */
__ZM_EXPORT bool zMatDecompSchur(const zMat m, zMat t, zMat u, int iter);

/*! \brief real Schur form by double-shift QR method (for internal use).
 *
 * _zMatSchurDQR() directly transforms a square matrix \a h to the real Schur form by the double-shift
 * QR method, which is shared by zMatDecompSchur() and zMatEigDQR(). \a h is divided by a power of two,
 * which is stored into \a scale, in advance. The Schur vectors are accumulated into \a z unless it is
 * the null pointer. If \a z is the null pointer, only the diagonal blocks of \a h are computed, and the
 * other components are left incomplete. The eigenvalues divided by \a scale are stored into \a eigval,
 * and the norm of the scaled Hessenberg matrix is stored into \a norm.
 * \return
 * _zMatSchurDQR() returns the false value if it fails to allocate internal working memory, or the
 * iteration does not converge within \a iter times for an eigenvalue. Otherwise, it returns the true
 * value.
 */
__ZM_EXPORT bool _zMatSchurDQR(zMat h, zMat z, zCVec eigval, int iter, double *scale, double *norm);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace mat {
inline zMat toHessenberg(const zMat m, zMat h, zMat p){ return zMatToHessenberg( m, h, p ); }
inline bool decompSchur(const zMat m, zMat t, zMat u, int iter){ return zMatDecompSchur( m, t, u, iter ); }
} } /* namespace zm::mat */
#endif /* __cplusplus */

#endif /* __ZM_MAT_DECOMP_SCHUR_H__ */

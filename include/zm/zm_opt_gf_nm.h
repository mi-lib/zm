/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_nm - optimization tools: Nelder-Mead's downhill simplex method.
 */

#ifndef __ZM_OPT_GF_NM_H__
#define __ZM_OPT_GF_NM_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief solve an optimization problem by Nelder-Mead method.
 *
 * zOptSolveNM() solves an optimization problem by Nelder-Mead method, which is also known as the downhill
 * simplex/polytope method proposed by Nelder and Mead (1965).
 * \a f is a function to be minimized within the range from \a min to \a max. \a util is a utility pointer
 * to be passed to \a f. \a f is never evaluated out of the range. A point where \a f returns NaN is
 * regarded as the worst.
 * The search starts from the center of the range.
 * \a iter is the maximum number of iterations. When it is not positive, ZM_MAX_ITER_NUM is adopted instead.
 * \a tol is the tolerance of the solution as a ratio to the width of the range.
 * The best of all evaluated points and the value at that point are stored in \a ans and \a eval,
 * respectively, even if the iteration does not converge. \a eval can be the null pointer.
 * \return
 * zOptSolveNM() returns the number of iterations if it converges. It returns -1 if
 *  - the iteration does not converge within \a iter times
 *  - the sizes of \a min, \a max and \a ans do not coincide
 *  - it fails to allocate internal working memory
 * \notes
 * The solution might be a local minimum even if the iteration converges.
 */
__ZM_EXPORT int zOptSolveNM(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline int solveNM(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval){ return zOptSolveNM( f, util, min, max, iter, tol, ans, eval ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_GF_NM_H__ */

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_direct - optimization tools: DIRECT method.
 */

#ifndef __ZM_OPT_GF_DIRECT_H__
#define __ZM_OPT_GF_DIRECT_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief solve an optimization problem by DIRECT method.
 *
 * zOptSolveDIRECT() solves an optimization problem by DIviding RECTangle (DIRECT) method by Jones,
 * Perttunen and Stuckman:
 *  D. R. Jones, C. D. Perttunen and B. E. Stuckman, Lipschizian Optimization Without the Lipschitz
 *  Constant, Journal of Optimization Theory and Application, 79(1):157-181, 1993.
 * \a f is a function to be minimized within the range from \a min to \a max. \a util is a utility pointer
 * to be passed to \a f. A point where \a f returns NaN is regarded as the worst.
 * \a iter is the maximum number of iterations. When it is not positive, ZOPT_DIRECT_MAX_ITER_NUM is
 * adopted instead.
 * \a tol is the tolerance of the solution as a ratio to the width of the range. The search is continued
 * for a while even after the solution satisfies it in order to find better solutions.
 * The best of all evaluated points and the value at that point are stored in \a ans and \a eval,
 * respectively, even if the iteration does not converge. \a eval can be the null pointer.
 * \return
 * zOptSolveDIRECT() returns the number of iterations if it converges. It returns -1 if
 *  - the iteration does not converge within \a iter times
 *  - the sizes of \a min, \a max and \a ans do not coincide
 *  - it fails to allocate internal working memory
 * \notes
 * The solution might be a local minimum even if the iteration converges.
 */
__ZM_EXPORT int zOptSolveDIRECT(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval);

#define ZOPT_DIRECT_MAX_ITER_NUM 1000

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline int solveDIRECT(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval){ return zOptSolveDIRECT( f, util, min, max, iter, tol, ans, eval ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_GF_DIRECT_H__ */

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_cmaes - optimization tools: Covariance Matrix Adaptation Evolution Strategy.
 */

#ifndef __ZM_OPT_GF_CMAES_H__
#define __ZM_OPT_GF_CMAES_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

#define ZOPT_CMAES_DEFAULT_SIGMA 0.3

/*! \brief solve an optimization problem by CMA-ES.
 *
 * zOptSolveCMAES() solves an optimization problem by Covariance Matrix Adaptation Evolution Strategy (CMA-ES):
 *  N. Hansen, The CMA Evolution Strategy: A Tutorial, arXiv:1604.00772, 2016.
 * The search starts from the center of the range, and is repeatedly restarted from randomly chosen points with
 * various numbers of sample points based on BIPOP method:
 *  N. Hansen, Benchmarking a BI-Population CMA-ES on the BBOB-2009 Function Testbed, in Proceedings of
 *  Genetic and Evolutionary Computation Conference (Companion), pp. 2389-2396, 2009.
 *
 * \a f is a function to be minimized within the range from \a min to \a max. \a util is a utility pointer
 * to be passed to \a f. \a f is never evaluated out of the range. A point where \a f returns NaN is
 * regarded as the worst.
 * \a iter is the maximum number of generations in total of all restarts. When it is not positive,
 * ZM_MAX_ITER_NUM is adopted instead.
 * \a tol is the tolerance of the solution as a ratio to the width of the range.
 * \a num is the number of points sampled at each generation of the first search. It is increased up to 512
 * times in the restarted searches.
 * \a sigma is the initial standard deviation of sample points as a ratio to the width of the range.
 * The best of all evaluated points and the value at that point are stored in \a ans and \a eval,
 * respectively, even if it does not converge. \a eval can be the null pointer.
 *
 * zOptSolveCMAESDefault() uses the default parameters recommended by Hansen, where \a num is 4 + 3 ln n for
 * the dimension of the problem n, and \a sigma is ZOPT_CMAES_DEFAULT_SIGMA.
 * \return
 * zOptSolveCMAES() and zOptSolveCMAESDefault() return the total number of generations if it converges. They
 * return -1 if
 *  - it does not converge within \a iter generations
 *  - the sizes of \a min, \a max and \a ans do not coincide
 *  - \a num is less than 2, or \a sigma is not positive
 *  - it fails to allocate internal working memory
 * \notes
 * The solution might be a local minimum even if it converges.
 * They do not initialize the random number generator. Call zRandInit() in advance if necessary.
 */
__ZM_EXPORT int zOptSolveCMAES(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double sigma, zVec ans, double *eval);

/*! \brief solve an optimization problem by CMA-ES with default parameters. */
__ZM_EXPORT int zOptSolveCMAESDefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline int solveCMAES(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double sigma, zVec ans, double *eval){ return zOptSolveCMAES( f, util, min, max, iter, tol, num, sigma, ans, eval ); }
inline int solveCMAES(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval){ return zOptSolveCMAESDefault( f, util, min, max, iter, tol, ans, eval ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_GF_CMAES_H__ */

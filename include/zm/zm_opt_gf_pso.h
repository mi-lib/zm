/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_pso - optimization tools: Particle Swarm Optimization method.
 */

#ifndef __ZM_OPT_GF_PSO_H__
#define __ZM_OPT_GF_PSO_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

#define ZOPT_PSO_DEFAULT_NUM      100
#define ZOPT_PSO_DEFAULT_C1         2.05
#define ZOPT_PSO_DEFAULT_C2         2.05
#define ZOPT_PSO_DEFAULT_VEL_RATE   1.0

/*! \brief solve an optimization problem by Particle Swarm Optimization method.
 *
 * zOptSolvePSO() solves an optimization problem by Particle Swarm Optimization (PSO) method proposed by
 * Kennedy and Eberhart:
 *  J. Kennedy and R. Eberhart, Particle swarm optimization, in Proceedings of IEEE International
 *  Conference on Neural Networks, pp. 1942-1948, 1995.
 * The velocities of particles are updated with the constriction coefficient proposed by Clerc and Kennedy:
 *  M. Clerc and J. Kennedy, The particle swarm - explosion, stability, and convergence in a
 *  multidimensional complex space, IEEE Transactions on Evolutionary Computation, Vol. 6, No. 1,
 *  pp. 58-73, 2002.
 * Half of particles are attracted to random points in hyperspheres in the same way with Standard PSO 2011:
 *  M. Zambrano-Bigiarini et al., Standard Particle Swarm Optimisation 2011 at CEC-2013: A baseline for
 *  future PSO improvements, in Proceedings of IEEE Congress on Evolutionary Computation, pp. 2337-2344,
 *  2013.
 *
 * \a f is a function to be minimized within the range from \a min to \a max. \a util is a utility pointer
 * to be passed to \a f. \a f is never evaluated out of the range. A point where \a f returns NaN is
 * regarded as the worst.
 * \a iter is the maximum number of iterations. When it is not positive, ZM_MAX_ITER_NUM is adopted instead.
 * \a tol is the tolerance of the solution as a ratio to the width of the range.
 * \a num is the number of particles. \a f is evaluated \a num times at each iteration.
 * \a c1 and \a c2 are coefficients on the attractions to the best positions of each particle and of the
 * swarm, respectively, which are multiplied by the constriction coefficient.
 * The larger the sum of them is, the faster the particles gather, but the more likely they converge before they
 * reach the solution.
 * \a vel_rate is the maximum displacement of particles at each iteration as a ratio to the width of the range.
 * The best of all evaluated points and the value at that point are stored in \a ans and \a eval,
 * respectively, even if the iteration does not converge. \a eval can be the null pointer.
 *
 * zOptSolvePSODefault() uses the default parameters.
 * \return
 * zOptSolvePSO() and zOptSolvePSODefault() return the number of iterations if it converges. They return -1 if
 *  - the iteration does not converge within \a iter times
 *  - the sizes of \a min, \a max and \a ans do not coincide
 *  - \a num is less than 2
 *  - it fails to allocate internal working memory
 * \notes
 * The solution might be a local minimum even if the iteration converges.
 * They do not initialize the random number generator. Call zRandInit() in advance if necessary.
 */
__ZM_EXPORT int zOptSolvePSO(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double c1, double c2, double vel_rate, zVec ans, double *eval);

/*! \brief solve an optimization problem by Particle Swarm Optimization method with default parameters. */
__ZM_EXPORT int zOptSolvePSODefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases */
namespace zm { namespace opt {
inline int solvePSO(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double c1, double c2, double vel_rate, zVec ans, double *eval){ return zOptSolvePSO( f, util, min, max, iter, tol, num, c1, c2, vel_rate, ans, eval ); }
inline int solvePSO(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval){ return zOptSolvePSODefault( f, util, min, max, iter, tol, ans, eval ); }
} } /* namespace zm::opt */
#endif /* __cplusplus */

#endif /* __ZM_OPT_GF_PSO_H__ */

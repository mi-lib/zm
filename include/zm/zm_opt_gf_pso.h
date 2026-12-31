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
#define ZOPT_PSO_DEFAULT_C1         2.0
#define ZOPT_PSO_DEFAULT_C2         2.0
#define ZOPT_PSO_DEFAULT_VEL_RATE   0.1

/*! \brief solve an optimization problem by Particle Swarm Optimization method.
 *
 * zOptSolvePSO() solves an optimization problem by Particle Swarm Optimization (PSO) method proposed by
 * Kennedy and Eberhart:
 *  J. Kennedy and R. Eberhart, Particle swarm optimization, in Proceedings of IEEE International
 *  Conference on Neural Networks, pp. 1942-1948, 1995.
 *
 * zOptSolvePSODefault() solves an optimization problem by PSO method with default parameters.
 */
__ZM_EXPORT int zOptSolvePSO(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double c1, double c2, double vel_rate, zVec ans, double *eval);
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

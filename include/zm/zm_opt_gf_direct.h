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

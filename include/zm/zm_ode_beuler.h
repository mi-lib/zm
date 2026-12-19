/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_beuler - ordinary differential equation quadrature:
 * backward Euler method.
 */

#ifndef __ZM_ODE_BEULER_H__
#define __ZM_ODE_BEULER_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* backward Euler method - easiest way of implicit solutions. */

/* trapezoidal formula method - A-stable implicit solutions. */

__ZM_EXPORT const zODECom zm_ode_beuler_com; /* "BEuler" */
__ZM_EXPORT const zODECom zm_ode_tr_com; /* "TR" */

__END_DECLS

#endif /* __ZM_ODE_BEULER_H__ */

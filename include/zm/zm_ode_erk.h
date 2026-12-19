/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_erk - ordinary differential equation quadrature:
 * embedded Runge-Kutta method.
 */

#ifndef __ZM_ODE_ERK_H__
#define __ZM_ODE_ERK_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* Some solvers in the class of embedded Runge-Kutta methods, which automatically modify quantized
 * integration time dt in accordance with the error estimated, are provided. */

/* Runge-Kutta-Fehlberg method is forth-dimension-embedded six-step fifth-dimension Runge-Kutta method. */

/* Cash-Karp method is forth-dimension-embedded six-step fifth-dimension Runge-Kutta method. */

/* Dormand-Prince method is forth-dimension-embedded seven-step fifth-dimension Runge-Kutta method. */

__ZM_EXPORT const zODECom zm_ode_rkf45_com; /* "RKF45" */
__ZM_EXPORT const zODECom zm_ode_ck45_com; /* "CK45" */
__ZM_EXPORT const zODECom zm_ode_dp45_com; /* "DP45" */

__END_DECLS

#endif /* __ZM_ODE_ERK_H__ */

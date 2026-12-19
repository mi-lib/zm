/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_gear - ordinary differential equation quadrature:
 * Gear method.
 */

#ifndef __ZM_ODE_GEAR_H__
#define __ZM_ODE_GEAR_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* Gear method is based on the Backward Differentiation Formula(BDF), one of the implicit linear multistep
 * methods. It has a stiffly stable property against stiff systems.
 *
 * Note that the initial series of variables should be set properly. They are set for zeros in default,
 * which might cause stable but largely different numerical behaviors.
 */

__ZM_EXPORT const zODECom zm_ode_gear_com; /* "Gear" */

__END_DECLS

#endif /* __ZM_ODE_GEAR_H__ */

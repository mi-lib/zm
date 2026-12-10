/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt - optimization tools.
 */

#ifndef __ZM_OPT_H__
#define __ZM_OPT_H__

#include <zm/zm_le_gen.h>

#include <zm/zm_opt_line.h>           /* line search */
#include <zm/zm_opt_lp.h>             /* linear programming */
#include <zm/zm_opt_lp_megiddodyer.h> /* linear programming by Megiddo-Dyer algorithm */
#include <zm/zm_opt_lcp.h>            /* linear complementary problem */
#include <zm/zm_opt_qp.h>             /* quadratic programming */

/*! \macro small quantity for finite-difference derivative */
#define ZM_OPT_EPS ( 1.0e-6 )

#include <zm/zm_opt_dm.h>             /* descent method */

#include <zm/zm_opt_direct.h>         /* DIviding RECTangle method */
#include <zm/zm_opt_nm.h>             /* downhill simplex/polytope method */
#include <zm/zm_opt_ga.h>             /* genetic algorithm */
#include <zm/zm_opt_pso.h>            /* Particle Swarm Optimization method */

#endif /* __ZM_OPT_H__ */

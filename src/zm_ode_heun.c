/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_heun - ordinary differential equation quadrature:
 * Heun method.
 */

#include <zm/zm_ode.h>

typedef struct{
  zVec x, k[3];
} _zODE_Heun;

/* destroy an ODE solver. */
static void _zODEDestroyHeun(zODE *ode)
{
  _zODE_Heun *ws;

  if( !( ws = (_zODE_Heun *)ode->_ws ) ) return;
  zVecFreeAtOnce( 4, ws->x, ws->k[0], ws->k[1], ws->k[2] );
  zFree( ode->_ws );
  ode->f = NULL;
}

/* create an ODE solver based on Heun method. */
static zODE *_zODECreateHeun(zODE *ode, int dim, int dummy, zVec (* f)(double,zVec,void*,zVec))
{
  _zODE_Heun *ws;

  if( !( ode->_ws = ws = zAlloc( _zODE_Heun, 1 ) ) ||
      !( ws->x = zVecAlloc( dim ) ) /* incremental vector */ ||
      !( ws->k[0] = zVecAlloc( dim ) ) /* step-1 vector */ ||
      !( ws->k[1] = zVecAlloc( dim ) ) /* step-2 vector */ ||
      !( ws->k[2] = zVecAlloc( dim ) ) /* step-3 vector */ ){
    ZALLOCERROR();
    _zODEDestroyHeun( ode );
    return NULL;
  }
  ode->f = f;
  return ode;
}

/* directly integrate variable by ODE based on classical Runge-Kutta method. */
static zVec _zODEUpdateHeun(zODE *ode, double t, zVec x, double dt, void *util)
{
  _zODE_Heun *ws;

  ws = (_zODE_Heun *)ode->_ws;
  ode->f( t, x, util, ws->k[0] );
  ode->cat( x, dt/3, ws->k[0], ws->x, util );
  ode->f( t+dt/3, ws->x, util, ws->k[1] );
  ode->cat( x, dt*2/3, ws->k[1], ws->x, util );
  ode->f( t+dt*2/3, ws->x, util, ws->k[2] );

  ode->cat( x, 0.25*dt, ws->k[0], x, util );
  ode->cat( x, 0.75*dt, ws->k[2], x, util );
  return x;
}

/* methods of Heun */
const zODECom zm_ode_heun_com = {
  "Heun",
  3,
  _zODECreateHeun,
  _zODEDestroyHeun,
  _zODEUpdateHeun,
  NULL, /* no history */
  NULL /* no history */
};

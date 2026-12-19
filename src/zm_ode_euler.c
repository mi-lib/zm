/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_euler - ordinary differential equation quadrature:
 * Euler method.
 */

#include <zm/zm_ode.h>

/* create an ODE solver based on Euler method. */
static zODE *_zODECreateEuler(zODE *ode, int dim, int dummy, zVec (* f)(double,zVec,void*,zVec))
{
  if( !( ode->_ws = zVecAlloc( dim ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  ode->f = f;
  return ode;
}

/* destroy an ODE solver. */
static void _zODEDestroyEuler(zODE *ode)
{
  zVecFree( (zVec)ode->_ws );
  ode->_ws = NULL;
  ode->f = NULL;
}

/* directly integrate variable by ODE based on Euler method. */
static zVec _zODEUpdateEuler(zODE *ode, double t, zVec x, double dt, void *util)
{
  ode->f( t, x, util, (zVec)ode->_ws );
  return ode->cat( x, dt, (zVec)ode->_ws, x, util );
}

/* methods of Euler */
const zODECom zm_ode_euler_com = {
  "Euler",
  1,
  _zODECreateEuler,
  _zODEDestroyEuler,
  _zODEUpdateEuler,
  NULL, /* no history */
  NULL /* no history */
};

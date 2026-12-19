/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_bk4 - ordinary differential equation quadrature:
 * Butcher-Kuntzmann method (Gauss method and Radau method).
 */

#include <zm/zm_ode.h>

#include <zm/zm_nle.h>

typedef struct{
  zVec v, x, xt, k;
  zVecStruct k1, k2;
  double t1, t2;
  double a11, a12, a21, a22;
  void *util;
  int iter;
  zNLE nle;
} _zODE_BK4;

/* algebraic equation for Butcher-Kuntzmann method. */
static zVec _zODE_BK4_Func(zVec x, zVec y, void *util)
{
  zODE *ode;
  _zODE_BK4 *ws;
  zVecStruct k1, k2, y1, y2;

  ode = (zODE *)util;
  ws = (_zODE_BK4 *)ode->_ws;
  /* divide x and y vectors and assign them to half-size vectors */
  zVecAssignArray( &k1, zVecSizeNC(ws->x), zVecBufNC(x) );
  zVecAssignArray( &k2, zVecSizeNC(ws->x), zVecBufNC(x) + zVecSizeNC(ws->x) );
  zVecAssignArray( &y1, zVecSizeNC(ws->x), zVecBufNC(y) );
  zVecAssignArray( &y2, zVecSizeNC(ws->x), zVecBufNC(y) + zVecSizeNC(ws->x) );
  /* k1 */
  ode->cat( ws->x, ws->a11, &k1, ws->xt, ws->util );
  ode->cat( ws->xt, ws->a12, &k2, ws->xt, ws->util );
  ode->f( ws->t1, ws->xt, ws->util, ws->v );
  ode->sub( &k1, ws->v, &y1, ws->util );
  /* k2 */
  ode->cat( ws->x, ws->a21, &k1, ws->xt, ws->util );
  ode->cat( ws->xt, ws->a22, &k2, ws->xt, ws->util );
  ode->f( ws->t2, ws->xt, ws->util, ws->v );
  ode->sub( &k2, ws->v, &y2, ws->util );
  return y;
}

/* destroy an ODE solver. */
static void _zODEDestroyBK4(zODE *ode)
{
  _zODE_BK4 *ws;

  if( !( ws = (_zODE_BK4 *)ode->_ws ) ) return;
  zNLEDestroy( &ws->nle );
  zVecFreeAtOnce( 4, ws->v, ws->x, ws->xt, ws->k );
  zFree( ode->_ws );
  ode->f = NULL;
}

/* create an ODE solver based on Butcher-Kuntzmann method. */
static zODE *_zODECreateBK4(zODE *ode, int dim, int iter, zVec (* f)(double,zVec,void*,zVec))
{
  _zODE_BK4 *ws;

  if( !( ode->_ws = ws = zAlloc( _zODE_BK4, 1 ) ) ||
      !( ws->v = zVecAlloc( dim ) ) ||
      !( ws->x = zVecAlloc( dim ) ) ||
      !( ws->xt = zVecAlloc( dim ) ) ||
      !( ws->k = zVecAlloc( dim*2 ) ) ||
      !zNLECreate( &ws->nle, dim*2, dim*2, _zODE_BK4_Func, NULL ) ){
    ZALLOCERROR();
    _zODEDestroyBK4( ode );
    return NULL;
  }
  zVecAssignArray( &ws->k1, dim, zVecBufNC(ws->k) );
  zVecAssignArray( &ws->k2, dim, zVecBufNC(ws->k) + dim );
  ws->iter = iter;
  ode->f = f;
  zNLEAssignNR( &ws->nle );
  return ode;
}

/* solve the nonlinear equation of Butcher-Kuntzmann method from the initial guess k1 = k2 = 0, where the
 * error of the state, which is dt times that of k, is to be relatively small to the scale of the state
 * and its change in a time step. the initial guess f(t,x) of k can lead the iteration to a wrong solution
 * for a stiff equation. */
static bool _zODESolveBK4(zODE *ode, double t, zVec x, double dt, void *util)
{
  _zODE_BK4 *ws;
  double s;

  ws = (_zODE_BK4 *)ode->_ws;
  ws->util = util;
  zVecCopyNC( x, ws->x );
  s = _zODEImplicitScale( ode, t, x, dt, &ws->k1, ws->xt, util );
  zVecZero( ws->k );
  return zIsFinite( s ) && zNLESolve( &ws->nle, ws->k, ode, zTOL, zTOL*s/fabs(dt), ws->iter, NULL ) >= 0;
}

/* directly integrate variable by ODE based on Gauss method. */
static zVec _zODEUpdateGauss(zODE *ode, double t, zVec x, double dt, void *util)
{
  _zODE_BK4 *ws;
  const double bk4_c = sqrt(3)/6;

  ws = (_zODE_BK4 *)ode->_ws;
  /* Butcher's array */
  ws->t1 = t + (0.5+bk4_c)*dt;
  ws->t2 = t + (0.5-bk4_c)*dt;
  ws->a11 = ws->a22 = 0.25 *dt;
  ws->a12 = (0.25+bk4_c)*dt;
  ws->a21 = (0.25-bk4_c)*dt;
  if( !_zODESolveBK4( ode, t, x, dt, util ) ) return NULL;
  dt *= 0.5;
  ode->cat( x, dt, &ws->k1, x, util );
  ode->cat( x, dt, &ws->k2, x, util );
  return x;
}

/* directly integrate variable by ODE based on Radau method. */
static zVec _zODEUpdateRadau(zODE *ode, double t, zVec x, double dt, void *util)
{
  _zODE_BK4 *ws;

  ws = (_zODE_BK4 *)ode->_ws;
  /* Butcher's array */
  ws->t1 = t + dt/3.0;
  ws->t2 = t + dt;
  ws->a11 = -5.0 * ( ws->a12 = -1.0/12 *dt );
  ws->a21 =  3.0 * ( ws->a22 =  0.25   *dt );
  if( !_zODESolveBK4( ode, t, x, dt, util ) ) return NULL;
  ode->cat( x, ws->a21, &ws->k1, x, util );
  ode->cat( x, ws->a22, &ws->k2, x, util );
  return x;
}

/* methods of Gauss */
const zODECom zm_ode_gauss_com = {
  "Gauss",
  4,
  _zODECreateBK4,
  _zODEDestroyBK4,
  _zODEUpdateGauss,
  NULL, /* no history */
  NULL /* no history */
};

/* methods of Radau */
const zODECom zm_ode_radau_com = {
  "Radau",
  3,
  _zODECreateBK4,
  _zODEDestroyBK4,
  _zODEUpdateRadau,
  NULL, /* no history */
  NULL /* no history */
};

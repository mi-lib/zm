/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_erk - ordinary differential equation quadrature:
 * embedded Runge-Kutta method.
 */

#include <zm/zm_ode.h>

typedef struct{
  int stepsize;
  zVec _xc, _xf; /* course and fine estimations */
  zVec *k;
} _zODE_ERK;

/* Butcher's tableau of embedded Runge-Kutta method */
typedef struct{
  double *a, *bc, *bf, *c;
} _zODE_ERKTableau;

/* order of accuracy of the error estimation of the embedded Runge-Kutta methods (4:4-5) */
#define ZM_ODE_ERK_ERR_ORDER 4

/* destroy an ODE solver. */
static void _zODEDestroyERK(zODE *ode)
{
  int i;
  _zODE_ERK *ws;

  if( !( ws = (_zODE_ERK *)ode->_ws ) ) return;
  zVecFreeAtOnce( 2, ws->_xc, ws->_xf );
  if( ws->k )
    for( i=0; i<ws->stepsize; i++ )
      zVecFree( ws->k[i] );
  zFree( ws->k );
  zFree( ode->_ws );
  ode->f = NULL;
}

/* create an ODE solver based on embedded Runge-Kutta method. */
static zODE* _zODECreateERK(zODE *ode, int dim, int stepsize, zVec (* f)(double,zVec,void*,zVec))
{
  int i;
  _zODE_ERK *ws;
  bool check = true;

  if( !( ode->_ws = ws = zAlloc( _zODE_ERK, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  ws->stepsize = stepsize;
  if( !( ws->_xc = zVecAlloc( dim ) ) ||
      !( ws->_xf = zVecAlloc( dim ) ) ||
      !( ws->k = zAlloc( zVec, stepsize ) ) ) check = false;
  else
    for( i=0; i<stepsize; i++ )
      if( !( ws->k[i] = zVecAlloc( dim ) ) ) check = false;
  if( !check ){
    ZALLOCERROR();
    _zODEDestroyERK( ode );
    return NULL;
  }
  ode->f = f;
  ode->_h = 0;
  return ode;
}

/* try a time step of embedded Runge-Kutta method, namely, compute the coarse and fine estimations of the
 * state vector, and return the ratio of the estimated error to the tolerance. */
static double _zODETrialERK(zODE *ode, double t, zVec x, double dt, void *util, void *tableau)
{
  int i, j, l;
  _zODE_ERK *ws;
  _zODE_ERKTableau *tb;

  ws = (_zODE_ERK *)ode->_ws;
  tb = (_zODE_ERKTableau *)tableau;
  ode->f( t, x, util, ws->k[0] );
  for( l=0, i=1; i<ws->stepsize; i++ ){
    zVecCopyNC( x, ws->_xc );
    for( j=0; j<i; j++ )
      ode->cat( ws->_xc, tb->a[l++]*dt, ws->k[j], ws->_xc, util );
    ode->f( t+tb->c[i-1]*dt, ws->_xc, util, ws->k[i] );
  }
  zVecCopyNC( x, ws->_xc );
  zVecCopyNC( x, ws->_xf );
  for( i=0; i<ws->stepsize; i++ ){
    ode->cat( ws->_xc, tb->bc[i]*dt, ws->k[i], ws->_xc, util );
    ode->cat( ws->_xf, tb->bf[i]*dt, ws->k[i], ws->_xf, util );
  }
  return _zODEStepErr( x, ws->_xc, ws->_xf, 1.0 );
}

/* accept the fine estimation of the last trial. */
static void _zODEAcceptERK(zODE *ode, zVec x, void *util, void *tableau)
{
  zVecCopyNC( ((_zODE_ERK *)ode->_ws)->_xf, x );
}

/* directly integrate variable by ODE based on embedded Runge-Kutta method. */
static zVec _zODEUpdateERK(zODE *ode, double t, zVec x, double dt, double a[], double bc[], double bf[], double c[], void *util)
{
  _zODE_ERKTableau tableau;

  tableau.a = a;
  tableau.bc = bc;
  tableau.bf = bf;
  tableau.c = c;
  return _zODEUpdateAdaptive( ode, t, x, dt, ZM_ODE_ERK_ERR_ORDER, _zODETrialERK, _zODEAcceptERK, util, &tableau );
}

/* Runge-Kutta-Fehlberg method */

static zODE *_zODECreateRKF45(zODE *ode, int dim, int dummy, zVec (* f)(double,zVec,void*,zVec))
{
  return _zODECreateERK( ode, dim, 6, f );
}

static void _zODEDestroyRKF45(zODE *ode)
{
  _zODEDestroyERK( ode );
}

static zVec _zODEUpdateRKF45(zODE *ode, double t, zVec x, double dt, void *util)
{
  static double a[] = {
    1.0/4,
    3.0/32, 9.0/32,
    1932.0/2197, -7200.0/2197, 7296.0/2197,
    439.0/216, -8.0, 3680.0/513, -845.0/4104,
    -8.0/27, 2.0, -3544.0/2565, 1859.0/4104, -11.0/40,
  };
  static double b4[] = { 25.0/216, 0, 1408.0/2565, 2197.0/4104, -1.0/5, 0 };
  static double b5[] = { 16.0/135, 0, 6656.0/12825, 28561.0/56430, -9.0/50, 2.0/55 };
  static double c[] = { 1.0/4, 3.0/8, 12.0/13, 1.0, 1.0/2 };

  return _zODEUpdateERK( ode, t, x, dt, a, b4, b5, c, util );
}

/* Cash-Karp method */

static zODE *_zODECreateCK45(zODE *ode, int dim, int dummy, zVec (* f)(double,zVec,void*,zVec))
{
  return _zODECreateERK( ode, dim, 6, f );
}

static void _zODEDestroyCK45(zODE *ode)
{
  _zODEDestroyERK( ode );
}

static zVec _zODEUpdateCK45(zODE *ode, double t, zVec x, double dt, void *util)
{
  static double a[] = {
    1.0/5,
    3.0/40, 9.0/40,
    3.0/10,-9.0/10, 6.0/5,
  -11.0/54, 5.0/2, -70.0/27, 35.0/27,
 1631.0/55296, 175.0/512, 575.0/13824, 44275.0/110592, 253.0/4096,
  };
  static double b4[] = { 2825.0/27648, 0.0, 18575.0/48384, 13525.0/55296, 277.0/14336, 1.0/4 };
  static double b5[] = { 37.0/378, 0.0, 250.0/621, 125.0/594, 0.0, 512.0/1771 };
  static double c[] = { 1.0/5, 3.0/10, 3.0/5, 1.0, 7.0/8.0 };

  return _zODEUpdateERK( ode, t, x, dt, a, b4, b5, c, util );
}

/* Dormand-Prince method */

static zODE *_zODECreateDP45(zODE *ode, int dim, int dummy, zVec (* f)(double,zVec,void*,zVec))
{
  return _zODECreateERK( ode, dim, 7, f );
}

static void _zODEDestroyDP45(zODE *ode)
{
  _zODEDestroyERK( ode );
}

static zVec _zODEUpdateDP45(zODE *ode, double t, zVec x, double dt, void *util)
{
  static double a[] = {
    1.0/5,
    3.0/40, 9.0/40,
   44.0/45, -56.0/15, 32.0/9,
19372.0/6561,-25360.0/2187, 64448.0/6561, -212.0/729,
 9017.0/3168, -355.0/33, 46732.0/5247, 49.0/176, -5103.0/18656,
   35.0/384, 0.0, 500.0/1113, 125.0/192, -2187.0/6784, 11.0/84,
  };
  static double b4[] = {
    5179.0/57600, 0.0, 7571.0/16695, 393.0/640,-92097.0/339200, 187.0/2100, 1.0/40 };
  static double b5[] = {
    35.0/384, 0.0, 500.0/1113, 125.0/192, -2187.0/6784, 11.0/84, 0 };
  static double c[] = { 1.0/5, 3.0/10, 4.0/5, 8.0/9, 1.0, 1.0 };

  return _zODEUpdateERK( ode, t, x, dt, a, b4, b5, c, util );
}

/* methods of RKF45 */
const zODECom zm_ode_rkf45_com = {
  "RKF45",
  5,
  _zODECreateRKF45,
  _zODEDestroyRKF45,
  _zODEUpdateRKF45,
  NULL, /* no history */
  NULL /* no history */
};

/* methods of CK45 */
const zODECom zm_ode_ck45_com = {
  "CK45",
  5,
  _zODECreateCK45,
  _zODEDestroyCK45,
  _zODEUpdateCK45,
  NULL, /* no history */
  NULL /* no history */
};

/* methods of DP45 */
const zODECom zm_ode_dp45_com = {
  "DP45",
  5,
  _zODECreateDP45,
  _zODEDestroyDP45,
  _zODEUpdateDP45,
  NULL, /* no history */
  NULL /* no history */
};

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode_adams - ordinary differential equation quadrature:
 * Adams's linear multistep method.
 */

#include <zm/zm_ode.h>

#define ZM_ODE_ADAMS_STEP_MAX 12

/* Adams's Linear Multistep method */
typedef struct{
  int step; /* multistep number */
  zVec dx; /* incremental vector */
  zVec wb, wm; /* weight vector */
  zVec x1, x2; /* working memory for PC method */
  zVecRing hist; /* history of differential values */
} _zODE_Adams;

/* destroy an ODE solver. */
static void _zODEDestroyAdams(zODE *ode)
{
  _zODE_Adams *ws;

  if( !( ws = (_zODE_Adams *)ode->_ws ) ) return;
  ws->step = 0;
  zVecFreeAtOnce( 5, ws->dx, ws->wb, ws->wm, ws->x1, ws->x2 );
  zVecRingFree( &ws->hist );
  zFree( ode->_ws );
  ode->f = NULL;
}

/* allocate working space for zODE_Adams. */
static zODE *_zODEAllocAdams(zODE *ode, int dim, int step, zVec (* f)(double,zVec,void*,zVec))
{
  _zODE_Adams *ws;

  /* the maximum step number 12 follows the variable-order Adams codes such as LSODE (A. C. Hindmarsh,
   * ODEPACK, A Systematized Collection of ODE Solvers, 1983) and STEP (L. F. Shampine and M. K. Gordon,
   * Computer Solution of Ordinary Differential Equations, 1975). */
  if( step < 1 ){
    ZRUNWARN( ZM_WARN_ODE_ADAMS1, step );
    step = 1;
  } else if( step > ZM_ODE_ADAMS_STEP_MAX ){
    ZRUNWARN( ZM_WARN_ODE_ADAMS2, step );
    step = ZM_ODE_ADAMS_STEP_MAX;
  }
  if( !( ode->_ws = ws = zAlloc( _zODE_Adams, 1 ) ) ||
      !( ws->dx = zVecAlloc( dim ) ) ||
      !( ws->wb = zVecAlloc( step ) ) ||
      !( ws->wm = zVecAlloc( step ) ) ||
      !( ws->x1 = zVecAlloc( dim ) ) ||
      !( ws->x2 = zVecAlloc( dim ) ) ||
      !zVecRingAlloc( &ws->hist, dim, step ) ){
    ZALLOCERROR();
    _zODEDestroyAdams( ode );
    return NULL;
  }
  ws->step = step;
  ode->f = f;
  return ode;
}

/* set weighting coefficients for linear multistep method. */
static void _zODESetWeightAdams(zVec w, int step, double g0)
{
  int i, j;
  zVec g;

  if( !( g = zVecAlloc( step ) ) ){
    ZALLOCERROR();
    return;
  }
  for( zVecSetElemNC( g, 0, 1 ), i=1; i<step; i++ ){
    zVecSetElemNC( g, i, g0 );
    for( j=1; j<=i; j++ )
      zVecElemNC(g,i) -= zVecElemNC(g,i-j) / (j+1);
  }
  for( i=0; i<step; i++ ){
    for( j=i; j<step; j++ )
      zVecElemNC(w,i) += zCombination(j,i) * zVecElemNC(g,j);
    if( zIsOdd(i) ) zVecElemNC(w,i) = -zVecElemNC(w,i);
  }
  zVecFree( g );
}

/* inner computation of Adams's method. */
static zVec _zODEUpdateAdamsInner(zODE *ode, double t, zVec x, zVec xorg, zVec xnew, zVec w, double dt, void *util)
{
  _zODE_Adams *ws;

  ws = (_zODE_Adams *)ode->_ws;
  ode->f( t, xorg, util, *zRingHead(&ws->hist) );
  zVecRingLinearSum( ws->dx, w, &ws->hist );
  return ode->cat( x, dt, ws->dx, xnew, util );
}

/* Create an ODE solver based on Predictor-Corrector method with Adams=Bashforth / Adams=Moulton's formulae. */
static zODE *_zODECreateAdams(zODE *ode, int dim, int step, zVec (* f)(double,zVec,void*,zVec))
{
  _zODE_Adams *ws;

  if( !( ode = _zODEAllocAdams( ode, dim, step, f ) ) ) return NULL;
  ws = (_zODE_Adams *)ode->_ws;
  _zODESetWeightAdams( ws->wb, ws->step, 1 );   /* AB formula */
  _zODESetWeightAdams( ws->wm, ws->step, 0 ); /* AM formula */
  ode->order = ws->step;
  return ode;
}

/* directly integrate variable by ODE based on Predictor-Corrector method. */
static zVec _zODEUpdateAdams(zODE *ode, double t, zVec x, double dt, void *util)
{
  _zODE_Adams *ws;
  double t2;
  zVec xnew, xold;
  int i, iter = 0;

  ws = (_zODE_Adams *)ode->_ws;
  t2 = t + dt;
  xold = ws->x1;
  xnew = ws->x2;
  /* predictor */
  zRingDecHead( &ws->hist ); /* increment ring */
  _zODEUpdateAdamsInner( ode, t,  x, x, xold, ws->wb, dt, util );
  /* corrector by successive substitution method */
  zRingDecHead( &ws->hist ); /* increment ring */
  ZM_ITER_INIT( iter );
  for( i=0; i<iter; i++ ){
    _zODEUpdateAdamsInner( ode, t2, x, xold, xnew, ws->wm, dt, util );
    if( zIsTiny( zVecDist( xold, xnew ) ) ) goto UPDATE;
    zSwap( zVec, xold, xnew );
  }
  ZM_ITER_WARN( iter );
 UPDATE:
  zRingIncHead( &ws->hist ); /* reset ring */
  zVecCopy( xnew, x );
  return x;
}

/* initialize the history of differential vectors as if the state had stayed at x. */
static void _zODEInitHistoryAdams(zODE *ode, double t, zVec x, void *util)
{
  _zODE_Adams *ws;

  ws = (_zODE_Adams *)ode->_ws;
  ode->f( t, x, util, ws->dx );
  zVecRingFill( &ws->hist, ws->dx );
}

/* put the differential vector at a state into the history, where _zODEUpdateAdams() refers to the
 * previous differential vectors from the head of the ring. */
static void _zODEPushHistoryAdams(zODE *ode, double t, zVec x, void *util)
{
  _zODE_Adams *ws;

  ws = (_zODE_Adams *)ode->_ws;
  zRingDecHead( &ws->hist );
  ode->f( t, x, util, *zRingHead(&ws->hist) );
}

/* create the history of differential vectors by an explicit one-step method of order not lower than k-1.
 * a more accurate method than necessary is chosen, since the cost for k-1 steps is negligible. */
static zVec _zODECreateHistoryAdams(zODE *ode, double *t, zVec x, double dt, void *util)
{
  zODE starter;

  zODEInit( &starter );
  if( ode->order <= 5 )
    zODEAssignCom( &starter, &zm_ode_rk4_com );
  else
    zODEAssignCom( &starter, &zm_ode_dp45_com );
  zODEAssignFunc( &starter, ode->cat, ode->sub );
  return _zODECreateHistory( ode, &starter, _zODEPushHistoryAdams, t, x, dt, util );
}

/* methods of Adams */
const zODECom zm_ode_adams_com = {
  "Adams",
  0, /* set by the create function as the step number */
  _zODECreateAdams,
  _zODEDestroyAdams,
  _zODEUpdateAdams,
  _zODEInitHistoryAdams,
  _zODECreateHistoryAdams
};

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode - ordinary differential equation quadrature.
 */

#include <zm/zm_ode.h>

/* concatenate deviation in finite time step to the current variable vector. */
zVec _zODECatDefault(zVec x, double dt, zVec dx, zVec xn, void *dummy)
{
  return zVecCatNC( x, dt, dx, xn );
}

/* subtract a variable vector from another. */
zVec _zODESubDefault(zVec x1, zVec x2, zVec dx, void *dummy)
{
  return zVecSubNC( x1, x2, dx );
}

/* find the methods of an ODE solver identified by a string. */
const zODECom *_zODEComFind(const char *str)
{
  ZM_ODE_COM_ARRAY;
  int k;

  for( k=0; _zm_ode_com[k]; k++ )
    if( strcmp( _zm_ode_com[k]->typestr, str ) == 0 ) return _zm_ode_com[k];
  return NULL;
}

/* assign methods to an ODE solver. */
zODE *zODEAssignCom(zODE *ode, const zODECom *com)
{
  ode->com = com;
  ode->order = com->order;
  zODEAssignFunc( ode, NULL, NULL );
  return ode;
}

/* assign methods to an ODE solver by referring a string. */
zODE *zODEQueryAssign(zODE *ode, const char *str)
{
  const zODECom *com;

  if( !( com = _zODEComFind( str ) ) ){
    ZRUNERROR( ZM_ERR_ODE_UNKNOWN_METHOD, str );
    ode->com = NULL;
    return NULL;
  }
  return zODEAssignCom( ode, com );
}

/* destroy an ODE solver. */
void zODEDestroy(zODE *ode)
{
  if( ode->com && ode->com->destroy ) ode->com->destroy( ode );
}

/* assign concatenation and subtraction functions to an ODE solver. */
void zODEAssignFunc(zODE *ode, zVec (* catf)(zVec,double,zVec,zVec,void*), zVec (* subf)(zVec,zVec,zVec,void*))
{
  ode->cat = catf ? catf : _zODECatDefault;
  ode->sub = subf ? subf : _zODESubDefault;
}

/* ratio of the estimated error between two estimations of the state vector to the tolerance. */
double _zODEStepErr(const zVec x0, const zVec x1, const zVec x2, double r)
{
  int i;
  double e, err = 0;

  for( i=0; i<zVecSizeNC(x0); i++ ){
    e = r * fabs( zVecElemNC(x1,i) - zVecElemNC(x2,i) ) / ( ZM_ODE_TOL * ( 1 + zMax( fabs( zVecElemNC(x0,i) ), fabs( zVecElemNC(x2,i) ) ) ) );
    if( !( e <= err ) ) err = e; /* NaN is propagated */
  }
  return err;
}

/* ratio of the next time step to the current one predicted from the ratio of the estimated error to the
 * tolerance err, where order is the order of accuracy of the error estimation. */
static double _zODEStepRatio(double err, int order, double ratio_max)
{
  if( err == 0 ) return ratio_max;
  if( !zIsFinite( err ) ) return ZM_ODE_STEP_RATIO_MIN;
  return zLimit( ZM_ODE_STEP_SAFETY * pow( err, -1.0/(order+1) ), ZM_ODE_STEP_RATIO_MIN, ratio_max );
}

/* update the state vector with an adaptive step size control. the interval dt is divided into time
 * steps, each of which is predicted from the last step. */
zVec _zODEUpdateAdaptive(zODE *ode, double t, zVec x, double dt, int order, double (* trial)(zODE*,double,zVec,double,void*,void*), void (* accept)(zODE*,zVec,void*,void*), void *util, void *data)
{
  double rest, h, hs, sgn, err;
  bool is_last, is_rejected = false;

  sgn = dt > 0 ? 1 : -1;
  /* ode->_h is read only here, since trial might update it in a nested adaptive step size control. */
  h = ode->_h > 0 ? ode->_h : fabs( dt );
  for( rest=fabs(dt); rest>0; ){
    /* the last step is shortened to reach the end of the interval exactly */
    hs = ( is_last = ( h >= rest * ( 1 - zTOL ) ) ) ? rest : h;
    err = trial( ode, t, x, sgn*hs, util, data );
    if( !zIsFinite( err ) && hs <= ZM_ODE_DT_TOL ){
      /* the trial fails even with the minimum time step, e.g., the state becomes not a number or the
       * nonlinear equation of an implicit method cannot be solved, so that the rest of the interval is
       * abandoned at the last accepted state, and the step is predicted from scratch in the next update. */
      ode->_h = 0;
      return NULL;
    }
    if( err <= 1 || hs <= ZM_ODE_DT_TOL ){ /* accept (the step is not shortened any more if it is small enough) */
      accept( ode, x, util, data );
      t += sgn*hs;
      rest = is_last ? 0 : rest - hs;
      hs *= _zODEStepRatio( err, order, is_rejected ? 1 : ZM_ODE_STEP_RATIO_MAX );
      /* the shortened last step does not shorten the prediction */
      h = is_last ? zMax( h, hs ) : hs;
      is_rejected = false;
    } else{ /* reject */
      h = hs * _zODEStepRatio( err, order, 1 );
      is_rejected = true;
    }
    /* the step is not shorter than ZM_ODE_DT_TOL, so that the interval is completed in finite steps. */
    h = zMax( h, ZM_ODE_DT_TOL );
  }
  ode->_h = h;
  return x;
}

/* create the history of a multistep method by a starter one-step method. */
zVec _zODECreateHistory(zODE *ode, zODE *starter, void (* push)(zODE*,double,zVec,void*), double *t, zVec x, double dt, void *util)
{
  int i;

  if( !zODECreate( starter, zVecSizeNC(x), 0, ode->f ) ) return NULL;
  for( i=1; i<ode->order; i++, *t+=dt ){
    push( ode, *t, x, util );
    if( !zODEUpdate( starter, *t, x, dt, util ) ){
      x = NULL;
      break;
    }
  }
  zODEDestroy( starter );
  return x;
}

/* create the history of a multistep method by a starter one-step method with deferred correction. */
zVec _zODECreateHistoryDC(zODE *ode, zODE *starter, void (* push)(zODE*,double,zVec,void*), double *t, zVec x, double dt, void *util)
{
  int i;

  if( !zODECreateDC( starter, zVecSizeNC(x), 0, ode->f ) ) return NULL;
  for( i=1; i<ode->order; i++, *t+=dt ){
    push( ode, *t, x, util );
    if( !zODEUpdateDC( starter, *t, x, dt, util ) ){
      x = NULL;
      break;
    }
  }
  zODEDestroyDC( starter );
  return x;
}

/* scale of the state and its change in a time step for the nonlinear equation of an implicit method. */
double _zODEImplicitScale(zODE *ode, double t, zVec x, double dt, zVec v, zVec w, void *util)
{
  ode->f( t, x, util, v );
  ode->f( t+dt, x, util, w );
  return zVecElemAbsMax( x, NULL ) + fabs( dt ) * zMax( zVecElemAbsMax( v, NULL ), zVecElemAbsMax( w, NULL ) );
}

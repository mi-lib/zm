/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_ode2 - ordinary differential equation quadrature:
 * second-order differential equation solver.
 */

#include <zm/zm_ode.h>

void zODE2AssignFunc(zODE2 *ode, zVec (* catf1)(zVec,double,zVec,zVec,void*), zVec (* catf2)(zVec,double,zVec,zVec,void*), zVec (* subf1)(zVec,zVec,zVec,void*), zVec (* subf2)(zVec,zVec,zVec,void*))
{
  ode->cat_dis = catf1 ? catf1 : _zODECatDefault;
  ode->cat_vel = catf2 ? catf2 : _zODECatDefault;
  ode->sub_dis = subf1 ? subf1 : _zODESubDefault;
  ode->sub_vel = subf2 ? subf2 : _zODESubDefault;
}

/* assign methods to a second-order ODE solver by referring a string. */
zODE2 *zODE2QueryAssign(zODE2 *ode, const char *str)
{
  ZM_ODE2_COM_ARRAY;
  const zODECom *com;
  int k;

  zODE2AssignFunc( ode, NULL, NULL, NULL, NULL );
  for( k=0; _zm_ode2_com[k]; k++ )
    if( strcmp( _zm_ode2_com[k]->typestr, str ) == 0 ) return ( ode->com = _zm_ode2_com[k] ) ? ode : NULL;
  if( !( com = _zODEComFind( str ) ) ){
    ZRUNERROR( ZM_ERR_ODE_UNKNOWN_METHOD, str );
    ode->com = NULL;
    return NULL;
  }
  zODEAssignCom( &ode->_ode, com );
  zODEAssignFunc( &ode->_ode, _zODE2Cat, _zODE2Sub );
  ode->com = &zm_ode2_regular_com;
  return ode;
}

/* destroy a second-order ODE solver. */
void zODE2Destroy(zODE2 *ode)
{
  if( ode->com && ode->com->destroy ) ode->com->destroy( ode );
}

/* *** regular update - a simple extension of first-order ODE *** */

/* simply transform second-order ODE to first-order ODE. */
static zVec _zODE2RegularFunc(double t, zVec y, void *ode, zVec dy)
{
  zVecStruct x, v, a;
  int size;

  size = zVecSizeNC(y) / 2;
  zVecAssignArray( &x, size, zVecBufNC(y) );
  zVecAssignArray( &v, size, zVecBufNC(y)  + size );
  zVecAssignArray( &a, size, zVecBufNC(dy) + size );
  zRawVecCopy( zVecBufNC(&v), zVecBufNC(dy), size );
  ((zODE2 *)ode)->f( t, &x, &v, ((zODE2 *)ode)->util, &a );
  return dy;
}

/* destroy */
static void _zODE2DestroyRegular(zODE2 *ode)
{
  ode->f = NULL;
  ode->util = NULL;
  zVecFree( ode->_x );
  ode->_x = NULL;
  zODEDestroy( &ode->_ode );
}

/* create */
static zODE2 *_zODE2CreateRegular(zODE2 *ode, int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec))
{
  ode->f = f;
  if( !zODECreate( &ode->_ode, dim*2, num, _zODE2RegularFunc ) )
    return NULL;
  if( !( ode->_x = zVecAlloc(dim*2) ) ){
    ZALLOCERROR();
    _zODE2DestroyRegular( ode );
    return NULL;
  }
  return ode;
}

/* concatenate state variable vector */
zVec _zODE2Cat(zVec y, double dt, zVec dy, zVec yn, void *ode)
{
  zVecStruct x, xn, v, vn, vf, af;
  int size;

  size = zVecSizeNC(y) / 2;
  zVecAssignArray( &x,  size, zVecBufNC(y) );
  zVecAssignArray( &v,  size, zVecBufNC(y)  + size );
  zVecAssignArray( &xn, size, zVecBufNC(yn) );
  zVecAssignArray( &vn, size, zVecBufNC(yn) + size );
  zVecAssignArray( &vf, size, zVecBufNC(dy) );
  zVecAssignArray( &af, size, zVecBufNC(dy) + size );
  ((zODE2 *)ode)->cat_dis( &x, dt, &vf, &xn, ((zODE2 *)ode)->util );
  ((zODE2 *)ode)->cat_vel( &v, dt, &af, &vn, ((zODE2 *)ode)->util );
  return yn;
}

/* subtract a state variable vector from another */
zVec _zODE2Sub(zVec y1, zVec y2, zVec dy, void *ode)
{
  zVecStruct x1, x2, dx, v1, v2, dv;
  int size;

  size = zVecSizeNC(y1) / 2;
  zVecAssignArray( &x1, size, zVecBufNC(y1) );
  zVecAssignArray( &v1, size, zVecBufNC(y1)  + size );
  zVecAssignArray( &x2, size, zVecBufNC(y2) );
  zVecAssignArray( &v2, size, zVecBufNC(y2) + size );
  zVecAssignArray( &dx, size, zVecBufNC(dy) );
  zVecAssignArray( &dv, size, zVecBufNC(dy) + size );
  ((zODE2 *)ode)->sub_dis( &x1, &x2, &dx, ((zODE2 *)ode)->util );
  ((zODE2 *)ode)->sub_vel( &v1, &v2, &dv, ((zODE2 *)ode)->util );
  return dy;
}

/* pack displacement and velocity into the state variable vector of the first-order ODE. */
static void _zODE2RegularPack(zODE2 *ode, zVec x, zVec v, void *util)
{
  zRawVecCopy( zVecBufNC(x), zVecBufNC(ode->_x), zVecSizeNC(x) );
  zRawVecCopy( zVecBufNC(v), zVecBufNC(ode->_x)+zVecSizeNC(v), zVecSizeNC(v) );
  ode->util = util;
}

/* unpack displacement and velocity from the state variable vector of the first-order ODE. */
static void _zODE2RegularUnpack(zODE2 *ode, zVec x, zVec v)
{
  zRawVecCopy( zVecBufNC(ode->_x), zVecBufNC(x), zVecSizeNC(x) );
  zRawVecCopy( zVecBufNC(ode->_x)+zVecSizeNC(v), zVecBufNC(v), zVecSizeNC(v) );
}

/* update state destructively. */
static zVec _zODE2UpdateRegular(zODE2 *ode, double t, zVec x, zVec v, double dt, void *util)
{
  _zODE2RegularPack( ode, x, v, util );
  if( !zODEUpdate( &ode->_ode, t, ode->_x, dt, ode ) ) return NULL; /* x and v are not updated */
  _zODE2RegularUnpack( ode, x, v );
  return x;
}

/* initialize the history of a multistep method. */
static void _zODE2InitHistoryRegular(zODE2 *ode, double t, zVec x, zVec v, void *util)
{
  _zODE2RegularPack( ode, x, v, util );
  zODEInitHistory( &ode->_ode, t, ode->_x, ode );
}

/* create the history of a multistep method. */
static zVec _zODE2CreateHistoryRegular(zODE2 *ode, double *t, zVec x, zVec v, double dt, void *util)
{
  _zODE2RegularPack( ode, x, v, util );
  if( !zODECreateHistory( &ode->_ode, t, ode->_x, dt, ode ) ) return NULL;
  _zODE2RegularUnpack( ode, x, v );
  return x;
}

/* *** simplest symplectic method *** */

/* create */
static zODE2 *_zODE2CreateSymplectic(zODE2 *ode, int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec))
{
  ode->f = f;
  if( !( ode->_a = zVecAlloc(dim) ) ){
    ZALLOCERROR();
    return NULL;
  }
  return ode;
}

/* destroy */
static void _zODE2DestroySymplectic(zODE2 *ode)
{
  ode->f = NULL;
  zVecFree( ode->_a );
  ode->_a = NULL;
}

/* update state destructively. */
static zVec _zODE2UpdateSymplectic(zODE2 *ode, double t, zVec x, zVec v, double dt, void *util)
{
  ode->f( t, x, v, util, ode->_a );
  ode->cat_vel( v, dt, ode->_a, v, util );
  ode->cat_dis( x, dt, v, x, util );
  return x;
}

/* *** leapfrog method *** */

/* destroy */
static void _zODE2DestroyLeapfrog(zODE2 *ode)
{
  ode->f = NULL;
  zVecFreeAtOnce( 3, ode->_x, ode->_v, ode->_a );
  ode->_x = ode->_v = ode->_a = NULL;
}

/* create */
static zODE2 *_zODE2CreateLeapfrog(zODE2 *ode, int dim, int num, zVec (* f)(double,zVec,zVec,void*,zVec))
{
  ode->f = f;
  ode->_x = zVecAlloc(dim);
  ode->_v = zVecAlloc(dim);
  ode->_a = zVecAlloc(dim);
  if( !ode->_x || !ode->_v || !ode->_a ){
    ZALLOCERROR();
    _zODE2DestroyLeapfrog( ode );
    return NULL;
  }
  return ode;
}

/* update state destructively */
static zVec _zODE2UpdateLeapfrog(zODE2 *ode, double t, zVec x, zVec v, double dt, void *util)
{
  ode->f( t, x, v, util, ode->_a );
  /* v_(i+1/2) = v_(i-1/2) + dt * a_(i) */
  ode->cat_vel( ode->_v, dt, ode->_a, ode->_v, util );
  /* x_(i+1) = x_(i) + dt * v_(i+1/2) */
  ode->cat_dis( x, dt, ode->_v, x, util );
  /* v_(i+1) = v_(i+1/2) + 0.5dt * a_(i+1) */
  ode->f( t+dt, x, ode->_v, util, ode->_a );
  ode->cat_vel( ode->_v, 0.5*dt, ode->_a, v, util );
  return x;
}

/* initialize the velocity at a half step before. */
static void _zODE2InitHistoryLeapfrog(zODE2 *ode, double t, zVec x, zVec v, void *util)
{
  zVecCopy( v, ode->_v ); /* v_(-1/2) = v_(0) */
}

/* create the velocity at a half step before. */
static zVec _zODE2CreateHistoryLeapfrog(zODE2 *ode, double *t, zVec x, zVec v, double dt, void *util)
{
  ode->f( *t, x, v, util, ode->_a );
  /* v_(-1/2) = v_(0) - 0.5dt * a_(0) */
  ode->cat_vel( v, -0.5*dt, ode->_a, ode->_v, util );
  return x;
}

/* methods of Regular */
const zODE2Com zm_ode2_regular_com = {
  "Regular",
  _zODE2CreateRegular,
  _zODE2DestroyRegular,
  _zODE2UpdateRegular,
  _zODE2InitHistoryRegular,
  _zODE2CreateHistoryRegular
};

/* methods of Symplectic */
const zODE2Com zm_ode2_symplectic_com = {
  "Symplectic",
  _zODE2CreateSymplectic,
  _zODE2DestroySymplectic,
  _zODE2UpdateSymplectic,
  NULL, /* no history */
  NULL /* no history */
};

/* methods of Leapfrog */
const zODE2Com zm_ode2_leapfrog_com = {
  "Leapfrog",
  _zODE2CreateLeapfrog,
  _zODE2DestroyLeapfrog,
  _zODE2UpdateLeapfrog,
  _zODE2InitHistoryLeapfrog,
  _zODE2CreateHistoryLeapfrog
};

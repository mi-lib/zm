/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_nm - optimization tools: Nelder-Mead's downhill simplex method.
 */
#include <zm/zm_opt.h>

/* length of edges of the initial simplex as a ratio to the width of the range */
#define ZOPT_NM_INIT_EDGE 0.1

/* minimum tolerance, which is close to the resolution of double-precision floating-point values. */
#define ZOPT_NM_TOL_MIN 1.0e-15

/* data set for the Nelder-Mead (downhill simplex/polytope) method. The vertices are represented in
 * coordinates normalized by the range, namely, each component of them is from 0 to 1. */
typedef struct{
  int num;   /* number of vertices of simplex */
  zVec *e;   /* bases */
  zVec eval; /* evaluation values */
  zVec pin;  /* pin (COG of the bottom face of simplex) */
  zVec test; /* test stick */
  zVec best; /* the best vertex at the last convergence */
  zVec x;    /* point in the original coordinates */
  zIndex index;
  double (* f)(const zVec,void*); /* function to be minimized */
  void *util; /* utility for f */
  zVec min;  /* lower bound of the range */
  zVec max;  /* upper bound of the range */
} zOptNM;

/* destroy internal workspace. */
static void _zOptNMDestroy(zOptNM *opt)
{
  int i;

  if( opt->e ){
    for( i=0; i<opt->num; i++ )
      zVecFree( opt->e[i] );
    zFree( opt->e );
  }
  zVecFreeAtOnce( 5, opt->eval, opt->pin, opt->test, opt->best, opt->x );
  zIndexFree( opt->index );
}

/* create solver, allocating internal working space. */
static zOptNM *_zOptNMCreate(zOptNM *opt, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max)
{
  int i, dim;
  bool check = true;

  dim = zVecSizeNC(min);
  opt->num = dim+1;
  opt->f = f;
  opt->util = util;
  opt->min = min;
  opt->max = max;
  opt->eval = zVecAlloc( opt->num );
  opt->pin  = zVecAlloc( dim );
  opt->test = zVecAlloc( dim );
  opt->best = zVecAlloc( dim );
  opt->x    = zVecAlloc( dim );
  opt->index = zIndexCreate( opt->num );
  if( ( opt->e = zAlloc( zVec, opt->num ) ) ){
    for( i=0; i<opt->num; i++ )
      if( !( opt->e[i] = zVecAlloc( dim ) ) ) check = false;
  }
  if( !opt->eval || !opt->pin || !opt->test || !opt->best || !opt->x || !opt->index || !opt->e || !check ){
    ZALLOCERROR();
    _zOptNMDestroy( opt );
    return NULL;
  }
  return opt;
}

/* convert a point in the normalized coordinates to that in the original coordinates. */
static zVec _zOptNMScale(const zOptNM *opt, const zVec p, zVec x)
{
  int i;

  zVecScale( p, opt->min, opt->max, x );
  for( i=0; i<zVecSizeNC(x); i++ ) /* to cancel rounding errors */
    zVecElemNC(x,i) = zLimit( zVecElemNC(x,i), zVecElemNC(opt->min,i), zVecElemNC(opt->max,i) );
  return x;
}

/* evaluate a point, which is moved into the range in advance if it is out of the range. */
static double _zOptNMEval(zOptNM *opt, zVec p)
{
  int i;
  double val;

  for( i=0; i<zVecSizeNC(p); i++ )
    zVecElemNC(p,i) = zLimit( zVecElemNC(p,i), 0, 1 );
  val = opt->f( _zOptNMScale( opt, p, opt->x ), opt->util );
  return zIsNan( val ) ? HUGE_VAL : val; /* NaN is not comparable. */
}

/* initialize the simplex around the best vertex with a specified length of edges. */
static void _zOptNMInit(zOptNM *opt, double edge)
{
  int i, j = 0, tail;
  double *val;

  tail = zIndexTail(opt->index);
  zVecCopyNC( opt->e[tail], opt->best );
  for( i=0; i<opt->num; i++ ){
    if( i == tail ) continue;
    zVecCopyNC( opt->best, opt->e[i] );
    val = &zVecElemNC(opt->e[i],j++);
    *val += *val + edge > 1 ? -edge : edge;
  }
}

/* evaluate all vertices except the best one. */
static void _zOptNMEvalAll(zOptNM *opt)
{
  int i;

  for( i=0; i<opt->num; i++ )
    if( i != zIndexTail(opt->index) )
      zVecSetElemNC( opt->eval, i, _zOptNMEval( opt, opt->e[i] ) );
  zVecSort( opt->eval, opt->index );
}

/* reorder the working vertex according to evaluation. */
static void _zOptNMReord(zOptNM *opt)
{
  int i;

  for( i=0; i<opt->num; i++ )
    if( zVecElemNC(opt->eval,zIndexElemNC(opt->index,i)) > zVecElemNC(opt->eval,zIndexHead(opt->index)) ){
      zIndexMove( opt->index, zIndexSizeNC(opt->index)-1, i );
      break;
    }
}

/* compute pin (centroid of the bottom face of simplex), the point
 * to manipulate working vertex. */
static zVec _zOptNMPin(zOptNM *opt)
{
  int i;

  zVecZero( opt->pin );
  for( i=1; i<opt->num; i++ )
    zVecAddNCDRC( opt->pin, opt->e[zIndexElemNC(opt->index,i-1)] );
  return zVecDivNCDRC( opt->pin, opt->num-1 );
}

/* reflect the working vertex with respect to the pin. */
static zVec _zOptNMRefl(zOptNM *opt)
{
  zVecMulNC( opt->pin, 2, opt->test );
  return zVecSubNCDRC( opt->test, opt->e[zIndexHead(opt->index)] );
}

/* expand working vertex with respect to the pin. */
static zVec _zOptNMExp(zOptNM *opt)
{
  zVecMulNC( opt->e[zIndexHead(opt->index)], 2, opt->test );
  return zVecSubNCDRC( opt->test, opt->pin );
}

/* shrink the working vertex with respect to the pin. */
static zVec _zOptNMShrink(zOptNM *opt)
{
  zVecAddNC( opt->e[zIndexHead(opt->index)], opt->pin, opt->test );
  return zVecMulNCDRC( opt->test, 0.5 );
}

/* crunch the working vertex towards the best vertex. */
static void _zOptNMCrunch(zOptNM *opt)
{
  int i;

  for( i=0; i<opt->num; i++ )
    if( i != zIndexTail(opt->index) ){
      zVecAddNCDRC( opt->e[i], opt->e[zIndexTail(opt->index)] );
      zVecMulNCDRC( opt->e[i], 0.5 );
    }
}

/* replace the working vertex with the test stick. */
static void _zOptNMReplace(zOptNM *opt, double val)
{
  zVecCopyNC( opt->test, opt->e[zIndexHead(opt->index)] );
  zVecSetElemNC( opt->eval, zIndexHead(opt->index), val );
}

/* check if the size of simplex is not greater than a tolerance. */
static bool _zOptNMCheck(zOptNM *opt, double tol)
{
  int i, j;

  for( i=1; i<opt->num; i++ )
    for( j=0; j<zVecSizeNC(opt->x); j++ )
      if( fabs( zVecElemNC(opt->e[i],j) - zVecElemNC(opt->e[0],j) ) > tol ) return false;
  return true;
}

/* deform the simplex once. */
static void _zOptNMStep(zOptNM *opt)
{
  double val;

  _zOptNMPin( opt );
  _zOptNMRefl( opt );
  if( ( val = _zOptNMEval( opt, opt->test ) ) < zVecElemNC(opt->eval,zIndexHead(opt->index)) ){
    _zOptNMReplace( opt, val );
    if( val < zVecElemNC(opt->eval,zIndexTail(opt->index)) ){
      _zOptNMExp( opt );
      if( ( val = _zOptNMEval( opt, opt->test ) ) < zVecElemNC(opt->eval,zIndexHead(opt->index)) )
        _zOptNMReplace( opt, val );
      _zOptNMReord( opt );
      return;
    }
    if( val < zVecElemNC(opt->eval,zIndexNeck(opt->index)) ){
      _zOptNMReord( opt );
      return;
    }
  }
  _zOptNMShrink( opt );
  if( ( val = _zOptNMEval( opt, opt->test ) ) < zVecElemNC(opt->eval,zIndexHead(opt->index)) ){
    _zOptNMReplace( opt, val );
    _zOptNMReord( opt );
    return;
  }
  _zOptNMCrunch( opt );
  _zOptNMEvalAll( opt );
}

/* check if a value is less than another beyond rounding errors. */
static bool _zOptNMIsImproved(double val, double prev)
{
  return val < prev - zTOL * fabs( prev );
}

/* check if the restarted simplex went back to the previous solution. */
static bool _zOptNMIsStationary(zOptNM *opt, double prev, double tol)
{
  int i;
  zVec best;

  if( !_zOptNMIsImproved( zVecElemNC(opt->eval,zIndexTail(opt->index)), prev ) ) return true;
  best = opt->e[zIndexTail(opt->index)];
  for( i=0; i<zVecSizeNC(best); i++ )
    if( fabs( zVecElemNC(best,i) - zVecElemNC(opt->best,i) ) > tol ) return false;
  return true;
}

/* probe inward from the bounds that the best vertex is on, since the simplex might have collapsed onto them
 * even though the solution is inside of the range. The best vertex is moved if a better point is found.
 * It returns the distance of the point from the bound, or zero if no better point is found. */
static double _zOptNMProbe(zOptNM *opt, double tol)
{
  int i;
  zVec best;
  double org, val, d;

  best = opt->e[zIndexTail(opt->index)];
  for( i=0; i<zVecSizeNC(best); i++ ){
    org = zVecElemNC(best,i);
    if( org > tol && org < 1 - tol ) continue;
    for( d=ZOPT_NM_INIT_EDGE; d>tol; d*=0.1 ){
      zVecElemNC(best,i) = org < 0.5 ? d : 1 - d;
      if( _zOptNMIsImproved( ( val = _zOptNMEval( opt, best ) ), zVecElemNC(opt->eval,zIndexTail(opt->index)) ) ){
        zVecSetElemNC( opt->eval, zIndexTail(opt->index), val );
        return d;
      }
    }
    zVecElemNC(best,i) = org;
  }
  return 0;
}

/* amoeba-like iteration procedure of polytope method, which is restarted around the solution until it is
 * not improved any more, since the simplex might degenerate. */
static int _zOptNMTry(zOptNM *opt, int iter, double tol)
{
  int i;
  double edge, prev = HUGE_VAL;
  bool is_first = true;

  for( i=0; i<iter; i++ ){
    if( _zOptNMCheck( opt, tol ) ){
      edge = ZOPT_NM_INIT_EDGE;
      if( !is_first && _zOptNMIsStationary( opt, prev, tol ) &&
          ( edge = _zOptNMProbe( opt, tol ) ) == 0 ) return i; /* succeed. */
      is_first = false;
      prev = zVecElemNC( opt->eval, zIndexTail(opt->index) );
      _zOptNMInit( opt, edge );
      _zOptNMEvalAll( opt );
    }
    _zOptNMStep( opt );
  }
  ZM_ITER_WARN( iter );
  return -1;
}

/* solve an optimization problem by Nelder-Mead method. */
int zOptSolveNM(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval)
{
  zOptNM opt;
  int ret;

  if( !zVecSizeEqual( min, ans ) || !zVecSizeEqual( max, ans ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  if( !_zOptNMCreate( &opt, f, util, min, max ) ) return -1;
  ZM_ITER_INIT( iter );
  zVecSetAll( opt.e[zIndexTail(opt.index)], 0.5 );
  zVecSetElemNC( opt.eval, zIndexTail(opt.index), _zOptNMEval( &opt, opt.e[zIndexTail(opt.index)] ) );
  _zOptNMInit( &opt, ZOPT_NM_INIT_EDGE );
  _zOptNMEvalAll( &opt );
  ret = _zOptNMTry( &opt, iter, zMax( tol, ZOPT_NM_TOL_MIN ) );
  _zOptNMScale( &opt, opt.e[zIndexTail(opt.index)], ans );
  if( eval ) *eval = zVecElemNC( opt.eval, zIndexTail(opt.index) );
  _zOptNMDestroy( &opt );
  return ret;
}

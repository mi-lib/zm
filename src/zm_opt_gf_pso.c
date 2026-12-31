/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_pso - optimization tools: Particle Swarm Optimization method.
 */
#include <zm/zm_opt.h>
#include <zm/zm_rand.h>

/* minimum sum of c1 and c2 to compute the constriction coefficient. It has to be larger than 4. */
#define ZOPT_PSO_PHI_MIN 4.1

/* ratio of particles that have to gather around the best one for convergence */
#define ZOPT_PSO_RATE_CONVERGED 0.2

/* tolerance for particles with values equal to the best one except rounding errors */
#define ZOPT_PSO_TOL_EQUAL 1.0e-6

/* particle of a swarm. The position and velocity are represented in coordinates normalized by the range,
 * namely, each component of the position is from 0 to 1. */
typedef struct{
  zVec x;      /* position */
  zVec v;      /* velocity */
  zVec mybest; /* the best position that the particle has ever visited */
  double eval; /* evaluation value at mybest */
} zOptPSOParticle;

/* swarm of particles */
typedef struct{
  int num;                   /* number of particles */
  zOptPSOParticle *particle; /* particles */
  zOptPSOParticle *best;     /* the best particle */
  double inertia;            /* coefficient on velocity (constriction coefficient) */
  double c1;                 /* coefficient on attraction to the best position of each particle */
  double c2;                 /* coefficient on attraction to the best position of the swarm */
  double vmax;               /* maximum velocity */
  zVec dir;                  /* workspace for a random direction */
  zVec prev;                 /* the best position at the last convergence */
  zVec ans;                  /* point in the original coordinates */
  double (* f)(const zVec,void*); /* function to be minimized */
  void *util; /* utility for f */
  zVec min;   /* lower bound of the range */
  zVec max;   /* upper bound of the range */
} zOptPSOSwarm;

/* free memory for a particle. */
static void _zOptPSOParticleFree(zOptPSOParticle *p)
{
  zVecFreeAtOnce( 3, p->x, p->v, p->mybest );
}

/* allocate memory for a particle. */
static bool _zOptPSOParticleAlloc(zOptPSOParticle *p, int dim)
{
  p->x      = zVecAlloc( dim );
  p->v      = zVecAlloc( dim );
  p->mybest = zVecAlloc( dim );
  return p->x && p->v && p->mybest;
}

/* destroy a swarm of particles. */
static void _zOptPSOSwarmDestroy(zOptPSOSwarm *swarm)
{
  int i;

  if( swarm->particle ){
    for( i=0; i<swarm->num; i++ )
      _zOptPSOParticleFree( &swarm->particle[i] );
    zFree( swarm->particle );
  }
  zVecFreeAtOnce( 3, swarm->dir, swarm->prev, swarm->ans );
}

/* create a swarm of particles. */
static zOptPSOSwarm *_zOptPSOSwarmCreate(zOptPSOSwarm *swarm, int num, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, double c1, double c2, double vel_rate)
{
  int i, dim;
  double phi;
  bool check = true;

  dim = zVecSizeNC(min);
  swarm->num = num;
  swarm->f = f;
  swarm->util = util;
  swarm->min = min;
  swarm->max = max;
  phi = zMax( c1 + c2, ZOPT_PSO_PHI_MIN );
  swarm->inertia = 2 / ( phi - 2 + sqrt( phi * ( phi - 4 ) ) );
  swarm->c1 = swarm->inertia * c1;
  swarm->c2 = swarm->inertia * c2;
  swarm->vmax = vel_rate;
  swarm->dir  = zVecAlloc( dim );
  swarm->prev = zVecAlloc( dim );
  swarm->ans  = zVecAlloc( dim );
  if( ( swarm->particle = zAlloc( zOptPSOParticle, num ) ) ){
    for( i=0; i<num; i++ )
      if( !_zOptPSOParticleAlloc( &swarm->particle[i], dim ) ) check = false;
  }
  swarm->best = swarm->particle;
  if( !swarm->dir || !swarm->prev || !swarm->ans || !swarm->particle || !check ){
    ZALLOCERROR();
    _zOptPSOSwarmDestroy( swarm );
    return NULL;
  }
  return swarm;
}

/* convert a position in the normalized coordinates to a point in the original coordinates. */
static zVec _zOptPSOSwarmScale(const zOptPSOSwarm *swarm, const zVec p, zVec x)
{
  int i;

  zVecScale( p, swarm->min, swarm->max, x );
  for( i=0; i<zVecSizeNC(x); i++ ) /* to cancel rounding errors */
    zVecElemNC(x,i) = zLimit( zVecElemNC(x,i), zVecElemNC(swarm->min,i), zVecElemNC(swarm->max,i) );
  return x;
}

/* evaluate the current position of a particle. */
static double _zOptPSOSwarmEval(zOptPSOSwarm *swarm, const zOptPSOParticle *p)
{
  double val;

  val = swarm->f( _zOptPSOSwarmScale( swarm, p->x, swarm->ans ), swarm->util );
  return zIsNan( val ) ? HUGE_VAL : val; /* NaN is not comparable. */
}

/* randomly generate particles except a specified one. */
static void _zOptPSOSwarmRand(zOptPSOSwarm *swarm, const zOptPSOParticle *except)
{
  int i, j;
  zOptPSOParticle *p;

  for( i=0; i<swarm->num; i++ ){
    if( ( p = &swarm->particle[i] ) == except ) continue;
    for( j=0; j<zVecSizeNC(p->x); j++ ){
      zVecElemNC(p->x,j) = zRandF(0,1);
      zVecElemNC(p->v,j) = zRandF(-1,1) * swarm->vmax;
    }
    zVecCopyNC( p->x, p->mybest );
    p->eval = _zOptPSOSwarmEval( swarm, p );
    if( p->eval < swarm->best->eval ) swarm->best = p;
  }
}

/* update velocity of a particle, where random numbers are independently chosen for each component. */
static void _zOptPSOSwarmUpdateVel(zOptPSOSwarm *swarm, zOptPSOParticle *p)
{
  int i;

  for( i=0; i<zVecSizeNC(p->x); i++ )
    zVecElemNC(p->v,i) = swarm->inertia * zVecElemNC(p->v,i)
      + swarm->c1 * zRandF(0,1) * ( zVecElemNC(p->mybest,i) - zVecElemNC(p->x,i) )
      + swarm->c2 * zRandF(0,1) * ( zVecElemNC(swarm->best->mybest,i) - zVecElemNC(p->x,i) );
}

/* update velocity of a particle, where the attraction is randomly chosen from a hypersphere, so that it does not
 * depend on the direction of coordinate axes. */
static void _zOptPSOSwarmUpdateVelSphere(zOptPSOSwarm *swarm, zOptPSOParticle *p)
{
  int i;
  double center, norm, radius = 0;

  zVecMulNCDRC( p->v, swarm->inertia );
  for( i=0; i<zVecSizeNC(p->x); i++ ){
    center = ( swarm->c1 * ( zVecElemNC(p->mybest,i) - zVecElemNC(p->x,i) )
             + swarm->c2 * ( zVecElemNC(swarm->best->mybest,i) - zVecElemNC(p->x,i) ) ) / 3;
    zVecElemNC(p->v,i) += center;
    radius += zSqr( center );
    zVecElemNC(swarm->dir,i) = zRandND0( NULL );
  }
  radius = sqrt( radius ) * zRandF(0,1);
  if( ( norm = zVecNorm( swarm->dir ) ) > 0 )
    zVecCatNCDRC( p->v, radius / norm, swarm->dir );
}

/* move a particle, which bounces at the bounds of the range. */
static void _zOptPSOSwarmMove(zOptPSOSwarm *swarm, zOptPSOParticle *p)
{
  int i;
  double x;

  for( i=0; i<zVecSizeNC(p->x); i++ ){
    zVecElemNC(p->v,i) = zLimit( zVecElemNC(p->v,i), -swarm->vmax, swarm->vmax );
    x = zVecElemNC(p->x,i) + zVecElemNC(p->v,i);
    if( x < 0 || x > 1 ) zVecElemNC(p->v,i) = -zVecElemNC(p->v,i);
    zVecElemNC(p->x,i) = zLimit( x, 0, 1 );
  }
}

/* update a swarm of particles. */
static void _zOptPSOSwarmUpdate(zOptPSOSwarm *swarm)
{
  int i;
  double eval;
  zOptPSOParticle *p;

  for( i=0; i<swarm->num; i++ ){
    p = &swarm->particle[i];
    if( i % 2 == 0 )
      _zOptPSOSwarmUpdateVel( swarm, p );
    else
      _zOptPSOSwarmUpdateVelSphere( swarm, p );
    _zOptPSOSwarmMove( swarm, p );
    /* A position with an equal value is also accepted to make particles gather where the function is flat. */
    if( ( eval = _zOptPSOSwarmEval( swarm, p ) ) > p->eval ) continue;
    zVecCopyNC( p->x, p->mybest );
    p->eval = eval;
    if( eval < swarm->best->eval ) swarm->best = p;
  }
}

/* maximum difference of components between two positions. */
static double _zOptPSODist(const zVec p1, const zVec p2)
{
  int i;
  double d, dmax = 0;

  for( i=0; i<zVecSizeNC(p1); i++ )
    if( ( d = fabs( zVecElemNC(p1,i) - zVecElemNC(p2,i) ) ) > dmax ) dmax = d;
  return dmax;
}

/* check if a sufficient number of particles gather around the best one. Velocities are also checked since particles
 * stopped at the bounds of the range might coincide with each other by chance. If the values of them are equal except
 * rounding errors, they do not get closer to each other any more, so that the tolerance is relaxed. */
static bool _zOptPSOSwarmIsConverged(const zOptPSOSwarm *swarm, double tol)
{
  int i, count = 0;
  double d, eval_equal;

  eval_equal = swarm->best->eval + zTOL * fabs( swarm->best->eval );
  for( i=0; i<swarm->num; i++ ){
    d = _zOptPSODist( swarm->particle[i].mybest, swarm->best->mybest );
    d = zMax( d, zVecElemAbsMax( swarm->particle[i].v, NULL ) );
    if( d <= tol || ( d <= ZOPT_PSO_TOL_EQUAL && swarm->particle[i].eval <= eval_equal ) ) count++;
  }
  return count >= zMax( 2, swarm->num * ZOPT_PSO_RATE_CONVERGED );
}

/* update a swarm of particles, where all particles except the best one are randomly regenerated when they
 * converge, until the best one is not improved any more. */
static int _zOptPSOSwarmTry(zOptPSOSwarm *swarm, int iter, double tol)
{
  int i;
  double eval_prev = HUGE_VAL;
  bool is_first = true;

  for( i=0; i<iter; i++ ){
    if( _zOptPSOSwarmIsConverged( swarm, tol ) ){
      if( !is_first &&
          ( !( swarm->best->eval < eval_prev - zTOL * fabs( eval_prev ) ) ||
            _zOptPSODist( swarm->best->mybest, swarm->prev ) <= tol ) ) return i; /* succeed. */
      is_first = false;
      eval_prev = swarm->best->eval;
      zVecCopyNC( swarm->best->mybest, swarm->prev );
      _zOptPSOSwarmRand( swarm, swarm->best );
    }
    _zOptPSOSwarmUpdate( swarm );
  }
  ZM_ITER_WARN( iter );
  return -1;
}

/* print out particles in a swarm. */
#ifdef DEBUG
static void _zOptPSOSwarmFPrint(FILE *fp, const zOptPSOSwarm *swarm)
{
  int i;

  for( i=0; i<swarm->num; i++ ){
    fprintf( fp, "%.10g", swarm->particle[i].eval );
    zVecValueNLFPrint( fp, _zOptPSOSwarmScale( swarm, swarm->particle[i].x, swarm->ans ) );
  }
}
#endif

/* solve an optimization problem by Particle Swarm Optimization method. */
int zOptSolvePSO(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double c1, double c2, double vel_rate, zVec ans, double *eval)
{
  zOptPSOSwarm swarm;
  int ret;

  if( !zVecSizeEqual( min, ans ) || !zVecSizeEqual( max, ans ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  if( num < 2 ){
    ZRUNERROR( ZM_ERR_OPT_PSO_INVALID_NUM, num );
    return -1;
  }
  if( !_zOptPSOSwarmCreate( &swarm, num, f, util, min, max, c1, c2, vel_rate ) ) return -1;
  ZM_ITER_INIT( iter );
  swarm.best->eval = HUGE_VAL;
  _zOptPSOSwarmRand( &swarm, NULL );
  ret = _zOptPSOSwarmTry( &swarm, iter, tol );
  _zOptPSOSwarmScale( &swarm, swarm.best->mybest, ans );
  if( eval ) *eval = swarm.best->eval;
  _zOptPSOSwarmDestroy( &swarm );
  return ret;
}

/* solve an optimization problem by Particle Swarm Optimization method with default parameters. */
int zOptSolvePSODefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval)
{
  return zOptSolvePSO( f, util, min, max, iter, tol, ZOPT_PSO_DEFAULT_NUM, ZOPT_PSO_DEFAULT_C1, ZOPT_PSO_DEFAULT_C2, ZOPT_PSO_DEFAULT_VEL_RATE, ans, eval );
}

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_gf_cmaes - optimization tools: Covariance Matrix Adaptation Evolution Strategy.
 */

#include <zm/zm_opt.h>
#include <zm/zm_rand.h>

/* maximum number of times to double the number of sample points */
#define ZOPT_CMAES_DOUBLE_MAX 9
/* number of successive restarts without improvement to terminate */
#define ZOPT_CMAES_RESTART_FAIL_MAX 15
/* number of random points, from which the initial mean of a restarted run is chosen, as a ratio to the number of
 * sample points */
#define ZOPT_CMAES_RESTART_POINT 20
/* deviation at which a restarted run is checked if it returns to the best point found so far */
#define ZOPT_CMAES_TOL_RETURN 1.0e-2
/* deviation of points to be regarded as converged when the values of them are not distinguishable any more */
#define ZOPT_CMAES_TOL_FLAT 1.0e-3
/* deviation to be regarded as converged when the covariance matrix is ill-conditioned, and distance between points
 * to be regarded as identical */
#define ZOPT_CMAES_TOL_EQUAL 1.0e-6
/* maximum condition number of the covariance matrix */
#define ZOPT_CMAES_COND_MAX 1.0e14

/* status of a run */
typedef enum{
  ZOPT_CMAES_CONTINUE,   /* to be continued */
  ZOPT_CMAES_CONVERGED,  /* converged */
  ZOPT_CMAES_STOPPED,    /* stopped before convergence, to be restarted */
  ZOPT_CMAES_TERMINATED  /* terminated due to the number of generations */
} zOptCMAESStatus;

/* data set for CMA-ES. Points are represented in coordinates normalized by the range, namely, each component of
 * them is from 0 to 1. */
typedef struct{
  int dim;       /* dimension of the problem */
  int capacity;  /* maximum number of sample points for the allocated memory */
  int num;       /* number of sample points (lambda) */
  int num_best;  /* number of sample points to be recombined (mu) */
  /* sample points */
  zMat y;        /* deviations from the mean divided by the step size */
  zVec znorm;    /* squared norms of deviations in the isotropic coordinates */
  zVec val;      /* evaluation values */
  zVec penalty;  /* penalties due to the distance from the range */
  zVec weight;   /* weights on sample points in order of evaluation */
  zIndex index;  /* sample points in ascending order of evaluation */
  /* strategy parameters */
  double weight_sum; /* sum of weights */
  double mu_eff;     /* variance effective selection mass */
  double c_sigma;    /* learning rate of evolution path for the step size */
  double d_sigma;    /* damping of the step size */
  double c_c;        /* learning rate of evolution path for the covariance matrix */
  double c_1;        /* learning rate of rank-one update */
  double c_mu;       /* learning rate of rank-mu update */
  double norm_mean;  /* expected norm of normal random vector */
  int eig_interval;  /* interval of generations to diagonalize the covariance matrix */
  int gen_max;       /* maximum number of generations in a run */
  int hist_size;     /* number of generations to check stagnation */
  /* state */
  double sigma;  /* step size */
  zVec mean;     /* mean of distribution */
  zVec p_sigma;  /* evolution path for the step size */
  zVec p_c;      /* evolution path for the covariance matrix */
  zMat cov;      /* covariance matrix */
  zMat base;     /* eigenvectors of the covariance matrix */
  zVec eigval;   /* eigenvalues of the covariance matrix */
  zVec axis;     /* square roots of eigenvalues of the covariance matrix */
  zVec hist;     /* history of the best values of generations (ring buffer) */
  zVec z;        /* workspace in the isotropic coordinates */
  zVec dy;       /* weighted mean of deviations */
  zVec x;        /* point in the normalized coordinates */
  zVec ans;      /* point in the original coordinates */
  zVec run_best; /* the best point in a run */
  double run_eval; /* the best value in a run */
  zVec best;     /* the best of all evaluated points */
  double eval;   /* the best of all evaluated values */
  /* problem */
  double (* f)(const zVec,void*); /* function to be minimized */
  void *util;    /* utility for f */
  zVec min;      /* lower bound of the range */
  zVec max;      /* upper bound of the range */
} zOptCMAES;

/* free memory for sample points. */
static void _zOptCMAESFreeSample(zOptCMAES *opt)
{
  zMatFree( opt->y );
  zVecFreeAtOnce( 4, opt->znorm, opt->val, opt->penalty, opt->weight );
  zIndexFree( opt->index );
}

/* allocate memory for sample points if necessary, and set the number of them. */
static bool _zOptCMAESAllocSample(zOptCMAES *opt, int num)
{
  if( num > opt->capacity ){
    _zOptCMAESFreeSample( opt );
    opt->capacity = num;
    opt->y       = zMatAlloc( num, opt->dim );
    opt->znorm   = zVecAlloc( num );
    opt->val     = zVecAlloc( num );
    opt->penalty = zVecAlloc( num );
    opt->weight  = zVecAlloc( num );
    opt->index   = zIndexCreate( num );
    if( !opt->y || !opt->znorm || !opt->val || !opt->penalty || !opt->weight || !opt->index ){
      ZALLOCERROR();
      return false;
    }
  }
  opt->num = num;
  zVecSetSizeNC( opt->val, num );
  zVecSetSizeNC( opt->penalty, num );
  zIndexSizeNC(opt->index) = num;
  zIndexOrder( opt->index, 0 );
  return true;
}

/* destroy internal workspace. */
static void _zOptCMAESDestroy(zOptCMAES *opt)
{
  _zOptCMAESFreeSample( opt );
  zVecFreeAtOnce( 5, opt->mean, opt->p_sigma, opt->p_c, opt->eigval, opt->axis );
  zVecFreeAtOnce( 7, opt->hist, opt->z, opt->dy, opt->x, opt->ans, opt->run_best, opt->best );
  zMatFree( opt->cov );
  zMatFree( opt->base );
}

/* number of generations to check stagnation */
static int _zOptCMAESHistSize(int dim, int num)
{
  return 10 + (int)ceil( 30.0 * dim / num );
}

/* create solver, allocating internal working space. */
static zOptCMAES *_zOptCMAESCreate(zOptCMAES *opt, double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int num)
{
  opt->dim = zVecSizeNC(min);
  opt->capacity = 0;
  opt->y = NULL;
  opt->znorm = opt->val = opt->penalty = opt->weight = NULL;
  opt->index = NULL;
  opt->f = f;
  opt->util = util;
  opt->min = min;
  opt->max = max;
  opt->eval = HUGE_VAL;
  opt->mean     = zVecAlloc( opt->dim );
  opt->p_sigma  = zVecAlloc( opt->dim );
  opt->p_c      = zVecAlloc( opt->dim );
  opt->eigval   = zVecAlloc( opt->dim );
  opt->axis     = zVecAlloc( opt->dim );
  opt->z        = zVecAlloc( opt->dim );
  opt->dy       = zVecAlloc( opt->dim );
  opt->x        = zVecAlloc( opt->dim );
  opt->ans      = zVecAlloc( opt->dim );
  opt->run_best = zVecAlloc( opt->dim );
  opt->best     = zVecAlloc( opt->dim );
  opt->hist     = zVecAlloc( _zOptCMAESHistSize( opt->dim, num ) );
  opt->cov      = zMatAllocSqr( opt->dim );
  opt->base     = zMatAllocSqr( opt->dim );
  if( !opt->mean || !opt->p_sigma || !opt->p_c || !opt->eigval || !opt->axis || !opt->z || !opt->dy || !opt->x ||
      !opt->ans || !opt->run_best || !opt->best || !opt->hist || !opt->cov || !opt->base ){
    ZALLOCERROR();
    _zOptCMAESDestroy( opt );
    return NULL;
  }
  return opt;
}

/* set strategy parameters based on the default values by Hansen (2016). */
static void _zOptCMAESSetParam(zOptCMAES *opt)
{
  int i;
  double w, sum_pos = 0, sum_neg = 0, sqr_pos = 0, sqr_neg = 0, mu_eff_neg, scale_neg, n, rate;

  n = opt->dim;
  opt->num_best = opt->num / 2;
  for( i=0; i<opt->num; i++ ){
    w = log( 0.5 * ( opt->num + 1 ) ) - log( i + 1 );
    zVecElemNC(opt->weight,i) = w;
    if( i < opt->num_best ){
      sum_pos += w;
      sqr_pos += w * w;
    } else{
      sum_neg -= w;
      sqr_neg += w * w;
    }
  }
  opt->mu_eff = sum_pos * sum_pos / sqr_pos;
  mu_eff_neg = sum_neg * sum_neg / sqr_neg;
  opt->c_sigma = ( opt->mu_eff + 2 ) / ( n + opt->mu_eff + 5 );
  opt->d_sigma = 1 + 2 * zMax( 0, sqrt( ( opt->mu_eff - 1 ) / ( n + 1 ) ) - 1 ) + opt->c_sigma;
  opt->c_c = ( 4 + opt->mu_eff / n ) / ( n + 4 + 2 * opt->mu_eff / n );
  opt->c_1 = 2 / ( zSqr( n + 1.3 ) + opt->mu_eff );
  opt->c_mu = 2 * ( opt->mu_eff + 1 / opt->mu_eff - 1.75 ) / ( zSqr( n + 2 ) + opt->mu_eff );
  opt->c_mu = zMin( opt->c_mu, 1 - opt->c_1 );
  scale_neg = zMin( 1 + opt->c_1 / opt->c_mu, 1 + 2 * mu_eff_neg / ( opt->mu_eff + 2 ) );
  scale_neg = zMin( scale_neg, ( 1 - opt->c_1 - opt->c_mu ) / ( n * opt->c_mu ) );
  opt->weight_sum = 0;
  for( i=0; i<opt->num; i++ ){
    zVecElemNC(opt->weight,i) *= i < opt->num_best ? 1 / sum_pos : scale_neg / sum_neg;
    opt->weight_sum += zVecElemNC(opt->weight,i);
  }
  opt->norm_mean = sqrt( n ) * ( 1 - 1 / ( 4 * n ) + 1 / ( 21 * n * n ) );
  rate = 10 * n * ( opt->c_1 + opt->c_mu );
  opt->eig_interval = rate < 1 ? (int)( 1 / rate ) : 1;
  opt->gen_max = 100 + (int)( 50 * zSqr( n + 3 ) / sqrt( opt->num ) );
  opt->hist_size = _zOptCMAESHistSize( opt->dim, opt->num );
}

/* initialize the state of distribution. */
static void _zOptCMAESInit(zOptCMAES *opt, double sigma)
{
  opt->sigma = sigma;
  zVecZero( opt->p_sigma );
  zVecZero( opt->p_c );
  zMatIdentNC( opt->cov );
  zMatIdentNC( opt->base );
  zVecSetAll( opt->axis, 1 );
}

/* convert a point in the normalized coordinates to that in the original coordinates. */
static zVec _zOptCMAESScale(const zOptCMAES *opt, const zVec p, zVec x)
{
  int i;

  zVecScale( p, opt->min, opt->max, x );
  for( i=0; i<zVecSizeNC(x); i++ ) /* to cancel rounding errors */
    zVecElemNC(x,i) = zLimit( zVecElemNC(x,i), zVecElemNC(opt->min,i), zVecElemNC(opt->max,i) );
  return x;
}

/* evaluate a point in the range, and update the best one in a run. */
static double _zOptCMAESEval(zOptCMAES *opt, const zVec x)
{
  double val;

  val = opt->f( _zOptCMAESScale( opt, x, opt->ans ), opt->util );
  if( zIsNan( val ) ) val = HUGE_VAL; /* NaN is not comparable. */
  if( val < opt->run_eval ){
    opt->run_eval = val;
    zVecCopyNC( x, opt->run_best );
  }
  return val;
}

/* choose the initial mean of a restarted run from random points, so as not to be always attracted to wide basins. */
static void _zOptCMAESRestart(zOptCMAES *opt, int num)
{
  int i, k;
  double val, val_min = HUGE_VAL;

  opt->run_eval = HUGE_VAL;
  for( k=0; k<num; k++ ){
    for( i=0; i<opt->dim; i++ )
      zVecElemNC(opt->x,i) = zRandF(0,1);
    if( ( val = _zOptCMAESEval( opt, opt->x ) ) < val_min || k == 0 ){
      val_min = val;
      zVecCopyNC( opt->x, opt->mean );
    }
  }
}

/* generate and evaluate a sample point. If it is out of the range, the nearest point in the range is evaluated,
 * and the distance between them is stored as a penalty. */
static void _zOptCMAESSample(zOptCMAES *opt, int k)
{
  int i, j;
  double *y, x, penalty = 0;

  y = zMatRowBufNC(opt->y,k);
  for( i=0; i<opt->dim; i++ )
    zVecElemNC(opt->z,i) = zRandND0( NULL );
  zVecElemNC(opt->znorm,k) = zVecSqrNorm( opt->z );
  zVecAmpNCDRC( opt->z, opt->axis );
  for( i=0; i<opt->dim; i++ ){
    y[i] = 0;
    for( j=0; j<opt->dim; j++ )
      y[i] += zMatElemNC(opt->base,i,j) * zVecElemNC(opt->z,j);
    x = zVecElemNC(opt->mean,i) + opt->sigma * y[i];
    zVecElemNC(opt->x,i) = zLimit( x, 0, 1 );
    if( x != zVecElemNC(opt->x,i) )
      penalty += zSqr( ( x - zVecElemNC(opt->x,i) ) / opt->sigma ) / zMatElemNC(opt->cov,i,i);
  }
  zVecElemNC(opt->val,k) = _zOptCMAESEval( opt, opt->x );
  zVecElemNC(opt->penalty,k) = penalty;
}

/* the k-th best sample point */
#define _zOptCMAESRank(opt,k) zIndexElemNC( (opt)->index, k )

/* sort sample points in order of the evaluation values, to which the penalties are added. The penalties are scaled
 * by the interquartile range of the values if it is available. */
static void _zOptCMAESSort(zOptCMAES *opt)
{
  int k;
  double scale;

  zVecSort( opt->val, opt->index );
  if( zVecElemMax( opt->penalty, NULL ) <= 0 ) return; /* all points are in the range. */
  scale = zVecElemNC(opt->val,_zOptCMAESRank(opt,opt->num*3/4)) - zVecElemNC(opt->val,_zOptCMAESRank(opt,opt->num/4));
  if( !( scale > 0 && scale < HUGE_VAL ) )
    scale = fabs( zVecElemNC(opt->val,_zOptCMAESRank(opt,0)) ) + 1;
  for( k=0; k<opt->num; k++ )
    if( zVecElemNC(opt->penalty,k) > 0 )
      zVecElemNC(opt->val,k) += scale * zVecElemNC(opt->penalty,k);
  zVecSort( opt->val, opt->index );
}

/* update the mean, the step size, and the covariance matrix of distribution. */
static void _zOptCMAESUpdate(zOptCMAES *opt, int gen)
{
  int i, j, k;
  double *y, norm, coeff, w;
  bool is_active;

  /* mean */
  zVecZero( opt->dy );
  for( k=0; k<opt->num_best; k++ )
    zRawVecCatDRC( zVecBufNC(opt->dy), zVecElemNC(opt->weight,k), zMatRowBufNC(opt->y,_zOptCMAESRank(opt,k)), opt->dim );
  for( i=0; i<opt->dim; i++ )
    zVecElemNC(opt->mean,i) = zLimit( zVecElemNC(opt->mean,i) + opt->sigma * zVecElemNC(opt->dy,i), 0, 1 );
  /* evolution paths */
  zMulMatTVecNC( opt->base, opt->dy, opt->z );
  zVecDemNCDRC( opt->z, opt->axis );
  zMulMatVecNC( opt->base, opt->z, opt->x );
  zVecMulNCDRC( opt->p_sigma, 1 - opt->c_sigma );
  zVecCatNCDRC( opt->p_sigma, sqrt( opt->c_sigma * ( 2 - opt->c_sigma ) * opt->mu_eff ), opt->x );
  norm = zVecNorm( opt->p_sigma ) / opt->norm_mean;
  is_active = norm < ( 1.4 + 2.0 / ( opt->dim + 1 ) ) * sqrt( 1 - pow( 1 - opt->c_sigma, 2.0 * ( gen + 1 ) ) );
  zVecMulNCDRC( opt->p_c, 1 - opt->c_c );
  if( is_active )
    zVecCatNCDRC( opt->p_c, sqrt( opt->c_c * ( 2 - opt->c_c ) * opt->mu_eff ), opt->dy );
  /* covariance matrix */
  coeff = 1 - opt->c_1 - opt->c_mu * opt->weight_sum;
  if( !is_active ) coeff += opt->c_1 * opt->c_c * ( 2 - opt->c_c );
  zMatMulNCDRC( opt->cov, coeff );
  zMatCatDyadNC( opt->cov, opt->c_1, opt->p_c, opt->p_c );
  for( k=0; k<opt->num; k++ ){
    y = zMatRowBufNC(opt->y,_zOptCMAESRank(opt,k));
    w = opt->c_mu * zVecElemNC(opt->weight,k);
    if( w < 0 ){ /* to keep the covariance matrix positive-definite */
      norm = zVecElemNC(opt->znorm,_zOptCMAESRank(opt,k));
      w *= norm > 0 ? opt->dim / norm : 0;
    }
    for( i=0; i<opt->dim; i++ )
      for( j=0; j<opt->dim; j++ )
        zMatElemNC(opt->cov,i,j) += w * y[i] * y[j];
  }
  /* step size */
  norm = zVecNorm( opt->p_sigma ) / opt->norm_mean;
  opt->sigma *= exp( zMin( 1, opt->c_sigma / opt->d_sigma * ( norm - 1 ) ) );
}

/* diagonalize the covariance matrix. It returns the false value if the matrix is ill-conditioned. */
static bool _zOptCMAESEig(zOptCMAES *opt)
{
  int i;
  double min, max;

  if( !zMatSymEigJacobi( opt->cov, opt->eigval, opt->base ) ) return false;
  min = zVecElemMin( opt->eigval, NULL );
  max = zVecElemMax( opt->eigval, NULL );
  if( !( min > 0 ) || max > ZOPT_CMAES_COND_MAX * min ) return false;
  for( i=0; i<opt->dim; i++ )
    zVecElemNC(opt->axis,i) = sqrt( zVecElemNC(opt->eigval,i) );
  return true;
}

/* maximum deviation of distribution */
static double _zOptCMAESDev(const zOptCMAES *opt)
{
  int i;
  double d, dev = 0;

  for( i=0; i<opt->dim; i++ ){
    d = zMax( sqrt( zMatElemNC(opt->cov,i,i) ), fabs( zVecElemNC(opt->p_c,i) ) );
    if( d > dev ) dev = d;
  }
  return opt->sigma * dev;
}

/* check if a run is returning to the best point found in the previous runs. */
static bool _zOptCMAESIsReturning(const zOptCMAES *opt, double dev, double tol)
{
  int i;
  double d;

  if( dev > ZOPT_CMAES_TOL_RETURN || opt->eval == HUGE_VAL || opt->run_eval < opt->eval ) return false;
  for( i=0; i<opt->dim; i++ ){
    d = opt->sigma * sqrt( zMatElemNC(opt->cov,i,i) );
    if( fabs( zVecElemNC(opt->mean,i) - zVecElemNC(opt->best,i) ) > 2 * zMax( d, tol ) ) return false;
  }
  return true;
}

/* check if the best values of recent generations and all values of the latest generation are equal except rounding
 * errors. */
static bool _zOptCMAESIsFlat(zOptCMAES *opt, int gen, double min, double max)
{
  int i;
  double val;

  zVecElemNC(opt->hist,gen%opt->hist_size) = min;
  if( gen + 1 < opt->hist_size ) return false;
  for( i=0; i<opt->hist_size; i++ ){
    val = zVecElemNC(opt->hist,i);
    if( val < min ) min = val;
    if( val > max ) max = val;
  }
  return max == min || max - min <= zTOL * fabs( min );
}

/* one generation */
static zOptCMAESStatus _zOptCMAESStep(zOptCMAES *opt, int gen, double tol)
{
  int k;
  double dev, min, max;

  for( k=0; k<opt->num; k++ )
    _zOptCMAESSample( opt, k );
  min = zVecElemMin( opt->val, NULL );
  _zOptCMAESSort( opt );
  max = zVecElemMax( opt->val, NULL ); /* including penalties, since points out of the range are not flat. */
  _zOptCMAESUpdate( opt, gen );
  dev = _zOptCMAESDev( opt );
  if( dev <= tol ) return ZOPT_CMAES_CONVERGED;
  if( _zOptCMAESIsFlat( opt, gen, min, max ) )
    return dev <= ZOPT_CMAES_TOL_FLAT ? ZOPT_CMAES_CONVERGED : ZOPT_CMAES_STOPPED;
  if( ( gen + 1 ) % opt->eig_interval == 0 )
    if( !_zOptCMAESEig( opt ) ) return dev <= ZOPT_CMAES_TOL_EQUAL ? ZOPT_CMAES_CONVERGED : ZOPT_CMAES_STOPPED;
  if( _zOptCMAESIsReturning( opt, dev, tol ) ) return ZOPT_CMAES_STOPPED;
  return gen + 1 < opt->gen_max ? ZOPT_CMAES_CONTINUE : ZOPT_CMAES_STOPPED;
}

/* run the evolution strategy once. */
static zOptCMAESStatus _zOptCMAESRun(zOptCMAES *opt, double sigma, double tol, int iter, int *count, double *cost)
{
  int gen;
  zOptCMAESStatus status = ZOPT_CMAES_CONTINUE;

  _zOptCMAESSetParam( opt );
  _zOptCMAESInit( opt, sigma );
  for( gen=0; status==ZOPT_CMAES_CONTINUE; gen++ ){
    if( *count >= iter ) return ZOPT_CMAES_TERMINATED;
    status = _zOptCMAESStep( opt, gen, tol );
    (*count)++;
    *cost += opt->num;
  }
  return status;
}

/* update the best of all evaluated points by that of a run. It returns the true value if a better point is found
 * at a different position from the best one so far. */
static bool _zOptCMAESUpdateBest(zOptCMAES *opt, zOptCMAESStatus status, double tol, bool *is_converged)
{
  int i;
  double d, dist = 0;
  bool is_improved;

  for( i=0; i<opt->dim; i++ )
    if( ( d = fabs( zVecElemNC(opt->run_best,i) - zVecElemNC(opt->best,i) ) ) > dist ) dist = d;
  if( opt->eval == HUGE_VAL )
    is_improved = opt->run_eval < opt->eval;
  else
    is_improved = dist > tol && opt->run_eval < opt->eval - zTOL * fabs( opt->eval );
  if( opt->run_eval < opt->eval ){
    if( is_improved && dist > ZOPT_CMAES_TOL_EQUAL ) *is_converged = false;
    opt->eval = opt->run_eval;
    zVecCopyNC( opt->run_best, opt->best );
  }
  if( status == ZOPT_CMAES_CONVERGED && ( is_improved || dist <= ZOPT_CMAES_TOL_EQUAL ) ) *is_converged = true;
  return is_improved;
}

/* repeat runs in two regimes, i.e., with a doubled number of sample points, and with a small number of sample points
 * and a small step size, so as to balance costs for them, until the best point is not improved any more. */
static int _zOptCMAESTry(zOptCMAES *opt, int iter, double tol, int num, double sigma)
{
  int num_run, num_large, count_double = 0, count_fail = 0, count = 0;
  double sigma_run, cost_first = 0, cost_large = 0, cost_small = 0, *cost;
  bool is_converged = false;
  zOptCMAESStatus status;

  num_run = num_large = num;
  sigma_run = sigma;
  cost = &cost_first;
  opt->run_eval = HUGE_VAL;
  zVecSetAll( opt->mean, 0.5 );
  while( 1 ){
    if( !_zOptCMAESAllocSample( opt, num_run ) ) return -1;
    status = _zOptCMAESRun( opt, sigma_run, tol, iter, &count, cost );
    if( _zOptCMAESUpdateBest( opt, status, tol, &is_converged ) )
      count_fail = 0;
    else
      count_fail++;
    if( status == ZOPT_CMAES_TERMINATED ) break;
    if( count_fail >= ZOPT_CMAES_RESTART_FAIL_MAX ) return is_converged ? count : -1;
    /* restart */
    _zOptCMAESRestart( opt, ZOPT_CMAES_RESTART_POINT * num );
    if( cost_small < cost_large ){
      num_run = num * pow( 0.5 * num_large / num, zSqr( zRandF(0,1) ) );
      num_run = zMax( num_run, num );
      sigma_run = sigma * pow( 10, -2 * zRandF(0,1) );
      cost = &cost_small;
    } else{
      if( count_double < ZOPT_CMAES_DOUBLE_MAX ){
        num_large *= 2;
        count_double++;
      }
      num_run = num_large;
      sigma_run = sigma;
      cost = &cost_large;
    }
    *cost += ZOPT_CMAES_RESTART_POINT * num;
  }
  ZM_ITER_WARN( iter );
  return -1;
}

/* solve an optimization problem by CMA-ES. */
int zOptSolveCMAES(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, int num, double sigma, zVec ans, double *eval)
{
  zOptCMAES opt;
  int ret;

  if( !zVecSizeEqual( min, ans ) || !zVecSizeEqual( max, ans ) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return -1;
  }
  if( num < 2 ){
    ZRUNERROR( ZM_ERR_OPT_CMAES_INVALID_NUM, num );
    return -1;
  }
  if( !( sigma > 0 ) ){
    ZRUNERROR( ZM_ERR_OPT_CMAES_INVALID_SIGMA, sigma );
    return -1;
  }
  if( !_zOptCMAESCreate( &opt, f, util, min, max, num ) ) return -1;
  ZM_ITER_INIT( iter );
  zVecSetAll( opt.best, 0.5 );
  ret = _zOptCMAESTry( &opt, iter, tol, num, sigma );
  _zOptCMAESScale( &opt, opt.best, ans );
  if( eval ) *eval = opt.eval;
  _zOptCMAESDestroy( &opt );
  return ret;
}

/* solve an optimization problem by CMA-ES with default parameters. */
int zOptSolveCMAESDefault(double (* f)(const zVec,void*), void *util, const zVec min, const zVec max, int iter, double tol, zVec ans, double *eval)
{
  int num;

  num = 4 + (int)( 3 * log( zMax( zVecSizeNC(min), 1 ) ) );
  return zOptSolveCMAES( f, util, min, max, iter, tol, num, ZOPT_CMAES_DEFAULT_SIGMA, ans, eval );
}

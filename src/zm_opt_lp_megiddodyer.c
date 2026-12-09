/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_lp_megiddodyer - optimization tools: linear programming based on Megiddo-Dyer algorithm.
 */

#include <zm/zm_opt.h>

/* a linear inequality constraint. */

static double _zLPMegiddoDyerConstraintVal(const zLPMegiddoDyerConstraint *constraint, double x)
{
  return constraint->m * x + constraint->y0;
}

#if DEBUG == 1
static double _zLPMegiddoDyerConstraintInvVal(const zLPMegiddoDyerConstraint *constraint, double y)
{
  return zIsTiny( constraint->m ) ? NAN : ( y - constraint->y0 ) / constraint->m;
}
#endif /* DEBUG */

static bool _zLPMegiddoDyerConstraintIntersection(const zLPMegiddoDyerConstraint *c1, const zLPMegiddoDyerConstraint *c2, double *x, double *y)
{
  double den;

  if( zIsTiny( ( den = c1->m - c2->m ) ) ) return false;
  *x = -( c1->y0 - c2->y0 ) / den;
  *y = ( c1->m * c2->y0 - c2->m * c1->y0 ) / den;
  return true;
}

/* magnitude of the terms of a boundary line at x, to which round-off errors of the value are proportional. */
static double _zLPMegiddoDyerConstraintScale(const zLPMegiddoDyerConstraint *constraint, double x)
{
  return fabs( constraint->m * x ) + fabs( constraint->y0 );
}

/* array of pointers to inequality constraints.
 * zLPMegiddoDyerSolve() and zLPMegiddoDyerSolveDirect() work on arrays of pointers to the constraints
 * in the lists of a problem, from which redundant constraints are removed, so that the problem is kept. */

static double _zLPMegiddoDyerConstraintArrayVal(const zLPMegiddoDyerConstraint **c, int n, double x, bool (* cmp)(double,double), double val_init)
{
  double val, tmp;
  int i;

  val = val_init;
  for( i=0; i<n; i++ )
    if( cmp( ( tmp = _zLPMegiddoDyerConstraintVal( c[i], x ) ), val ) ) val = tmp;
  return val;
}

static double _zLPMegiddoDyerConstraintArrayValGrad(const zLPMegiddoDyerConstraint **c, int n, double x, bool (* cmp)(double,double), double val_init, double *m_min, double *m_max)
{
  double val, tmp, scale, val_scale = 0;
  int i;

  *m_min = HUGE_VAL;
  *m_max =-HUGE_VAL;
  val = val_init;
  for( i=0; i<n; i++ ){
    tmp = _zLPMegiddoDyerConstraintVal( c[i], x );
    scale = _zLPMegiddoDyerConstraintScale( c[i], x );
    /* boundaries are regarded as active at the same time if their values coincide within the
     * tolerance relative to their magnitudes, since a steep boundary amplifies round-off errors. */
    if( zEqual( tmp, val, zTOL * ( 1 + _zMax( scale, val_scale ) ) ) ){
      if( c[i]->m > *m_max ) *m_max = c[i]->m;
      if( c[i]->m < *m_min ) *m_min = c[i]->m;
    } else
    if( cmp( tmp, val ) ){
      val = tmp;
      val_scale = scale;
      *m_min = *m_max = c[i]->m;
    }
  }
  return val;
}

/* check if a point (x,y) satisfies all constraints in an array, where sgn=1 for upperbounds
 * and sgn=-1 for lowerbounds. The tolerance of each constraint is relative to the magnitudes
 * of the terms, since a steep boundary amplifies round-off errors. */
static bool _zLPMegiddoDyerConstraintArrayIsFeasible(const zLPMegiddoDyerConstraint **c, int n, double x, double y, double sgn)
{
  int i;

  for( i=0; i<n; i++ )
    if( sgn * ( y - _zLPMegiddoDyerConstraintVal( c[i], x ) ) > zTOL * ( 1 + _zLPMegiddoDyerConstraintScale( c[i], x ) ) ) return false;
  return true;
}

/* the constraint of a pair (c1,c2) to be kept in the region on the right (to_right=true) or left
 * (to_right=false) of their intersection, where the other is redundant. cmp is zIsGreater for
 * upperbounds and zIsLess for lowerbounds. */
static const zLPMegiddoDyerConstraint *_zLPMegiddoDyerConstraintPairRemain(const zLPMegiddoDyerConstraint *c1, const zLPMegiddoDyerConstraint *c2, bool to_right, bool (* cmp)(double,double))
{
  return ( to_right ? cmp( c1->m, c2->m ) : cmp( c2->m, c1->m ) ) ? c2 : c1;
}

/* make pairs of constraints in an array c of n constraints, which are put as (c[0],c[1]), (c[2],c[3]), ...
 * at the head of the array, and the x-coordinates of their intersections are put to pair_x. A pair of
 * parallel constraints and a pair intersecting outside of the region (x_min,x_max) are resolved at once
 * by discarding the redundant one, and the other is paired again. A discarded constraint is replaced by
 * the last one in the array. cmp is zIsGreater for upperbounds and zIsLess for lowerbounds.
 * It returns the number of pairs. At most one constraint remains unpaired. */
static int _zLPMegiddoDyerConstraintArrayPair(const zLPMegiddoDyerConstraint **c, int *n, double *pair_x, double x_min, double x_max, bool (* cmp)(double,double))
{
  int i, np = 0;
  double x, y;

  while( *n - ( i = 2 * np ) >= 2 ){
    if( !_zLPMegiddoDyerConstraintIntersection( c[i], c[i+1], &x, &y ) ){
      if( cmp( c[i]->y0, c[i+1]->y0 ) ) c[i] = c[i+1];
    } else
    if( x <= x_min ){
      c[i] = _zLPMegiddoDyerConstraintPairRemain( c[i], c[i+1], true, cmp );
    } else
    if( x >= x_max ){
      c[i] = _zLPMegiddoDyerConstraintPairRemain( c[i], c[i+1], false, cmp );
    } else{
      pair_x[np++] = x;
      continue;
    }
    c[i+1] = c[--(*n)];
  }
  return np;
}

/* discard the redundant constraint of each pair intersecting on the left (to_right=true) or right
 * (to_right=false) of xm, and dissolve all pairs. */
static void _zLPMegiddoDyerConstraintArrayDiscard(const zLPMegiddoDyerConstraint **c, int *n, int np, const double *pair_x, double xm, bool to_right, bool (* cmp)(double,double))
{
  int i, k = 0;

  for( i=0; i<np; i++ ){
    if( to_right ? pair_x[i] <= xm : pair_x[i] >= xm )
      c[k++] = _zLPMegiddoDyerConstraintPairRemain( c[2*i], c[2*i+1], to_right, cmp );
    else{
      c[k++] = c[2*i];
      c[k++] = c[2*i+1];
    }
  }
  for( i=2*np; i<*n; i++ ) c[k++] = c[i];
  *n = k;
}

/* workspace of Megiddo-Dyer algorithm. */
typedef struct{
  const zLPMegiddoDyerConstraint **upperbound;
  const zLPMegiddoDyerConstraint **lowerbound;
  int nu; /* number of upperbounds */
  int nl; /* number of lowerbounds */
  int npu; /* number of pairs of upperbounds */
  int npl; /* number of pairs of lowerbounds */
  double x_min;
  double x_max;
  double *pair_x; /* x-coordinates of intersections of pairs of upperbounds followed by those of lowerbounds */
  double *median_x; /* copy of pair_x to find the median */
} _zLPMegiddoDyerWork;

/* create a workspace of Megiddo-Dyer algorithm, which has pointers to constraints of a problem. */
static bool _zLPMegiddoDyerWorkCreate(_zLPMegiddoDyerWork *work, const zLPMegiddoDyer *lp)
{
  zLPMegiddoDyerConstraintListCell *cp;
  int n;

  work->nu = zListSize( &lp->upperbound );
  work->nl = zListSize( &lp->lowerbound );
  work->npu = work->npl = 0;
  work->x_min = lp->x_min;
  work->x_max = lp->x_max;
  /* the number of pairs is at most a half of the number of constraints. */
  n = ( work->nu + work->nl ) / 2 + 1;
  work->upperbound = zAlloc( const zLPMegiddoDyerConstraint*, work->nu + work->nl + 1 );
  work->pair_x = zAlloc( double, n );
  work->median_x = zAlloc( double, n );
  if( !work->upperbound || !work->pair_x || !work->median_x ){
    ZALLOCERROR();
    zFree( work->upperbound );
    zFree( work->pair_x );
    zFree( work->median_x );
    return false;
  }
  work->lowerbound = work->upperbound + work->nu;
  n = 0;
  zListForEach( &lp->upperbound, cp ) work->upperbound[n++] = &cp->data;
  n = 0;
  zListForEach( &lp->lowerbound, cp ) work->lowerbound[n++] = &cp->data;
  return true;
}

/* destroy a workspace of Megiddo-Dyer algorithm. */
static void _zLPMegiddoDyerWorkDestroy(_zLPMegiddoDyerWork *work)
{
  zFree( work->upperbound );
  zFree( work->pair_x );
  zFree( work->median_x );
}

static double _zLPMegiddoDyerWorkLowerboundVal(const _zLPMegiddoDyerWork *work, double x)
{
  return _zLPMegiddoDyerConstraintArrayVal( work->lowerbound, work->nl, x, zIsGreater,-HUGE_VAL );
}
static double _zLPMegiddoDyerWorkUpperboundValGrad(const _zLPMegiddoDyerWork *work, double x, double *m_min, double *m_max)
{
  return _zLPMegiddoDyerConstraintArrayValGrad( work->upperbound, work->nu, x, zIsLess, HUGE_VAL, m_min, m_max );
}
static double _zLPMegiddoDyerWorkLowerboundValGrad(const _zLPMegiddoDyerWork *work, double x, double *m_min, double *m_max)
{
  return _zLPMegiddoDyerConstraintArrayValGrad( work->lowerbound, work->nl, x, zIsGreater,-HUGE_VAL, m_min, m_max );
}

/* make pairs of upperbounds and lowerbounds. */
static void _zLPMegiddoDyerWorkPair(_zLPMegiddoDyerWork *work)
{
  work->npu = _zLPMegiddoDyerConstraintArrayPair( work->upperbound, &work->nu, work->pair_x, work->x_min, work->x_max, zIsGreater );
  work->npl = _zLPMegiddoDyerConstraintArrayPair( work->lowerbound, &work->nl, work->pair_x + work->npu, work->x_min, work->x_max, zIsLess );
}

/* comparison of x-coordinates of intersections of pairs for the median selection. */
static int _zLPMegiddoDyerCompareX(void *x1, void *x2, void *dummy)
{
  if( *(double *)x1 > *(double *)x2 ) return 1;
  if( *(double *)x1 < *(double *)x2 ) return -1;
  return 0;
}

/* the median of x-coordinates of intersections of all pairs of upperbounds and lowerbounds.
 * zQuickMedian() takes linear time also for values sorted in advance or in a V-shape, which come
 * from constraints along the boundary of a convex polygon. */
static double _zLPMegiddoDyerWorkPairMedian(_zLPMegiddoDyerWork *work)
{
  int n;

  memcpy( work->median_x, work->pair_x, sizeof(double) * ( n = work->npu + work->npl ) );
  return *(double *)zQuickMedian( work->median_x, n, sizeof(double), _zLPMegiddoDyerCompareX, NULL );
}

/* discard redundant constraints of pairs intersecting on the left (to_right=true) or right
 * (to_right=false) of xm, and dissolve all pairs. */
static void _zLPMegiddoDyerWorkDiscard(_zLPMegiddoDyerWork *work, double xm, bool to_right)
{
  _zLPMegiddoDyerConstraintArrayDiscard( work->upperbound, &work->nu, work->npu, work->pair_x, xm, to_right, zIsGreater );
  _zLPMegiddoDyerConstraintArrayDiscard( work->lowerbound, &work->nl, work->npl, work->pair_x + work->npu, xm, to_right, zIsLess );
  work->npu = work->npl = 0;
}

#define ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED 0x01
#define ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED 0x02
#define ZM_LP_MEGIDDO_DYER_DETERMINATE        0x04

#define ZM_LP_MEGIDDO_DYER_X_BOUNDED ( ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED | ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED )

/* initialize properties for Megiddo-Dyer algorithm. */
void zLPMegiddoDyerInit(zLPMegiddoDyer *lp)
{
  zListInit( &lp->upperbound );
  zListInit( &lp->lowerbound );
  lp->cost_c1 = lp->cost_c2 = 0;
  lp->x_min =-HUGE_VAL;
  lp->x_max = HUGE_VAL;
  lp->mu_min = lp->ml_min = HUGE_VAL;
  lp->mu_max = lp->ml_max =-HUGE_VAL;
  lp->feasibility_flag = 0;
}

/* destroy properties for Megiddo-Dyer algorithm. */
void zLPMegiddoDyerDestroy(zLPMegiddoDyer *lp)
{
  zListDestroy( zLPMegiddoDyerConstraintListCell, &lp->upperbound );
  zListDestroy( zLPMegiddoDyerConstraintListCell, &lp->lowerbound );
}

/* set coefficients of cost function for Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerSetCostCoefficient(zLPMegiddoDyer *lp, double c1, double c2)
{
  if( zIsTiny( ( lp->cost_c2 = c2 ) ) ){
    ZRUNERROR( ZM_ERR_OPT_LP2_INVALID_COSTFUNC );
    return false;
  }
  lp->cost_c1 = c1;
  return true;
}

static double _zLPMegiddoDyerXYToX2(const zLPMegiddoDyer *lp, double x, double y)
{
  return ( y - lp->cost_c1 * x ) / lp->cost_c2;
}

/* add a linear inequality constraint to a linear programming problem to be solved by Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerAddConstraint(zLPMegiddoDyer *lp, double a1, double a2, double b)
{
  zLPMegiddoDyerConstraintListCell *cp;
  double x_tmp;

  if( zIsTiny( a2 ) ){
    if( zIsTiny( a1 ) ){
      ZRUNWARN( ZM_ERR_OPT_LP2_INVALID_CONSTRAINT );
      return false;
    }
    x_tmp = b / a1;
    if( a1 < 0 && x_tmp > lp->x_min ){
      if( ( lp->x_min = x_tmp ) > lp->x_max ){
        ZRUNERROR( ZM_ERR_OPT_UNSOLVABLE );
        return false;
      }
    } else
    if( a1 > 0 && x_tmp < lp->x_max ){
      if( ( lp->x_max = x_tmp ) < lp->x_min ){
        ZRUNERROR( ZM_ERR_OPT_UNSOLVABLE );
        return false;
      }
    }
    lp->feasibility_flag |= ZM_LP_MEGIDDO_DYER_DETERMINATE;
    return true;
  }
  if( zIsTiny( lp->cost_c2 ) ){
    ZRUNERROR( ZM_ERR_OPT_LP2_INVALID_COSTFUNC );
    return false;
  }
  if( !( cp = zAlloc( zLPMegiddoDyerConstraintListCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  a2 /= lp->cost_c2;
  if( !zIsTiny( cp->data.m = lp->cost_c1 - a1 / a2 ) )
    lp->feasibility_flag |= ZM_LP_MEGIDDO_DYER_DETERMINATE;
  cp->data.y0 = b / a2;
  if( a2 > 0 ){
    zListInsertHead( &lp->upperbound, cp );
    if( cp->data.m > lp->mu_max ) lp->mu_max = cp->data.m;
    if( cp->data.m < lp->mu_min ) lp->mu_min = cp->data.m;
  } else{
    zListInsertHead( &lp->lowerbound, cp );
    if( cp->data.m > lp->ml_max ) lp->ml_max = cp->data.m;
    if( cp->data.m < lp->ml_min ) lp->ml_min = cp->data.m;
  }
  /* check if the feasible solution is bounded */
  if( lp->ml_max > 0 ||
      ( !zListIsEmpty( &lp->lowerbound ) && lp->x_max < HUGE_VAL ) ||
      ( !zListIsEmpty( &lp->upperbound ) && !zListIsEmpty( &lp->lowerbound ) && lp->mu_min < lp->ml_max ) )
    lp->feasibility_flag |= ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED;
  if( lp->ml_min < 0 ||
      ( !zListIsEmpty( &lp->lowerbound ) && lp->x_min >-HUGE_VAL ) ||
      ( !zListIsEmpty( &lp->upperbound ) && !zListIsEmpty( &lp->lowerbound ) && lp->mu_max > lp->ml_min ) )
    lp->feasibility_flag |= ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED;
  return true;
}

#if DEBUG == 1 /* -v-v-v- for debug -v-v-v- */

static double _zLPMegiddoDyerConstraintListVal(const zLPMegiddoDyerConstraintList *list, double x, bool (* cmp)(double,double), double val_init)
{
  zLPMegiddoDyerConstraintListCell *cp;
  double val, tmp;

  val = val_init;
  zListForEach( list, cp )
    if( cmp( ( tmp = _zLPMegiddoDyerConstraintVal( &cp->data, x ) ), val ) ) val = tmp;
  return val;
}

static void _zLPMegiddoDyerOutputBoundaryLine(FILE *fp, zLPMegiddoDyerConstraint *constraint, double x_left, double x_right, double y_bottom, double y_top)
{
  double x1, y1, x2, y2;

  y1 = _zLPMegiddoDyerConstraintVal( constraint, ( x1 = x_left ) );
  y2 = _zLPMegiddoDyerConstraintVal( constraint, ( x2 = x_right ) );
  if( y1 < y_bottom && y2 > y_bottom ) x1 = _zLPMegiddoDyerConstraintInvVal( constraint, ( y1 = y_bottom ) );
  if( y1 > y_top    && y2 < y_top    ) x1 = _zLPMegiddoDyerConstraintInvVal( constraint, ( y1 = y_top    ) );
  if( y1 < y_top    && y2 > y_top    ) x2 = _zLPMegiddoDyerConstraintInvVal( constraint, ( y2 = y_top    ) );
  if( y1 > y_bottom && y2 < y_bottom ) x2 = _zLPMegiddoDyerConstraintInvVal( constraint, ( y2 = y_bottom ) );
  fprintf( fp, "%g %g\n%g %g\n\n", x1, y1, x2, y2 );
}

static void _zLPMegiddoDyerOutputBoundarySet(zLPMegiddoDyerConstraintList *list, double x_left, double x_right, double y_bottom, double y_top, const char *filename)
{
  zLPMegiddoDyerConstraintListCell *cp;
  FILE *fp;

  if( zListIsEmpty( list ) ) return;
  fp = fopen( filename, "w" );
  zListForEach( list, cp )
    _zLPMegiddoDyerOutputBoundaryLine( fp, &cp->data, x_left, x_right, y_bottom, y_top );
  fclose( fp );
}

static void _zLPMegiddoDyerOutputBoundaryFunc(zLPMegiddoDyerConstraintList *list, double x_left, double x_right, int div, bool (*cmp)(double,double), double val_init, const char *filename)
{
  FILE *fp;
  double x;
  int i;

  if( zListIsEmpty( list ) ) return;
  fp = fopen( filename, "w" );
  for( i=0; i<div; i++ ){
    x = x_left + ( x_right - x_left ) * i / div;
    fprintf( fp, "%g %g\n", x, _zLPMegiddoDyerConstraintListVal( list, x, cmp, val_init ) );
  }
  fclose( fp );
}

static void _zLPMegiddoDyerOutputBoundary(zLPMegiddoDyer *lp, double x_left, double x_right, double y_bottom, double y_top)
{
  const int div = 100;

  _zLPMegiddoDyerOutputBoundarySet( &lp->upperbound, x_left, x_right, y_bottom, y_top, "us" );
  _zLPMegiddoDyerOutputBoundaryFunc( &lp->upperbound, x_left, x_right, div, zIsLess, HUGE_VAL, "ub" );
  _zLPMegiddoDyerOutputBoundarySet( &lp->lowerbound, x_left, x_right, y_bottom, y_top, "ls" );
  _zLPMegiddoDyerOutputBoundaryFunc( &lp->lowerbound, x_left, x_right, div, zIsGreater,-HUGE_VAL, "lb" );
}

static void _zLPMegiddoDyerOutputPoint(double x, double y, const char *filename)
{
  FILE *fp;

  fp = fopen( filename, "w" );
  fprintf( fp, "%g %g\n", x, y );
  fclose( fp );
}

static void _zLPMegiddoDyerOutputValGrad(double x, double y, double m_min, double m_max, double x_left, double x_right, double y_bottom, double y_top, const char *filename)
{
  FILE *fp;
  zLPMegiddoDyerConstraint c;

  fp = fopen( filename, "w" );
  c.m  = m_min;
  c.y0 = y - m_min * x;
  _zLPMegiddoDyerOutputBoundaryLine( fp, &c, x_left, x_right, y_bottom, y_top );
  c.m  = m_max;
  c.y0 = y - m_max * x;
  _zLPMegiddoDyerOutputBoundaryLine( fp, &c, x_left, x_right, y_bottom, y_top );
  fclose( fp );
}

#endif /* DEBUG */ /* -^-^-^- for debug -^-^-^- */

static bool _zLPMegiddoDyerWorkXYIsFeasible(const _zLPMegiddoDyerWork *work, double x, double y)
{
  return x >= work->x_min - zTOL && x <= work->x_max + zTOL &&
         _zLPMegiddoDyerConstraintArrayIsFeasible( work->upperbound, work->nu, x, y, 1 ) &&
         _zLPMegiddoDyerConstraintArrayIsFeasible( work->lowerbound, work->nl, x, y, -1 );
}

static bool _zLPMegiddoDyerTestAndUpdateDirect(const _zLPMegiddoDyerWork *work, double *x, double *y, double test_x, double test_y)
{
  if( !_zLPMegiddoDyerWorkXYIsFeasible( work, test_x, test_y ) || test_y > *y ) return false;
  *x = test_x;
  *y = test_y;
  return true;
}

/* solve a problem directly by checking all intersections of the remaining constraints. */
static bool _zLPMegiddoDyerSolveDirect(const _zLPMegiddoDyerWork *work, double *x, double *y)
{
  double _x, _y;
  int i, j;
  bool has_solution = false;

  *x = NAN;
  *y = HUGE_VAL;
  /* upperbound vs lowerbound */
  for( i=0; i<work->nu; i++ )
    for( j=0; j<work->nl; j++ ){
      if( !_zLPMegiddoDyerConstraintIntersection( work->upperbound[i], work->lowerbound[j], &_x, &_y ) ) continue;
      if( _zLPMegiddoDyerTestAndUpdateDirect( work, x, y, _x, _y ) ) has_solution = true;
    }
  /* lowerbound vs lowerbound */
  for( i=0; i<work->nl; i++ )
    for( j=i+1; j<work->nl; j++ ){
      if( !_zLPMegiddoDyerConstraintIntersection( work->lowerbound[i], work->lowerbound[j], &_x, &_y ) ) continue;
      if( _zLPMegiddoDyerTestAndUpdateDirect( work, x, y, _x, _y ) ) has_solution = true;
    }
  /* minimum x-boundary */
  if( ( _x = work->x_min ) != -HUGE_VAL ){
    _y = _zLPMegiddoDyerWorkLowerboundVal( work, _x );
    if( _zLPMegiddoDyerTestAndUpdateDirect( work, x, y, _x, _y ) ) has_solution = true;
  }
  /* maximum x-boundary */
  if( ( _x = work->x_max ) != HUGE_VAL ){
    _y = _zLPMegiddoDyerWorkLowerboundVal( work, _x );
    if( _zLPMegiddoDyerTestAndUpdateDirect( work, x, y, _x, _y ) ) has_solution = true;
  }
  return has_solution;
}

typedef enum{
  ZM_LP_MEGIDDO_DYER_UPDATE_XMIN,
  ZM_LP_MEGIDDO_DYER_UPDATE_XMAX,
  ZM_LP_MEGIDDO_DYER_UNSOLVABLE,
  ZM_LP_MEGIDDO_DYER_FOUND_OPTIMUM,
  ZM_LP_MEGIDDO_DYER_FEW_CONSTRAINTS /* at most one upperbound and one lowerbound remain unpaired */
} zLPMegiddoDyerUpdateCode;

/* narrow the region to the right of xm, and discard redundant constraints in the region. */
static zLPMegiddoDyerUpdateCode _zLPMegiddoDyerUpdateXMin(_zLPMegiddoDyerWork *work, double xm)
{
  _zLPMegiddoDyerWorkDiscard( work, ( work->x_min = xm ), true );
  return ZM_LP_MEGIDDO_DYER_UPDATE_XMIN;
}

/* narrow the region to the left of xm, and discard redundant constraints in the region. */
static zLPMegiddoDyerUpdateCode _zLPMegiddoDyerUpdateXMax(_zLPMegiddoDyerWork *work, double xm)
{
  _zLPMegiddoDyerWorkDiscard( work, ( work->x_max = xm ), false );
  return ZM_LP_MEGIDDO_DYER_UPDATE_XMAX;
}

static zLPMegiddoDyerUpdateCode _zLPMegiddoDyerFoundOptimum(double *x, double *y, double xo, double yo)
{
  *x = xo;
  *y = yo;
  return ZM_LP_MEGIDDO_DYER_FOUND_OPTIMUM;
}

/* one iteration of Megiddo-Dyer algorithm. The test point is the median of x-coordinates of intersections
 * of all pairs of upperbounds and lowerbounds, so that at least a quarter of the constraints are discarded.
 * Pairs of parallel constraints and pairs intersecting outside the current region, the latter of which are
 * resolved beforehand since the median has to be chosen within the region, are resolved at once by
 * discarding one of them in making pairs. */
static zLPMegiddoDyerUpdateCode _zLPMegiddoDyerUpdateXRegion(_zLPMegiddoDyerWork *work, double *x, double *y)
{
  double xm, yu, yl, mu_min, mu_max, ml_min, ml_max;

  _zLPMegiddoDyerWorkPair( work );
  if( work->npu == 0 && work->npl == 0 ) return ZM_LP_MEGIDDO_DYER_FEW_CONSTRAINTS;
  xm = _zLPMegiddoDyerWorkPairMedian( work );
  yu = _zLPMegiddoDyerWorkUpperboundValGrad( work, xm, &mu_min, &mu_max );
  yl = _zLPMegiddoDyerWorkLowerboundValGrad( work, xm, &ml_min, &ml_max );
  if( yl > yu ){
    if( ml_max < mu_min ){
      return _zLPMegiddoDyerUpdateXMin( work, xm );
    } else
    if( ml_min > mu_max ){
      return _zLPMegiddoDyerUpdateXMax( work, xm );
    }
    return ZM_LP_MEGIDDO_DYER_UNSOLVABLE;
  } else
  if( yl < yu ){
    if( ml_max < 0 ){
      return _zLPMegiddoDyerUpdateXMin( work, xm );
    } else
    if( ml_min > 0 ){
      return _zLPMegiddoDyerUpdateXMax( work, xm );
    }
    return _zLPMegiddoDyerFoundOptimum( x, y, xm, yl );
  }
  if( ml_max < 0 && ml_max <= mu_min ){
    return _zLPMegiddoDyerUpdateXMin( work, xm );
  } else
  if( ml_min > 0 && ml_min >= mu_max ){
    return _zLPMegiddoDyerUpdateXMax( work, xm );
  }
  return _zLPMegiddoDyerFoundOptimum( x, y, xm, yl );
}

static bool _zLPMegiddoDyerCheckFeasibility(const zLPMegiddoDyer *lp)
{
  if( ( lp->feasibility_flag & ZM_LP_MEGIDDO_DYER_X_BOUNDED ) != ZM_LP_MEGIDDO_DYER_X_BOUNDED ){
    ZRUNERROR( ZM_ERR_OPT_INFINITESOLUTION );
    return false;
  }
  if( !( lp->feasibility_flag & ZM_LP_MEGIDDO_DYER_DETERMINATE ) ){
    ZRUNERROR( ZM_ERR_OPT_NONUNIQUE );
    return false;
  }
  return true;
}

/* solve a linear programming problem by Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerSolve(const zLPMegiddoDyer *lp, double *x1, double *x2, double *cost)
{
  _zLPMegiddoDyerWork work;
  double _cost;
  bool ret = false;

  *x1 = *x2 = NAN;
  if( !_zLPMegiddoDyerCheckFeasibility( lp ) ) return false;
  if( !cost ) cost = &_cost;
  if( !_zLPMegiddoDyerWorkCreate( &work, lp ) ) return false;
  while( work.nu + work.nl > 4 ){
    switch( _zLPMegiddoDyerUpdateXRegion( &work, x1, cost ) ){
    case ZM_LP_MEGIDDO_DYER_FOUND_OPTIMUM:
      goto ZM_LP_MEGIDDO_DYER_FOUND_SOLUTION;
    case ZM_LP_MEGIDDO_DYER_UNSOLVABLE:
      ZRUNERROR( ZM_ERR_OPT_UNSOLVABLE );
      goto TERMINATE;
    case ZM_LP_MEGIDDO_DYER_FEW_CONSTRAINTS:
      goto ZM_LP_MEGIDDO_DYER_SOLVE_DIRECTLY;
    default: ;
    }
  }
 ZM_LP_MEGIDDO_DYER_SOLVE_DIRECTLY:
  if( !_zLPMegiddoDyerSolveDirect( &work, x1, cost ) ) goto TERMINATE;
 ZM_LP_MEGIDDO_DYER_FOUND_SOLUTION:
  *x2 = _zLPMegiddoDyerXYToX2( lp, *x1, *cost );
  ret = true;
 TERMINATE:
  _zLPMegiddoDyerWorkDestroy( &work );
  return ret;
}

/* solve a linear programming problem directly by checking all intersections of boundaries of linear inequality constraints. */
bool zLPMegiddoDyerSolveDirect(const zLPMegiddoDyer *lp, double *x1, double *x2, double *cost)
{
  _zLPMegiddoDyerWork work;
  double _cost;
  bool ret = false;

  *x1 = *x2 = NAN;
  if( !_zLPMegiddoDyerCheckFeasibility( lp ) ) return false;
  if( !cost ) cost = &_cost;
  if( !_zLPMegiddoDyerWorkCreate( &work, lp ) ) return false;
  if( !_zLPMegiddoDyerSolveDirect( &work, x1, cost ) ){
    ZRUNERROR( ZM_ERR_OPT_UNSOLVABLE );
  } else{
    *x2 = _zLPMegiddoDyerXYToX2( lp, *x1, *cost );
    ret = true;
  }
  _zLPMegiddoDyerWorkDestroy( &work );
  return ret;
}

#if DEBUG == 1
/* read a linear programming problem from a file for Megiddo-Dyer algorithm. */
zLPMegiddoDyer *zLPMegiddoDyerReadFile(zLPMegiddoDyer *lp, const char *filename)
{
  FILE *fp;
  int nc, i;
  double a1, a2, b;
  zLPMegiddoDyer *retval = NULL;

  if( !( fp = fopen( filename, "rb" ) ) ){
    ZOPENERROR( filename );
    return NULL;
  }
  zLPMegiddoDyerInit( lp );
  if( fread( &lp->cost_c1, sizeof(double), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
  if( fread( &lp->cost_c2, sizeof(double), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
  if( fread( &nc, sizeof(int), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
  for( i=0; i<nc; i++ ){
    if( fread( &a1, sizeof(double), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
    if( fread( &a2, sizeof(double), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
    if( fread( &b,  sizeof(double), 1, fp ) != 1 ) goto ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE;
    zLPMegiddoDyerAddConstraint( lp, a1, a2, b );
  }
  retval = lp;
 ZM_LP_MEGIDDO_DYER_READ_FILE_TERMINATE:
  fclose( fp );
  return retval;
}

/* write a linear programming problem to a file for Megiddo-Dyer algorithm. */
zLPMegiddoDyer *zLPMegiddoDyerWriteFile(zLPMegiddoDyer *lp, const char *filename)
{
  FILE *fp;
  int nc;
  double a1, a2, b;
  zLPMegiddoDyerConstraintListCell *cp;

  if( !( fp = fopen( filename, "wb" ) ) ){
    ZOPENERROR( filename );
    return NULL;
  }
  fwrite( &lp->cost_c1, sizeof(double), 1, fp );
  fwrite( &lp->cost_c2, sizeof(double), 1, fp );
  nc = zListSize(&lp->upperbound) + zListSize(&lp->lowerbound);
  fwrite( &nc, sizeof(int), 1, fp );
  zListForEach( &lp->upperbound, cp ){
    a1 =-cp->data.m;
    a2 = 1.0;
    b  = cp->data.y0;
    fwrite( &a1, sizeof(double), 1, fp );
    fwrite( &a2, sizeof(double), 1, fp );
    fwrite( &b,  sizeof(double), 1, fp );
  }
  zListForEach( &lp->lowerbound, cp ){
    a1 = cp->data.m;
    a2 =-1.0;
    b  =-cp->data.y0;
    fwrite( &a1, sizeof(double), 1, fp );
    fwrite( &a2, sizeof(double), 1, fp );
    fwrite( &b,  sizeof(double), 1, fp );
  }
  fclose( fp );
  return lp;
}

/* write a linear programming problem to a file in an ASCII format for Megiddo-Dyer algorithm. */
zLPMegiddoDyer *zLPMegiddoDyerWriteFileASCII(zLPMegiddoDyer *lp, const char *filename)
{
  FILE *fp;
  zLPMegiddoDyerConstraintListCell *cp;

  if( !( fp = fopen( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return NULL;
  }
  fprintf( fp, "%g %g\n", lp->cost_c1, lp->cost_c2 );
  fprintf( fp, "%d\n", zListSize(&lp->upperbound) + zListSize(&lp->lowerbound) );
  zListForEach( &lp->upperbound, cp ){
    fprintf( fp, "%g 1.0 %g\n", -cp->data.m, cp->data.y0 );
  }
  zListForEach( &lp->lowerbound, cp ){
    fprintf( fp, "%g -1.0 %g\n", cp->data.m,-cp->data.y0 );
  }
  fclose( fp );
  return lp;
}
#endif /* DEBUG */

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_lp_megiddodyer - optimization tools: linear programming based on Megiddo-Dyer algorithm.
 */

#include <zm/zm_opt.h>

/* boundary line of a linear inequality constraint normalized with the cost function.
 * With y = c1 x1 + c2 x2 and x = x1, a constraint a1 x1 + a2 x2 <= b is transformed to
 * y <= m x + y0 (an upperbound) if a2/c2 > 0, or y >= m x + y0 (a lowerbound) if a2/c2 < 0,
 * where m = c1 - a1 c2 / a2 and y0 = b c2 / a2. */
typedef struct{
  double m;
  double y0;
} _zLPMegiddoDyerBoundaryLine;

static double _zLPMegiddoDyerBoundaryVal(const _zLPMegiddoDyerBoundaryLine *constraint, double x)
{
  return constraint->m * x + constraint->y0;
}

#if DEBUG == 1
static double _zLPMegiddoDyerBoundaryInvVal(const _zLPMegiddoDyerBoundaryLine *constraint, double y)
{
  return zIsTiny( constraint->m ) ? NAN : ( y - constraint->y0 ) / constraint->m;
}
#endif /* DEBUG */

static bool _zLPMegiddoDyerBoundaryIntersection(const _zLPMegiddoDyerBoundaryLine *c1, const _zLPMegiddoDyerBoundaryLine *c2, double *x, double *y)
{
  double den;

  if( zIsTiny( ( den = c1->m - c2->m ) ) ) return false;
  *x = -( c1->y0 - c2->y0 ) / den;
  *y = ( c1->m * c2->y0 - c2->m * c1->y0 ) / den;
  return true;
}

/* magnitude of the terms of a boundary line at x, to which round-off errors of the value are proportional. */
static double _zLPMegiddoDyerBoundaryScale(const _zLPMegiddoDyerBoundaryLine *constraint, double x)
{
  return fabs( constraint->m * x ) + fabs( constraint->y0 );
}

/* array of pointers to boundary lines.
 * zLPMegiddoDyerSolve() and zLPMegiddoDyerSolveDirect() work on arrays of pointers to the boundary lines
 * normalized from the constraints of a problem, from which redundant ones are removed, so that the
 * problem is kept. */

static double _zLPMegiddoDyerBoundaryArrayVal(const _zLPMegiddoDyerBoundaryLine **c, int n, double x, bool (* cmp)(double,double), double val_init)
{
  double val, tmp;
  int i;

  val = val_init;
  for( i=0; i<n; i++ )
    if( cmp( ( tmp = _zLPMegiddoDyerBoundaryVal( c[i], x ) ), val ) ) val = tmp;
  return val;
}

/* value and range of gradients of the boundary of the region defined by constraints in an array at x,
 * where cmp is zIsLess and sgn=1 for upperbounds, and cmp is zIsGreater and sgn=-1 for lowerbounds.
 * Each value has a tolerance relative to the magnitudes of the terms, since a steep boundary amplifies
 * round-off errors. The boundary is found first with the values loosened by the tolerances, and then,
 * constraints that reach it within their own tolerances are regarded as active at the same time. The
 * value is taken from the active constraint with the smallest magnitude, which is the most accurate. */
static double _zLPMegiddoDyerBoundaryArrayValGrad(const _zLPMegiddoDyerBoundaryLine **c, int n, double x, bool (* cmp)(double,double), double sgn, double *m_min, double *m_max)
{
  double val, bound, tmp, scale, scale_min = HUGE_VAL;
  int i;

  *m_min = HUGE_VAL;
  *m_max =-HUGE_VAL;
  val = bound = sgn * HUGE_VAL;
  for( i=0; i<n; i++ ){
    tmp = _zLPMegiddoDyerBoundaryVal( c[i], x ) + sgn * zTOL * ( 1 + _zLPMegiddoDyerBoundaryScale( c[i], x ) );
    if( cmp( tmp, bound ) ) bound = tmp;
  }
  for( i=0; i<n; i++ ){
    tmp = _zLPMegiddoDyerBoundaryVal( c[i], x );
    scale = _zLPMegiddoDyerBoundaryScale( c[i], x );
    if( cmp( bound, tmp - sgn * zTOL * ( 1 + scale ) ) ) continue; /* inactive */
    if( c[i]->m > *m_max ) *m_max = c[i]->m;
    if( c[i]->m < *m_min ) *m_min = c[i]->m;
    if( scale < scale_min ){
      scale_min = scale;
      val = tmp;
    }
  }
  return val;
}

/* check if a point (x,y) satisfies all constraints in an array, where sgn=1 for upperbounds
 * and sgn=-1 for lowerbounds. The tolerance of each constraint is relative to the magnitudes
 * of the terms, since a steep boundary amplifies round-off errors. */
static bool _zLPMegiddoDyerBoundaryArrayIsFeasible(const _zLPMegiddoDyerBoundaryLine **c, int n, double x, double y, double sgn)
{
  int i;

  for( i=0; i<n; i++ )
    if( sgn * ( y - _zLPMegiddoDyerBoundaryVal( c[i], x ) ) > zTOL * ( 1 + _zLPMegiddoDyerBoundaryScale( c[i], x ) ) ) return false;
  return true;
}

/* the constraint of a pair (c1,c2) to be kept in the region on the right (to_right=true) or left
 * (to_right=false) of their intersection, where the other is redundant. cmp is zIsGreater for
 * upperbounds and zIsLess for lowerbounds. */
static const _zLPMegiddoDyerBoundaryLine *_zLPMegiddoDyerBoundaryPairRemain(const _zLPMegiddoDyerBoundaryLine *c1, const _zLPMegiddoDyerBoundaryLine *c2, bool to_right, bool (* cmp)(double,double))
{
  return ( to_right ? cmp( c1->m, c2->m ) : cmp( c2->m, c1->m ) ) ? c2 : c1;
}

/* make pairs of constraints in an array c of n constraints, which are put as (c[0],c[1]), (c[2],c[3]), ...
 * at the head of the array, and the x-coordinates of their intersections are put to pair_x. A pair of
 * parallel constraints and a pair intersecting outside of the region (x_min,x_max) are resolved at once
 * by discarding the redundant one, and the other is paired again. A discarded constraint is replaced by
 * the last one in the array. cmp is zIsGreater for upperbounds and zIsLess for lowerbounds.
 * It returns the number of pairs. At most one constraint remains unpaired. */
static int _zLPMegiddoDyerBoundaryArrayPair(const _zLPMegiddoDyerBoundaryLine **c, int *n, double *pair_x, double x_min, double x_max, bool (* cmp)(double,double))
{
  int i, np = 0;
  double x, y;

  while( *n - ( i = 2 * np ) >= 2 ){
    if( !_zLPMegiddoDyerBoundaryIntersection( c[i], c[i+1], &x, &y ) ){
      if( cmp( c[i]->y0, c[i+1]->y0 ) ) c[i] = c[i+1];
    } else
    if( x <= x_min ){
      c[i] = _zLPMegiddoDyerBoundaryPairRemain( c[i], c[i+1], true, cmp );
    } else
    if( x >= x_max ){
      c[i] = _zLPMegiddoDyerBoundaryPairRemain( c[i], c[i+1], false, cmp );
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
static void _zLPMegiddoDyerBoundaryArrayDiscard(const _zLPMegiddoDyerBoundaryLine **c, int *n, int np, const double *pair_x, double xm, bool to_right, bool (* cmp)(double,double))
{
  int i, k = 0;

  for( i=0; i<np; i++ ){
    if( to_right ? pair_x[i] <= xm : pair_x[i] >= xm )
      c[k++] = _zLPMegiddoDyerBoundaryPairRemain( c[2*i], c[2*i+1], to_right, cmp );
    else{
      c[k++] = c[2*i];
      c[k++] = c[2*i+1];
    }
  }
  for( i=2*np; i<*n; i++ ) c[k++] = c[i];
  *n = k;
}

#define ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED 0x01
#define ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED 0x02
#define ZM_LP_MEGIDDO_DYER_DETERMINATE        0x04

#define ZM_LP_MEGIDDO_DYER_X_BOUNDED ( ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED | ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED )

/* workspace of Megiddo-Dyer algorithm. */
typedef struct{
  _zLPMegiddoDyerBoundaryLine *line; /* boundary lines normalized from the constraints */
  const _zLPMegiddoDyerBoundaryLine **upperbound;
  const _zLPMegiddoDyerBoundaryLine **lowerbound;
  int nu; /* number of upperbounds */
  int nl; /* number of lowerbounds */
  int npu; /* number of pairs of upperbounds */
  int npl; /* number of pairs of lowerbounds */
  double x_min;
  double x_max;
  double *pair_x; /* x-coordinates of intersections of pairs of upperbounds followed by those of lowerbounds */
  double *median_x; /* copy of pair_x to find the median */
  ubyte feasibility_flag;
} _zLPMegiddoDyerWork;

/* destroy a workspace of Megiddo-Dyer algorithm. */
static void _zLPMegiddoDyerWorkDestroy(_zLPMegiddoDyerWork *work)
{
  zFree( work->line );
  zFree( work->upperbound );
  zFree( work->pair_x );
  zFree( work->median_x );
}

/* normalize the constraints of a problem to the boundary lines, which are upperbounds put from the head
 * of the array and lowerbounds from the tail, and check if the feasible region is bounded. */
static void _zLPMegiddoDyerWorkNormalize(_zLPMegiddoDyerWork *work, const zLPMegiddoDyer *lp, int n)
{
  zLPMegiddoDyerConstraintListCell *cp;
  _zLPMegiddoDyerBoundaryLine *line;
  double a, mu_min = HUGE_VAL, mu_max =-HUGE_VAL, ml_min = HUGE_VAL, ml_max =-HUGE_VAL;
  int i;

  work->nu = work->nl = 0;
  work->feasibility_flag = 0;
  if( lp->x_min > -HUGE_VAL || lp->x_max < HUGE_VAL ) /* constraints only on the first variable */
    work->feasibility_flag |= ZM_LP_MEGIDDO_DYER_DETERMINATE;
  zListForEach( &lp->clist, cp ){
    if( zIsTiny( cp->data.a2 ) ) continue; /* constraint only on the first variable */
    a = cp->data.a2 / lp->cost_c2;
    line = a > 0 ? &work->line[work->nu++] : &work->line[n-1-work->nl++];
    if( !zIsTiny( ( line->m = lp->cost_c1 - cp->data.a1 / a ) ) )
      work->feasibility_flag |= ZM_LP_MEGIDDO_DYER_DETERMINATE;
    line->y0 = cp->data.b / a;
    if( a > 0 ){
      if( line->m > mu_max ) mu_max = line->m;
      if( line->m < mu_min ) mu_min = line->m;
    } else{
      if( line->m > ml_max ) ml_max = line->m;
      if( line->m < ml_min ) ml_min = line->m;
    }
  }
  work->lowerbound = work->upperbound + work->nu;
  for( i=0; i<work->nu; i++ ) work->upperbound[i] = &work->line[i];
  for( i=0; i<work->nl; i++ ) work->lowerbound[i] = &work->line[n-1-i];
  /* check if the feasible solution is bounded */
  if( ml_max > 0 ||
      ( work->nl > 0 && lp->x_max < HUGE_VAL ) ||
      ( work->nu > 0 && work->nl > 0 && mu_min < ml_max ) )
    work->feasibility_flag |= ZM_LP_MEGIDDO_DYER_X_POSITIVE_BOUNDED;
  if( ml_min < 0 ||
      ( work->nl > 0 && lp->x_min >-HUGE_VAL ) ||
      ( work->nu > 0 && work->nl > 0 && mu_max > ml_min ) )
    work->feasibility_flag |= ZM_LP_MEGIDDO_DYER_X_NEGATIVE_BOUNDED;
}

/* check if a problem has a unique and bounded solution. */
static bool _zLPMegiddoDyerWorkCheckFeasibility(const _zLPMegiddoDyerWork *work)
{
  if( ( work->feasibility_flag & ZM_LP_MEGIDDO_DYER_X_BOUNDED ) != ZM_LP_MEGIDDO_DYER_X_BOUNDED ){
    ZRUNERROR( ZM_ERR_OPT_INFINITESOLUTION );
    return false;
  }
  if( !( work->feasibility_flag & ZM_LP_MEGIDDO_DYER_DETERMINATE ) ){
    ZRUNERROR( ZM_ERR_OPT_NONUNIQUE );
    return false;
  }
  return true;
}

/* create a workspace of Megiddo-Dyer algorithm, which has the boundary lines normalized from the
 * constraints of a problem and pointers to them. */
static bool _zLPMegiddoDyerWorkCreate(_zLPMegiddoDyerWork *work, const zLPMegiddoDyer *lp)
{
  int n;

  work->line = NULL;
  work->upperbound = NULL;
  work->pair_x = work->median_x = NULL;
  if( zIsTiny( lp->cost_c2 ) ){
    ZRUNERROR( ZM_ERR_OPT_LP2_INVALID_COSTFUNC );
    return false;
  }
  n = zListSize( &lp->clist );
  work->npu = work->npl = 0;
  work->x_min = lp->x_min;
  work->x_max = lp->x_max;
  work->line = zAlloc( _zLPMegiddoDyerBoundaryLine, n + 1 );
  work->upperbound = zAlloc( const _zLPMegiddoDyerBoundaryLine*, n + 1 );
  /* the number of pairs is at most a half of the number of constraints. */
  work->pair_x = zAlloc( double, n / 2 + 1 );
  work->median_x = zAlloc( double, n / 2 + 1 );
  if( !work->line || !work->upperbound || !work->pair_x || !work->median_x ){
    ZALLOCERROR();
    _zLPMegiddoDyerWorkDestroy( work );
    return false;
  }
  _zLPMegiddoDyerWorkNormalize( work, lp, n + 1 );
  if( !_zLPMegiddoDyerWorkCheckFeasibility( work ) ){
    _zLPMegiddoDyerWorkDestroy( work );
    return false;
  }
  return true;
}

static double _zLPMegiddoDyerWorkLowerboundVal(const _zLPMegiddoDyerWork *work, double x)
{
  return _zLPMegiddoDyerBoundaryArrayVal( work->lowerbound, work->nl, x, zIsGreater,-HUGE_VAL );
}
static double _zLPMegiddoDyerWorkUpperboundValGrad(const _zLPMegiddoDyerWork *work, double x, double *m_min, double *m_max)
{
  return _zLPMegiddoDyerBoundaryArrayValGrad( work->upperbound, work->nu, x, zIsLess, 1, m_min, m_max );
}
static double _zLPMegiddoDyerWorkLowerboundValGrad(const _zLPMegiddoDyerWork *work, double x, double *m_min, double *m_max)
{
  return _zLPMegiddoDyerBoundaryArrayValGrad( work->lowerbound, work->nl, x, zIsGreater,-1, m_min, m_max );
}

/* make pairs of upperbounds and lowerbounds. */
static void _zLPMegiddoDyerWorkPair(_zLPMegiddoDyerWork *work)
{
  work->npu = _zLPMegiddoDyerBoundaryArrayPair( work->upperbound, &work->nu, work->pair_x, work->x_min, work->x_max, zIsGreater );
  work->npl = _zLPMegiddoDyerBoundaryArrayPair( work->lowerbound, &work->nl, work->pair_x + work->npu, work->x_min, work->x_max, zIsLess );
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
  _zLPMegiddoDyerBoundaryArrayDiscard( work->upperbound, &work->nu, work->npu, work->pair_x, xm, to_right, zIsGreater );
  _zLPMegiddoDyerBoundaryArrayDiscard( work->lowerbound, &work->nl, work->npl, work->pair_x + work->npu, xm, to_right, zIsLess );
  work->npu = work->npl = 0;
}

/* initialize properties for Megiddo-Dyer algorithm. */
void zLPMegiddoDyerInit(zLPMegiddoDyer *lp)
{
  zListInit( &lp->clist );
  lp->cost_c1 = lp->cost_c2 = 0;
  lp->x_min =-HUGE_VAL;
  lp->x_max = HUGE_VAL;
}

/* destroy properties for Megiddo-Dyer algorithm, and initialize them. */
void zLPMegiddoDyerDestroy(zLPMegiddoDyer *lp)
{
  zListDestroy( zLPMegiddoDyerConstraintListCell, &lp->clist );
  zLPMegiddoDyerInit( lp );
}

/* set coefficients of cost function for Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerSetCostCoefficient(zLPMegiddoDyer *lp, double c1, double c2)
{
  if( zIsTiny( c2 ) ){
    ZRUNERROR( ZM_ERR_OPT_LP2_INVALID_COSTFUNC );
    return false;
  }
  lp->cost_c1 = c1;
  lp->cost_c2 = c2;
  return true;
}

/* convert a pair of a variable and the cost to the second variable. */
static double _zLPMegiddoDyerXYToX2(const zLPMegiddoDyer *lp, double x, double y)
{
  return ( y - lp->cost_c1 * x ) / lp->cost_c2;
}

/* add a linear inequality constraint to a linear programming problem to be solved by Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerAddConstraint(zLPMegiddoDyer *lp, double a1, double a2, double b)
{
  zLPMegiddoDyerConstraintListCell *cp;
  double x_tmp;

  if( zIsTiny( a2 ) ){ /* constraint only on the first variable */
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
  }
  if( !( cp = zAlloc( zLPMegiddoDyerConstraintListCell, 1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  cp->data.a1 = a1;
  cp->data.a2 = a2;
  cp->data.b = b;
  zListInsertHead( &lp->clist, cp );
  return true;
}

#if DEBUG == 1 /* -v-v-v- for debug -v-v-v- */

static void _zLPMegiddoDyerOutputBoundaryLine(FILE *fp, const _zLPMegiddoDyerBoundaryLine *constraint, double x_left, double x_right, double y_bottom, double y_top)
{
  double x1, y1, x2, y2;

  y1 = _zLPMegiddoDyerBoundaryVal( constraint, ( x1 = x_left ) );
  y2 = _zLPMegiddoDyerBoundaryVal( constraint, ( x2 = x_right ) );
  if( y1 < y_bottom && y2 > y_bottom ) x1 = _zLPMegiddoDyerBoundaryInvVal( constraint, ( y1 = y_bottom ) );
  if( y1 > y_top    && y2 < y_top    ) x1 = _zLPMegiddoDyerBoundaryInvVal( constraint, ( y1 = y_top    ) );
  if( y1 < y_top    && y2 > y_top    ) x2 = _zLPMegiddoDyerBoundaryInvVal( constraint, ( y2 = y_top    ) );
  if( y1 > y_bottom && y2 < y_bottom ) x2 = _zLPMegiddoDyerBoundaryInvVal( constraint, ( y2 = y_bottom ) );
  fprintf( fp, "%g %g\n%g %g\n\n", x1, y1, x2, y2 );
}

static void _zLPMegiddoDyerOutputBoundarySet(const _zLPMegiddoDyerBoundaryLine **c, int n, double x_left, double x_right, double y_bottom, double y_top, const char *filename)
{
  FILE *fp;
  int i;

  if( n == 0 ) return;
  fp = fopen( filename, "w" );
  for( i=0; i<n; i++ )
    _zLPMegiddoDyerOutputBoundaryLine( fp, c[i], x_left, x_right, y_bottom, y_top );
  fclose( fp );
}

static void _zLPMegiddoDyerOutputBoundaryFunc(const _zLPMegiddoDyerBoundaryLine **c, int n, double x_left, double x_right, int div, bool (*cmp)(double,double), double val_init, const char *filename)
{
  FILE *fp;
  double x;
  int i;

  if( n == 0 ) return;
  fp = fopen( filename, "w" );
  for( i=0; i<div; i++ ){
    x = x_left + ( x_right - x_left ) * i / div;
    fprintf( fp, "%g %g\n", x, _zLPMegiddoDyerBoundaryArrayVal( c, n, x, cmp, val_init ) );
  }
  fclose( fp );
}

static void _zLPMegiddoDyerOutputBoundary(const _zLPMegiddoDyerWork *work, double x_left, double x_right, double y_bottom, double y_top)
{
  const int div = 100;

  _zLPMegiddoDyerOutputBoundarySet( work->upperbound, work->nu, x_left, x_right, y_bottom, y_top, "us" );
  _zLPMegiddoDyerOutputBoundaryFunc( work->upperbound, work->nu, x_left, x_right, div, zIsLess, HUGE_VAL, "ub" );
  _zLPMegiddoDyerOutputBoundarySet( work->lowerbound, work->nl, x_left, x_right, y_bottom, y_top, "ls" );
  _zLPMegiddoDyerOutputBoundaryFunc( work->lowerbound, work->nl, x_left, x_right, div, zIsGreater,-HUGE_VAL, "lb" );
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
  _zLPMegiddoDyerBoundaryLine c;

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
         _zLPMegiddoDyerBoundaryArrayIsFeasible( work->upperbound, work->nu, x, y, 1 ) &&
         _zLPMegiddoDyerBoundaryArrayIsFeasible( work->lowerbound, work->nl, x, y, -1 );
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
      if( !_zLPMegiddoDyerBoundaryIntersection( work->upperbound[i], work->lowerbound[j], &_x, &_y ) ) continue;
      if( _zLPMegiddoDyerTestAndUpdateDirect( work, x, y, _x, _y ) ) has_solution = true;
    }
  /* lowerbound vs lowerbound */
  for( i=0; i<work->nl; i++ )
    for( j=i+1; j<work->nl; j++ ){
      if( !_zLPMegiddoDyerBoundaryIntersection( work->lowerbound[i], work->lowerbound[j], &_x, &_y ) ) continue;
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

/* solve a linear programming problem by Megiddo-Dyer algorithm. */
bool zLPMegiddoDyerSolve(const zLPMegiddoDyer *lp, double *x1, double *x2, double *cost)
{
  _zLPMegiddoDyerWork work;
  double _cost;
  bool ret = false;

  *x1 = *x2 = NAN;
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
  zLPMegiddoDyerConstraintListCell *cp;

  if( !( fp = fopen( filename, "wb" ) ) ){
    ZOPENERROR( filename );
    return NULL;
  }
  fwrite( &lp->cost_c1, sizeof(double), 1, fp );
  fwrite( &lp->cost_c2, sizeof(double), 1, fp );
  nc = zListSize( &lp->clist );
  fwrite( &nc, sizeof(int), 1, fp );
  zListForEach( &lp->clist, cp ){
    fwrite( &cp->data.a1, sizeof(double), 1, fp );
    fwrite( &cp->data.a2, sizeof(double), 1, fp );
    fwrite( &cp->data.b,  sizeof(double), 1, fp );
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
  fprintf( fp, "%d\n", zListSize( &lp->clist ) );
  zListForEach( &lp->clist, cp )
    fprintf( fp, "%g %g %g\n", cp->data.a1, cp->data.a2, cp->data.b );
  fclose( fp );
  return lp;
}
#endif /* DEBUG */

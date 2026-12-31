/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_lp_simplex - optimization tools:
 * linear programming by simplex method.
 */

#include <zm/zm_opt.h>

#ifdef DEBUG
/* print out tableau contents to a file (for debug). */
static void _zLPTableauFPrint(FILE *fp, const zLPTableau *tab)
{
  fprintf( fp, "A: " ); zMatFPrint( fp, tab->a );
  fprintf( fp, "b: " ); zVecFPrint( fp, tab->b );
  fprintf( fp, "c: " ); zVecFPrint( fp, tab->c );
  fprintf( fp, "d: = %f\n", tab->d );
  fprintf( fp, "(Ib): " ); zIndexFPrint( fp, tab->ib );
  fprintf( fp, "(In): " ); zIndexFPrint( fp, tab->in );
  fprintf( fp, "(Ir): " ); zIndexFPrint( fp, tab->ir );
}
#define _zLPTableauPrint( tab )  _zLPTableauFPrint( stdout, tab )
#endif /* DEBUG */

/* set a row of simplex tableau for an original constraint. */
static void _zLPTableauSetRow(zLPTableau *tab, int row, const zMat a, const zVec b, int row_org)
{
  int n;
  double scale;

  n = zMatColSizeNC(a);
  if( zVecElemNC(b,row_org) >= 0 ){
    zRawVecCopy( zMatRowBufNC(a,row_org), zMatRowBufNC(tab->a,row), n );
    zVecSetElemNC( tab->b, row, zVecElemNC(b,row_org) );
  } else{
    zRawVecRev( zMatRowBufNC(a,row_org), zMatRowBufNC(tab->a,row), n );
    zVecSetElemNC( tab->b, row, -zVecElemNC(b,row_org) );
  }
  /* a and b are scaled so that all constraints are evaluated by a common tolerance. They are divided by
   * a power of two not to cause round-off errors. The norm of the row is not used, since it would make
   * the coefficients of slack variables uneven and increase the number of iterations. */
  if( ( scale = zRawVecAbsMaxPow2( zMatRowBufNC(a,row_org), n ) ) > 0 ){
    zRawVecDivDRC( zMatRowBufNC(tab->a,row), scale, n );
    zVecElemNC(tab->b,row) /= scale;
  }
  /* artificial variable */
  zRawVecZero( zMatRowBufNC(tab->a,row)+n, zMatColSizeNC(tab->a)-n );
  zMatSetElemNC( tab->a, row, n+row_org, 1.0 );
}

/* create initial simplex tableau with slack variables. */
bool zLPTableauCreate(zLPTableau *tab, const zMat a, const zVec b)
{
  int i;

  tab->a = zMatAlloc( zMatRowSizeNC(a), zMatColSizeNC(a)+zMatRowSizeNC(a) );
  tab->b = zVecAlloc( zMatRowSizeNC(a) );
  tab->c = zVecAlloc( zMatColSizeNC(tab->a) );
  tab->ib = zIndexCreate( zMatRowSizeNC(a) );
  tab->in = zIndexCreate( zMatColSizeNC(a) );
  tab->ir = zIndexCreate( zMatRowSizeNC(a) );
  tab->_a_org = a;
  tab->_b_org = b;
  tab->_c_org = NULL;
  tab->_ir_org = zIndexCreate( zMatRowSizeNC(a) );
  tab->_is_small_pivot = false;
  if( !tab->a || !tab->b ||!tab->c || !tab->ib || !tab->in || !tab->ir || !tab->_ir_org )
    return false;
  for( i=0; i<zVecSizeNC(b); i++ )
    _zLPTableauSetRow( tab, i, a, b, i );
  for( i=zMatColSizeNC(a); i<zVecSizeNC(tab->c); i++ )
    zVecSetElemNC( tab->c, i, 1.0 );
  tab->d = 0;
  zIndexOrder( tab->ib, zMatColSizeNC(a) );
  zIndexOrder( tab->in, 0 );
  zIndexOrder( tab->ir, 0 );
  zIndexOrder( tab->_ir_org, 0 );
  return true;
}

/* destroy simplex tableau. */
void zLPTableauDestroy(zLPTableau *tab)
{
  zMatFree( tab->a );
  zVecFree( tab->b );
  zVecFree( tab->c );
  zIndexFree( tab->ib );
  zIndexFree( tab->in );
  zIndexFree( tab->ir );
  zIndexFree( tab->_ir_org );
}

/* set cost vector of simplex tableau for the second stage. */
void zLPTableauSetC(zLPTableau *tab, const zVec c)
{
  zVecSetSize( tab->c, zVecSizeNC(c) );
  zVecCopyNC( c, tab->c );
  tab->_c_org = c;
}

/* sweep-out one coefficient of cost function corresponding to old bases. */
static void _zLPTableauSweepC1(zLPTableau *tab, int p)
{
  int i;
  double cp;

  cp = zVecElemNC(tab->c,zIndexElemNC(tab->ib,p));
  for( i=0; i<zIndexSizeNC(tab->in); i++ )
    zVecElemNC(tab->c,zIndexElemNC(tab->in,i))
      -= zMatElemNC(tab->a,zIndexElemNC(tab->ir,p),zIndexElemNC(tab->in,i)) * cp;
  tab->d += zVecElemNC(tab->b,zIndexElemNC(tab->ir,p)) * cp;
  zVecSetElemNC( tab->c, zIndexElemNC(tab->ib,p), 0 );
}

/* sweep-out coefficients of cost function corresponding to bases. */
static void _zLPTableauSweepC(zLPTableau *tab)
{
  int i;

  for( i=0; i<zIndexSizeNC(tab->ib); i++ )
    _zLPTableauSweepC1( tab, i );
}

/* check if the original coefficients of two variables have the opposite signs in all constraints. */
static bool _zLPTableauColIsOpposite(const zLPTableau *tab, int j1, int j2)
{
  int i;

  for( i=0; i<zMatRowSizeNC(tab->_a_org); i++ )
    if( zMatElemNC(tab->_a_org,i,j1) != -zMatElemNC(tab->_a_org,i,j2) ) return false;
  return true;
}

/* correct the reduced cost of a non-basic variable, if its original coefficients are opposite to those of
 * a basic variable. A typical case is that a free variable x is represented as x+ - x-.
 * The reduced cost is exactly the sum of the original costs of the two variables. If it is computed as a
 * negative value due to round-off errors, the variable enters the bases, though no valid pivots exist in
 * the column, and the bases become singular. Only the case where a small pivot has been chosen is checked,
 * since the round-off errors are magnified by it.
 * It returns true if the variable is not worth entering the bases. */
static bool _zLPTableauCorrectCost(zLPTableau *tab, int na, double ctol)
{
  int i, j, k;

  if( !tab->_is_small_pivot || !tab->_a_org ) return false;
  if( ( j = zIndexElemNC(tab->in,na) ) >= zMatColSizeNC(tab->_a_org) ) return false; /* artificial variable */
  for( i=0; i<zIndexSizeNC(tab->ib); i++ ){
    if( ( k = zIndexElemNC(tab->ib,i) ) >= zMatColSizeNC(tab->_a_org) ) continue;
    if( zMatElemNC(tab->a,zIndexElemNC(tab->ir,i),j) > -0.5 ) continue; /* -1 in theory if opposite */
    if( !_zLPTableauColIsOpposite( tab, j, k ) ) continue;
    /* the original costs are zeros in the first stage. */
    zVecSetElemNC( tab->c, j, tab->_c_org ? zVecElemNC(tab->_c_org,j) + zVecElemNC(tab->_c_org,k) : 0 );
    return zVecElemNC(tab->c,j) >= -ctol;
  }
  return false;
}

/* find next axis column of tableau to be sweeped-out. */
static int _zLPTableauFindNA(zLPTableau *tab, double ctol)
{ /* next axis for normal case */
  int i, na;
  double c_min;

  do{
    c_min = zVecElemNC( tab->c, zIndexElemNC(tab->in,(na=0)) );
    for( i=1; i<zIndexSizeNC(tab->in); i++ )
      if( zVecElemNC(tab->c,zIndexElemNC(tab->in,i)) < c_min )
        c_min = zVecElemNC( tab->c, zIndexElemNC(tab->in,(na=i)) );
    if( c_min >= -ctol ) return -1;
  } while( _zLPTableauCorrectCost( tab, na, ctol ) );
  return na;
}

/* find next axis column of tableau in degenerate case. */
static int _zLPTableauFindNA_deg(zLPTableau *tab, double ctol)
{ /* next axis for degenerated case */
  int i, na = -1, idx_min = INT_MAX;

  for( i=0; i<zIndexSizeNC(tab->in); i++ )
    if( zVecElemNC(tab->c,zIndexElemNC(tab->in,i)) < -ctol ){
      if( zIndexElemNC(tab->in,i) < idx_min && !_zLPTableauCorrectCost( tab, i, ctol ) ){
        idx_min = zIndexElemNC(tab->in,i);
        na = i;
      }
    }
  return na;
}

/* maximum absolute value in a non-base column of tableau. */
static double _zLPTableauColAbsMax(const zLPTableau *tab, int na)
{
  int i;
  double a, a_max = 0;

  for( i=0; i<zIndexSizeNC(tab->ir); i++ )
    if( ( a = fabs( zMatElemNC(tab->a,zIndexElemNC(tab->ir,i),zIndexElemNC(tab->in,na)) ) ) > a_max ) a_max = a;
  return a_max;
}

/* check if a pivot is so small relative to the maximum absolute value in the column that it might spoil
 * the tableau. */
static void _zLPTableauCheckPivot(zLPTableau *tab, int np, int na, double a_max)
{
  if( fabs( zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->in,na)) ) < ZM_LP_SIMPLEX_REBUILD_TOL * a_max )
    tab->_is_small_pivot = true;
}

/* find next pivot in axis column to be sweeped-out.
 * if the step is degenerated (zero ratio), the axis column is chosen again by Bland's rule, and the pivot
 * is chosen among the rows with the zero ratio as the basic variable with the smallest index leaves the
 * bases, which prevents the iteration from cycling. */
static int _zLPTableauFindNP(zLPTableau *tab, int *na, double ctol)
{ /* next pivot */
  int i, np;
  double a, a_max, p, p_min, atol;
  bool bland = false;

 RETRY:
  /* a should be compared with 0 in theory, but an element which is small relative to the maximum
   * absolute value in the column is not chosen as the pivot, since it might be a round-off error. */
  a_max = _zLPTableauColAbsMax( tab, *na );
  atol = a_max * ZM_LP_SIMPLEX_PIVOT_TOL;
  for( p_min=HUGE_VAL, np=-1, i=0; i<zIndexSizeNC(tab->ir); i++ ){
    if( ( a = zMatElemNC(tab->a,zIndexElemNC(tab->ir,i),zIndexElemNC(tab->in,*na)) ) <= atol )
      continue;
    p = zVecElemNC(tab->b,zIndexElemNC(tab->ir,i)) / a;
    if( zIsTiny( p ) ){ /* degenerated case */
      if( !bland ){
        *na = _zLPTableauFindNA_deg( tab, ctol );
        bland = true;
        goto RETRY;
      }
      if( !zIsTiny( p_min ) || zIndexElemNC(tab->ib,i) < zIndexElemNC(tab->ib,np) ){
        p_min = p;
        np = i;
      }
      continue;
    }
    if( p < p_min ){
      p_min = p;
      np = i;
    }
  }
  if( np >= 0 ) _zLPTableauCheckPivot( tab, np, *na, a_max );
  return np;
}

/* sweep-out tabeau matrix of constraint equation. */
static void _zLPTableauSweepA(zLPTableau *tab, int np, int na)
{
  int i, j, r;
  double ap;

  /* normalize pivot row */
  ap = zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->in,na));
  for( j=0; j<zIndexSizeNC(tab->in); j++ )
    zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->in,j)) /= ap;
  zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->ib,np)) /= ap;
  zVecElemNC(tab->b,zIndexElemNC(tab->ir,np)) /= ap;
  /* sweep-out rest row */
  for( i=0; i<zIndexSizeNC(tab->ir); i++ ){
    if( i == np ) continue;
    r = zIndexElemNC(tab->ir,i);
    ap = zMatElemNC(tab->a,r,zIndexElemNC(tab->in,na));
    for( j=0; j<zIndexSizeNC(tab->in); j++ )
      zMatElemNC(tab->a,r,zIndexElemNC(tab->in,j))
        -= zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->in,j)) * ap;
    zMatElemNC(tab->a,r,zIndexElemNC(tab->ib,np))
      -= zMatElemNC(tab->a,zIndexElemNC(tab->ir,np),zIndexElemNC(tab->ib,np)) * ap;
    zVecElemNC(tab->b,r) -= zVecElemNC(tab->b,zIndexElemNC(tab->ir,np)) * ap;
  }
}

/* swap base/non-base pivot. */
static void _zLPTableauSwapPivot(zLPTableau *tab, int np, int na)
{
  int tmp;

  tmp = zIndexElemNC( tab->in, na );
  zIndexSetElemNC( tab->in, na, zIndexElemNC(tab->ib,np) );
  zIndexSetElemNC( tab->ib, np, tmp );
}

/* rebuild tableau from the original coefficients and the current bases by Gauss-Jordan's elimination.
 * is_first is true in the first stage, where the cost is the sum of artificial variables. */
static bool _zLPTableauRebuild(zLPTableau *tab, bool is_first)
{
  int i, j, n, ncol, p, r, k;
  double a, a_max;

  n = zMatColSizeNC(tab->_a_org);
  ncol = is_first ? zMatColSizeNC(tab->a) : n;
  for( i=0; i<zIndexSizeNC(tab->ir); i++ )
    _zLPTableauSetRow( tab, zIndexElemNC(tab->ir,i), tab->_a_org, tab->_b_org, zIndexElemNC(tab->_ir_org,i) );
  for( i=0; i<zIndexSizeNC(tab->ib); i++ ){
    k = zIndexElemNC(tab->ib,i);
    for( a_max=0, p=i, j=i; j<zIndexSizeNC(tab->ir); j++ )
      if( ( a = fabs( zMatElemNC(tab->a,zIndexElemNC(tab->ir,j),k) ) ) > a_max ){
        a_max = a;
        p = j;
      }
    if( a_max == 0 ) return false; /* singular bases */
    zIndexSwapNC( tab->ir, i, p );
    r = zIndexElemNC(tab->ir,i);
    a = zMatElemNC(tab->a,r,k);
    zRawVecDivDRC( zMatRowBufNC(tab->a,r), a, ncol );
    zVecElemNC(tab->b,r) /= a;
    for( j=0; j<zIndexSizeNC(tab->ir); j++ ){
      if( j == i ) continue;
      p = zIndexElemNC(tab->ir,j);
      if( ( a = zMatElemNC(tab->a,p,k) ) == 0 ) continue;
      zRawVecCatDRC( zMatRowBufNC(tab->a,p), -a, zMatRowBufNC(tab->a,r), ncol );
      zMatSetElemNC( tab->a, p, k, 0 );
      zVecElemNC(tab->b,p) -= zVecElemNC(tab->b,r) * a;
    }
  }
  if( is_first ){
    for( i=0; i<zVecSizeNC(tab->c); i++ )
      zVecSetElemNC( tab->c, i, i < n ? 0 : 1.0 );
  } else
    zVecCopyNC( tab->_c_org, tab->c );
  tab->d = 0;
  _zLPTableauSweepC( tab );
  return true;
}

/* index from which artificial variables are numbered in the first stage. */
#define _zLPTableauArtIndex(tab) ( zVecSizeNC((tab)->c) - zVecSizeNC((tab)->b) )

/* sum of values of artificial variables in the bases, which is the cost of the first stage.
 * It is computed directly from the bases instead of the cost accumulated through the
 * iteration, which suffers from round-off errors. */
static double _zLPTableauSumArtVal(const zLPTableau *tab)
{
  int i;
  double sum = 0;

  for( i=0; i<zIndexSizeNC(tab->ib); i++ )
    if( zIndexElemNC(tab->ib,i) >= _zLPTableauArtIndex(tab) )
      sum += zVecElemNC(tab->b,zIndexElemNC(tab->ir,i));
  return sum;
}

/* find pivot of the dual simplex method to recover the feasibility of rebuilt tableau.
 * The accurate values of the basic variables might be negative, even if they looked non-negative in the
 * tableau before being rebuilt. The basic variable with the minimum value leaves the bases, and the
 * non-basic variable (except artificial variables) that keeps the reduced costs non-negative enters.
 * It returns false if the bases are feasible, where np is -1, or if no variable can enter, where np is not
 * negative. */
static bool _zLPTableauFindDualPivot(const zLPTableau *tab, int *np, int *na)
{
  int i, r;
  double a, a_max, b_min, b_max, p, p_min;

  for( *np=-1, b_min=b_max=0, i=0; i<zIndexSizeNC(tab->ir); i++ ){
    p = zVecElemNC(tab->b,zIndexElemNC(tab->ir,i));
    if( p < b_min ){
      b_min = p;
      *np = i;
    }
    if( fabs(p) > b_max ) b_max = fabs(p);
  }
  if( b_min >= -ZM_LP_SIMPLEX_TOL * ( 1 + b_max ) ){
    *np = -1;
    return false;
  }
  r = zIndexElemNC(tab->ir,*np);
  for( a_max=0, i=0; i<zIndexSizeNC(tab->in); i++ )
    if( ( a = fabs( zMatElemNC(tab->a,r,zIndexElemNC(tab->in,i)) ) ) > a_max ) a_max = a;
  for( *na=-1, p_min=HUGE_VAL, i=0; i<zIndexSizeNC(tab->in); i++ ){
    if( zIndexElemNC(tab->in,i) >= zMatColSizeNC(tab->_a_org) ) continue;
    if( ( a = -zMatElemNC(tab->a,r,zIndexElemNC(tab->in,i)) ) <= ZM_LP_SIMPLEX_PIVOT_TOL * a_max ) continue;
    p = zMax( zVecElemNC(tab->c,zIndexElemNC(tab->in,i)), 0 ) / a;
    if( p < p_min || ( p == p_min && a > -zMatElemNC(tab->a,r,zIndexElemNC(tab->in,*na)) ) ){
      p_min = p;
      *na = i;
    }
  }
  return *na >= 0;
}

/* simplex method for initialized tableau.
 *      1  0 a_1(m+1) ... a_1n     b_0
 *   A=  .    .             .   b=  .
 *        .   .             .       .
 *      0  1 a_m(m+1) ... a_mn     b_m
 *
 *   C= [c_1 ...          c_n]  d=  0
 *
 *   Ib= [1 ... m], In= [m+1 ... n+m]
 */
static bool _zLPTableauSimplex(zLPTableau *tab, double tol)
{ /* if tol >= 0 (the first stage), the iteration terminates as soon as the sum of artificial variables
   * in the bases, which is zero if no artificial variable remains, becomes not greater than tol. */
  int iter = 0, na, np;
  bool is_first, is_rebuildable, is_rebuilt = false;
  double ctol; /* tolerance for reduced costs relative to the given cost coefficients */

  is_first = tol >= 0;
  is_rebuildable = tab->_a_org && ( is_first || tab->_c_org );
  /* a coarse tolerance in the first stage would terminate the iteration immediately before artificial
   * variables vanish, and let a feasible problem be regarded as infeasible. */
  ctol = ( is_first ? zTOL : ZM_LP_SIMPLEX_TOL ) * ( 1 + _zVecElemAbsMax( tab->c, NULL ) );
  _zLPTableauSweepC( tab );
  while( 1 ){
    if( ( is_first && _zLPTableauSumArtVal( tab ) <= tol ) ||
        ( na = _zLPTableauFindNA( tab, ctol ) ) < 0 ){
      if( !tab->_is_small_pivot || !is_rebuildable ) break;
      if( !is_rebuilt ){
        /* small pivots magnify the round-off errors, which remain in the tableau even after the bases
         * become well-conditioned. The termination is checked again with the rebuilt tableau. */
        if( !_zLPTableauRebuild( tab, is_first ) ){
          ZRUNWARN( ZM_ERR_OPT_TRAPPED );
          return false;
        }
        is_rebuilt = true;
        continue;
      }
      if( !_zLPTableauFindDualPivot( tab, &np, &na ) ){
        if( np < 0 ) break;
        /* a negative basic variable cannot be recovered. In the first stage, it means that the constraints are
         * contradictory. In the second stage, where they are known to be feasible, it is due to round-off
         * errors. */
        if( is_first )
          ZRUNWARN( ZM_ERR_OPT_UNSOLVABLE );
        else
          ZRUNWARN( ZM_ERR_OPT_TRAPPED );
        return false;
      }
    } else
    if( ( np = _zLPTableauFindNP( tab, &na, ctol ) ) < 0 ){ /* unbounded case */
      if( is_rebuildable && !is_rebuilt && _zLPTableauRebuild( tab, is_first ) ){
        is_rebuilt = true;
        continue;
      }
      ZRUNERROR( ZM_ERR_OPT_INFINITESOLUTION );
      return false;
    }
    /* the iteration never cycles by Bland's rule in theory, but it is regarded as trapped if the number
     * of iterations exceeds five times the number of columns (the number of constraints plus the number
     * of variables), which would be due to round-off errors or a hard degenerated problem. */
    if( ++iter > 5 * zMatColSizeNC(tab->a) ){
      ZRUNWARN( ZM_ERR_OPT_TRAPPED );
      return false;
    }
    _zLPTableauSweepA( tab, np, na );
    _zLPTableauSwapPivot( tab, np, na );
    _zLPTableauSweepC1( tab, np );
    is_rebuilt = false;
  }
  return true;
}
bool zLPTableauSimplex(zLPTableau *tab)
{
  return _zLPTableauSimplex( tab, -1 ); /* never terminates by the cost */
}

/* arrange the bases for the second stage after the first stage. */
static void _zLPTableauArrangeBase(zLPTableau *tab, double amax)
{
  int i, j, jmax, n, r;
  double a, binv;

  tab->d = 0;
  n = _zLPTableauArtIndex(tab);
  /* artificial variables remaining in the bases are replaced by non-artificial variables, or removed
   * together with the constraints if the constraints are redundant. */
  for( i=0; i<zIndexSizeNC(tab->ib); i++ ){
    if( zIndexElemNC(tab->ib,i) < n ) continue;
    r = zIndexElemNC(tab->ir,i);
    for( binv=0, j=n; j<zMatColSizeNC(tab->a); j++ )
      if( ( a = fabs( zMatElemNC(tab->a,r,j) ) ) > binv ) binv = a;
    for( jmax=-1, j=0; j<zIndexSizeNC(tab->in); j++ )
      if( zIndexElemNC(tab->in,j) < n &&
          ( a = fabs( zMatElemNC(tab->a,r,zIndexElemNC(tab->in,j)) ) ) > ZM_LP_SIMPLEX_PIVOT_TOL * binv * amax ){
        if( jmax < 0 || a > fabs( zMatElemNC(tab->a,r,zIndexElemNC(tab->in,jmax)) ) ) jmax = j;
      }
    if( jmax >= 0 ){
      /* the artificial variable, which vanishes within the tolerance, is replaced at zero level
       * so as not to make the other variables negative. */
      _zLPTableauCheckPivot( tab, i, jmax, _zLPTableauColAbsMax( tab, jmax ) );
      zVecSetElemNC( tab->b, r, 0 );
      _zLPTableauSweepA( tab, i, jmax );
      _zLPTableauSwapPivot( tab, i, jmax );
    } else{ /* redundant constraint, which corresponds to the artificial variable */
      if( tab->_ir_org ) zIndexRemoveVal( tab->_ir_org, zIndexElemNC(tab->ib,i) - n );
      zIndexRemove( tab->ir, i );
      zIndexRemove( tab->ib, i );
      i--;
    }
  }
  /* remove artificial variables from non-bases */
  for( i=0; i<zIndexSizeNC(tab->in); i++ )
    if( zIndexElemNC(tab->in,i) >= n ){
      zIndexRemove( tab->in, i );
      i--;
    }
}

/* the first stage of simplex method to find a feasible base. */
bool zLPTableauFindFeasibleBase(zLPTableau *tab)
{
  int i, j;
  double scale = 1.0; /* initial sum of artificial variables (+1) */
  double amax = 0, a; /* maximum absolute value of the initial coefficients of non-artificial variables */

  for( i=0; i<zVecSizeNC(tab->b); i++ ){
    scale += fabs( zVecElemNC(tab->b,i) );
    for( j=0; j<_zLPTableauArtIndex(tab); j++ )
      if( ( a = fabs( zMatElemNC(tab->a,i,j) ) ) > amax ) amax = a;
  }
  /* the iteration terminates as soon as the sum of artificial variables vanishes, since
   * the first stage has a degenerate optimum, at which the round-off errors of reduced
   * costs would let the iteration go astray. */
  if( !_zLPTableauSimplex( tab, zTOL * scale ) ) return false;
  /* the sum of artificial variables is non-negative except for round-off errors. */
  if( _zLPTableauSumArtVal( tab ) > zTOL * scale ){ /* infeasible case */
    ZRUNWARN( ZM_ERR_OPT_UNSOLVABLE );
    return false;
  }
  _zLPTableauArrangeBase( tab, amax );
  return true;
}

/* arrange answer vector. */
static void _zLPTableauAns(zLPTableau *tab, zVec ans)
{
  int i;

  zVecZero( ans );
  for( i=0; i<zIndexSizeNC(tab->ib); i++ )
    zVecSetElemNC( ans, zIndexElemNC(tab->ib,i), zVecElemNC(tab->b,zIndexElemNC(tab->ir,i)) );
}

/* dual-phase simplex method for linear programming. */
bool zLPSolveSimplex(const zMat a, const zVec b, const zVec c, zVec ans, double *cost)
{
  zLPTableau tab;
  bool ret = false;

  if( !zMatColVecSizeEqual(a,ans) || !zMatRowVecSizeEqual(a,b) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return false;
  }
  if( !zVecSizeEqual(c,ans) ){
    ZRUNERROR( ZM_ERR_VEC_SIZEMISMATCH );
    return false;
  }
  if( !zLPTableauCreate( &tab, a, b ) ){
    ret = false;
    goto TERMINATE;
  }
  /* first phase: initial feasible base */
  if( !zLPTableauFindFeasibleBase( &tab ) ) goto TERMINATE;
  /* second phase: body problem */
  zLPTableauSetC( &tab, c );
  if( !zLPTableauSimplex( &tab ) ) goto TERMINATE;
  if( cost ) *cost = tab.d;
  _zLPTableauAns( &tab, ans );
  ret = true;
 TERMINATE:
  zLPTableauDestroy( &tab );
  return ret;
}

/* find a feasible base under Ax=b and x>=0 based on simplex method. */
bool zLPFeasibleBase(const zMat a, const zVec b, zVec base)
{
  zLPTableau tab;
  bool ret = false;

  if( !zMatRowVecSizeEqual(a,b) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return false;
  }
  if( !zLPTableauCreate( &tab, a, b ) ){
    ZALLOCERROR();
    return false;
  }
  if( zLPTableauFindFeasibleBase( &tab ) ){
    _zLPTableauAns( &tab, base );
    ret = true;
  }
  zLPTableauDestroy( &tab );
  return ret;
}

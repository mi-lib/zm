/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_qp_asm - optimization tools: active set methods for quadratic programming.
 */

#include <zm/zm_opt.h>

/* ********************************************************** */
/* active set, which is common to the primal and dual methods.
 *
 * With the Cholesky factor L of Q (Q = L L^T), an orthogonal matrix U and the coefficient matrix A_W of
 * the active constraints, V = U L^-1 and a lower triangular matrix L_W that satisfy
 *   A_W V^T = [ L_W O ]
 * are maintained. They are updated when a constraint is added (Householder's reflection) or deleted
 * (Givens's rotations) instead of computed from scratch.
 * (P. E. Gill, G. H. Golub, W. Murray and M. A. Saunders, Methods for Modifying Matrix Factorizations,
 *  Mathematics of Computation, 28(126), pp. 505-535, 1974.)
 * The minimum point with the active constraints satisfied in equality is
 *   x = V1^T y - V2^T V2 c, L_W y = b_W,
 * and the Lagrange multipliers are the solution of L_W^T lambda = y + V1 c, where V1 and V2 are the
 * upper rows of V corresponding to the active constraints and the rest, respectively.
 *//* ******************************************************* */
typedef struct{
  int m;           /* number of constraints */
  zMat v;          /* U L^-1 */
  double vnorm;    /* norm of V, which is invariant with respect to U */
  zVec vc;         /* V c, which is updated together with V */
  zMat lw;         /* lower triangular factor of the active constraints */
  zIndex ia;       /* active constraints corresponding to the rows of lw */
  bool *is_active; /* flags of the active constraints */
  bool *is_passed; /* flags of the constraints violated only due to the round-off error */
  double *anorm;   /* norms of the coefficient vectors of the constraints */
  zVec x;          /* minimum point with the active constraints satisfied in equality */
  zVec lambda;     /* Lagrange multipliers corresponding to the rows of lw */
  double cost;     /* cost at x */
  double znorm;    /* norm of L^T x */
  zVec d;          /* V a_p for a constraint p to be added */
  zVec r;          /* coefficients to approximate a_p by the active constraints */
  /* workspace */
  zVec _y;
  zVec _w;
} zQPActiveSet;

/* initialize active set to be empty. */
static bool _zQPActiveSetInit(zQPActiveSet *as, const zMat q, const zVec c, const zMat a)
{
  zMat l;
  zIndex il;
  double *vi;
  int i, j, n, m;
  bool ret = false;

  n = zMatRowSizeNC(q);
  m = as->m = zMatRowSize(a); /* a is the null pointer if no constraint is given */
  l = zMatAllocSqr( n );
  il = zIndexCreate( n );
  as->v = zMatAllocSqr( n );
  as->vc = zVecAlloc( n );
  as->lw = zMatAllocSqr( n );
  as->ia = zIndexAlloc( n );
  as->is_active = zAlloc( bool, m );
  as->is_passed = zAlloc( bool, m );
  as->anorm = zAlloc( double, m );
  as->x = zVecAlloc( n );
  as->lambda = zVecAlloc( n );
  as->d = zVecAlloc( n );
  as->r = zVecAlloc( n );
  as->_y = zVecAlloc( n );
  as->_w = zVecAlloc( n );
  if( !l || !il || !as->v || !as->vc || !as->lw || !as->ia ||
      ( m > 0 && ( !as->is_active || !as->is_passed || !as->anorm ) ) ||
      !as->x || !as->lambda || !as->d || !as->r || !as->_y || !as->_w ) goto TERMINATE;
  if( zMatDecompCholesky( q, l, il ) < n ){
    ZRUNERROR( ZM_ERR_OPT_NONCONVEX );
    goto TERMINATE;
  }
  for( i=0; i<n; i++ ){ /* V = L^-1 */
    vi = zMatRowBufNC(as->v,i);
    vi[zIndexElemNC(il,i)] = 1;
    for( j=0; j<i; j++ )
      zRawVecCatDRC( vi, -zMatElemNC(l,zIndexElemNC(il,i),j), zMatRowBufNC(as->v,j), n );
    zRawVecDivDRC( vi, zMatElemNC(l,zIndexElemNC(il,i),i), n );
  }
  as->vnorm = zMatNorm( as->v );
  zMulMatVecNC( as->v, c, as->vc );
  for( i=0; i<m; i++ ){
    as->anorm[i] = zRawVecNorm( zMatRowBufNC(a,i), n );
    as->is_active[i] = as->is_passed[i] = false;
  }
  zIndexSetSize( as->ia, 0 );
  ret = true;
 TERMINATE:
  zMatFree( l );
  zIndexFree( il );
  return ret;
}

/* destroy active set. */
static void _zQPActiveSetDestroy(zQPActiveSet *as)
{
  zMatFreeAtOnce( 2, as->v, as->lw );
  zIndexFree( as->ia );
  zFree( as->is_active );
  zFree( as->is_passed );
  zFree( as->anorm );
  zVecFreeAtOnce( 7, as->vc, as->x, as->lambda, as->d, as->r, as->_y, as->_w );
}

/* y = L_W^-1 y. */
static void _zQPActiveSetFwdSubst(const zQPActiveSet *as, double *y)
{
  int i;

  for( i=0; i<zIndexSizeNC(as->ia); i++ )
    y[i] = ( y[i] - zRawVecInnerProd( zMatRowBufNC(as->lw,i), y, i ) ) / zMatElemNC(as->lw,i,i);
}

/* y = L_W^-T y. */
static void _zQPActiveSetBwdSubst(const zQPActiveSet *as, double *y)
{
  int i;

  for( i=zIndexSizeNC(as->ia)-1; i>=0; i-- ){
    y[i] /= zMatElemNC(as->lw,i,i);
    zRawVecCatDRC( y, -y[i], zMatRowBufNC(as->lw,i), i );
  }
}

/* unmark the constraints violated only due to the round-off error, since the active set changes. */
static void _zQPActiveSetResetPassed(zQPActiveSet *as)
{
  int i;

  for( i=0; i<as->m; i++ ) as->is_passed[i] = false;
}

/* compute d = V a_p, the norms of the whole and lower parts of it and r = L_W^-T d1 to add the p-th
 * constraint, where d1 is the upper part of d, and check if the constraint is linearly independent of
 * the active constraints.
 * The lower part of d is compared with the round-off error, which is proportional to |V||a_p| and is
 * magnified by r if the active constraints are nearly dependent on each other. */
static bool _zQPActiveSetIsIndep(zQPActiveSet *as, const zMat a, int p, double *dnorm, double *d2norm)
{
  int i, n, k;
  double s;

  n = zVecSizeNC(as->x);
  k = zIndexSizeNC(as->ia);
  zRawMulMatVec( zMatBufNC(as->v), n, zMatRowBufNC(a,p), n, n, zVecBufNC(as->d) );
  *dnorm = zRawVecNorm( zVecBufNC(as->d), n );
  *d2norm = zRawVecNorm( zVecBufNC(as->d)+k, n-k );
  zRawVecCopy( zVecBufNC(as->d), zVecBufNC(as->r), k );
  _zQPActiveSetBwdSubst( as, zVecBufNC(as->r) );
  for( s=0, i=0; i<k; i++ )
    s += fabs( zVecElemNC(as->r,i) ) * as->anorm[zIndexElemNC(as->ia,i)];
  return *d2norm > zTOL * as->vnorm * ( as->anorm[p] + 0.1 * s );
}

/* add the p-th constraint to the active set, where the factors are updated by Householder's
 * reflection. _zQPActiveSetIsIndep() has to be called in advance. */
static void _zQPActiveSetAdd(zQPActiveSet *as, int p)
{
  int i, k, n;
  double *d, *w, sigma, vv, s;

  n = zVecSizeNC(as->x);
  k = zIndexSizeNC(as->ia);
  d = zVecBufNC(as->d);
  w = zVecBufNC(as->_w);
  sigma = zRawVecNorm( d+k, n-k );
  if( d[k] > 0 ) sigma = -sigma;
  zRawVecCopy( d, zMatRowBufNC(as->lw,k), k );
  zMatSetElemNC( as->lw, k, k, sigma );
  /* the reflection to map the lower part of d onto the k-th axis is applied to the lower rows of V and V c. */
  d[k] -= sigma;
  vv = zRawVecSqrNorm( d+k, n-k );
  zRawVecZero( w, n );
  for( i=k; i<n; i++ )
    zRawVecCatDRC( w, d[i], zMatRowBufNC(as->v,i), n );
  for( i=k; i<n; i++ )
    zRawVecCatDRC( zMatRowBufNC(as->v,i), -2*d[i]/vv, w, n );
  s = -2 * zRawVecInnerProd( d+k, zVecBufNC(as->vc)+k, n-k ) / vv;
  zRawVecCatDRC( zVecBufNC(as->vc)+k, s, d+k, n-k );
  zIndexSetSize( as->ia, k+1 );
  zIndexSetElemNC( as->ia, k, p );
  as->is_active[p] = true;
  _zQPActiveSetResetPassed( as );
}

/* delete the j-th active constraint, where the factors are updated by Givens's rotations. */
static void _zQPActiveSetDel(zQPActiveSet *as, int j)
{
  int i, r, n, k;
  double a, b, h, cs, sn, t1, t2, *v1, *v2;

  n = zVecSizeNC(as->x);
  k = zIndexSizeNC(as->ia) - 1;
  as->is_active[zIndexElemNC(as->ia,j)] = false;
  for( i=j; i<k; i++ ){
    zRawVecCopy( zMatRowBufNC(as->lw,i+1), zMatRowBufNC(as->lw,i), i+2 );
    zIndexSetElemNC( as->ia, i, zIndexElemNC(as->ia,i+1) );
    zVecSetElemNC( as->lambda, i, zVecElemNC(as->lambda,i+1) );
  }
  zIndexSetSize( as->ia, k );
  _zQPActiveSetResetPassed( as );
  /* each of the rows from the j-th has a non-zero component next to the diagonal, which is
   * eliminated by a rotation of the columns applied to the corresponding rows of V and V c. */
  for( i=j; i<k; i++ ){
    a = zMatElemNC(as->lw,i,i);
    b = zMatElemNC(as->lw,i,i+1); /* non-zero, since it was a diagonal component */
    h = sqrt( a*a + b*b );
    cs = a / h;
    sn = b / h;
    for( r=i; r<k; r++ ){
      t1 = zMatElemNC(as->lw,r,i);
      t2 = zMatElemNC(as->lw,r,i+1);
      zMatSetElemNC( as->lw, r, i,   cs*t1 + sn*t2 );
      zMatSetElemNC( as->lw, r, i+1,-sn*t1 + cs*t2 );
    }
    v1 = zMatRowBufNC(as->v,i);
    v2 = zMatRowBufNC(as->v,i+1);
    for( r=0; r<n; r++ ){
      t1 = v1[r];
      t2 = v2[r];
      v1[r] = cs*t1 + sn*t2;
      v2[r] =-sn*t1 + cs*t2;
    }
    t1 = zVecElemNC(as->vc,i);
    t2 = zVecElemNC(as->vc,i+1);
    zVecSetElemNC( as->vc, i,   cs*t1 + sn*t2 );
    zVecSetElemNC( as->vc, i+1,-sn*t1 + cs*t2 );
  }
}

/* find the Lagrange multipliers and the cost at the minimum point with the active constraints satisfied
 * in equality directly from the factors, so that the round-off error is not accumulated.
 * [ y; -V2 c ] = L^T x is also stored in the workspace for _zQPActiveSetFindPoint(). */
static void _zQPActiveSetFindMultiplier(zQPActiveSet *as, const zVec b)
{
  int i, n, k;
  double *vc, *y, *lambda;

  n = zVecSizeNC(as->x);
  k = zIndexSizeNC(as->ia);
  vc = zVecBufNC(as->vc);
  y = zVecBufNC(as->_y);
  lambda = zVecBufNC(as->lambda);
  for( i=0; i<k; i++ )
    y[i] = zVecElemNC(b,zIndexElemNC(as->ia,i));
  _zQPActiveSetFwdSubst( as, y );
  for( as->cost=0, i=0; i<k; i++ ){
    as->cost += ( 0.5*y[i] + vc[i] ) * y[i];
    lambda[i] = y[i] + vc[i];
  }
  _zQPActiveSetBwdSubst( as, lambda );
  for( i=k; i<n; i++ ){
    as->cost -= 0.5*vc[i]*vc[i];
    y[i] = -vc[i];
  }
  as->znorm = zRawVecNorm( y, n );
}

/* find the minimum point with the active constraints satisfied in equality, which is refined by one
 * step to satisfy them accurately. _zQPActiveSetFindMultiplier() has to be called in advance. */
static void _zQPActiveSetFindPoint(zQPActiveSet *as, const zMat a, const zVec b)
{
  int i, n, k;
  double *x, *w;

  n = zVecSizeNC(as->x);
  k = zIndexSizeNC(as->ia);
  x = zVecBufNC(as->x);
  w = zVecBufNC(as->_w);
  zRawVecZero( x, n );
  for( i=0; i<n; i++ )
    zRawVecCatDRC( x, zVecElemNC(as->_y,i), zMatRowBufNC(as->v,i), n );
  for( i=0; i<k; i++ )
    w[i] = zVecElemNC(b,zIndexElemNC(as->ia,i))
      - zRawVecInnerProd( zMatRowBufNC(a,zIndexElemNC(as->ia,i)), x, n );
  _zQPActiveSetFwdSubst( as, w );
  for( i=0; i<k; i++ )
    zRawVecCatDRC( x, w[i], zMatRowBufNC(as->v,i), n );
}

/* check if vector/matrix sizes are consistent and the quadratic term matrix is symmetric.
 * a and b have to be both the null pointers if no constraint is given. */
static bool _zQPCheck(const zMat q, const zVec c, const zMat a, const zVec b, const zVec ans)
{
  if( !zMatIsSymmetric( q ) ){
    ZRUNERROR( ZM_ERR_MAT_NOTSYMMETRIC );
    return false;
  }
  if( !zMatRowVecSizeEqual( q, c ) || !zVecSizeEqual( c, ans ) || ( !a ) != ( !b ) ||
      ( a && ( !zMatRowVecSizeEqual( a, b ) || !zMatColVecSizeEqual( a, ans ) ) ) ){
    ZRUNERROR( ZM_ERR_MAT_SIZEMISMATCH_VEC );
    return false;
  }
  return true;
}

/* ********************************************************** */
/* primal active set method
 *//* ******************************************************* */

/* get initial feasible solution and active set by simplex method. */
static bool _zQPASMInitBase(zQPActiveSet *as, const zMat a, const zVec b, zVec x)
{
  zLPTableau tab;
  double dnorm, d2norm;
  int i, n, i_to_activate;
  bool ret = true;

  tab.a = zMatAlloc( zMatRowSizeNC(a), 2 * ( zMatColSizeNC(a) + zMatRowSizeNC(a) ) );
  tab.b = zVecAlloc( zMatRowSizeNC(a) );
  tab.c = zVecAlloc( zMatColSizeNC(tab.a) );
  tab.ib = zIndexCreate( zMatRowSizeNC(a) );
  tab.in = zIndexCreate( zMatColSizeNC(tab.a) - zMatRowSizeNC(a) );
  tab.ir = zIndexCreate( zMatRowSizeNC(a) );
  /* the tableau is not rebuilt, since the coefficients do not directly correspond to a. */
  tab._a_org = NULL;
  tab._b_org = tab._c_org = NULL;
  tab._ir_org = NULL;
  tab._is_small_pivot = false;
  if( !tab.a || !tab.b ||!tab.c || !tab.ib || !tab.in || !tab.ir ){
    zLPTableauDestroy( &tab );
    return false;
  }
  n = 2 * zMatColSizeNC(a);
  for( i=0; i<zVecSizeNC(b); i++ ){
    if( zVecElemNC(b,i) >= 0 ){
      zRawVecCopy( zMatRowBufNC(a,i), zMatRowBufNC(tab.a,i), zMatColSizeNC(a) );
      zRawVecRev( zMatRowBufNC(a,i), zMatRowBufNC(tab.a,i)+zMatColSize(a), zMatColSizeNC(a) );
      zMatSetElemNC( tab.a, i, n+i,-1.0 );
      zVecSetElemNC( tab.b, i, zVecElemNC(b,i) );
    } else{
      zRawVecRev( zMatRowBufNC(a,i), zMatRowBufNC(tab.a,i), zMatColSizeNC(a) );
      zRawVecCopy( zMatRowBufNC(a,i), zMatRowBufNC(tab.a,i)+zMatColSize(a), zMatColSizeNC(a) );
      zMatSetElemNC( tab.a, i, n+i, 1.0 );
      zVecSetElemNC( tab.b, i,-zVecElemNC(b,i) );
    }
    /* a and b are normalized so that all constraints are evaluated by a common tolerance. */
    if( as->anorm[i] > 0 ){
      zRawVecDivDRC( zMatRowBufNC(tab.a,i), as->anorm[i], n );
      zVecElemNC(tab.b,i) /= as->anorm[i];
    }
    zMatSetElemNC( tab.a, i, zIndexSizeNC(tab.in)+i, 1.0 );
  }
  for( i=zIndexSizeNC(tab.in); i<zVecSizeNC(tab.c); i++ )
    zVecSetElemNC( tab.c, i, 1.0 );
  tab.d = 0;
  zIndexOrder( tab.ib, zIndexSizeNC(tab.in) );
  zIndexOrder( tab.in, 0 );
  zIndexOrder( tab.ir, 0 );
  if( !zLPTableauFindFeasibleBase( &tab ) ){
    ret = false;
    goto TERMINATE;
  }
  /* rearrange initial feasible solution and active set, where the constraints whose slack variables
   * are not in the bases are active. */
  for( i=0; i<zIndexSizeNC(tab.ir); i++ )
    as->is_active[zIndexElemNC(tab.ir,i)] = true;
  zVecZero( x );
  for( i=0; i<zIndexSizeNC(tab.ib); i++ ){
    if( zIndexElemNC(tab.ib,i) < zMatColSizeNC(a) ){
      zVecSetElemNC( x, zIndexElemNC(tab.ib,i), zVecElemNC(tab.b,zIndexElemNC(tab.ir,i)) );
    } else
    if( ( i_to_activate = zIndexElemNC(tab.ib,i) - n ) < 0 ){
      zVecSetElemNC( x, zIndexElemNC(tab.ib,i)-zMatColSizeNC(a),-zVecElemNC(tab.b,zIndexElemNC(tab.ir,i)) );
    } else
    if( i_to_activate < zMatRowSizeNC(a) ){
      as->is_active[i_to_activate] = false;
    } else{
      ZRUNERROR( ZM_ERR_FATAL );
      ret = false;
      goto TERMINATE;
    }
  }
  /* the active constraints are added one by one, where linearly dependent ones are skipped. */
  for( i=0; i<zMatRowSizeNC(a); i++ )
    if( as->is_active[i] ){
      as->is_active[i] = false;
      if( _zQPActiveSetIsIndep( as, a, i, &dnorm, &d2norm ) ) _zQPActiveSetAdd( as, i );
    }
 TERMINATE:
  zLPTableauDestroy( &tab );
  return ret;
}

/* find the constraint that blocks the move of the current feasible solution x toward the minimum point
 * with the active constraints. The ratio of the move until it is blocked is stored where ratio points.
 * -1 is returned if no constraint blocks. */
static int _zQPASMFindBlocking(const zQPActiveSet *as, const zMat a, const zVec b, const zVec x, double *ratio)
{
  int i, imin = -1, n;
  double ap, apmin = 0, ax, d, scale;

  n = zVecSizeNC(x);
  /* a constraint is regarded as blocking if the inner product of the constraint vector and the step
   * is negative beyond the round-off errors, which are proportional to the norms of the current
   * solution and the minimum point. */
  scale = zTOL * zMax( zVecNorm(as->x), zVecNorm(x) );
  for( *ratio=1, i=0; i<as->m; i++ ){
    if( as->is_active[i] || as->is_passed[i] ) continue;
    ap = zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(as->x), n );
    if( zVecElemNC(b,i) <= ap ) continue;
    ap -= ( ax = zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(x), n ) );
    if( ap >= -scale * as->anorm[i] ) continue;
    if( ( d = ( zVecElemNC(b,i) - ax ) / ap ) < 0 ) d = 0;
    if( imin < 0 || d < *ratio - zTOL ){
      *ratio = d;
      imin = i;
      apmin = ap;
    } else
    if( d < *ratio + zTOL ){ /* tie (degenerate case): prefer a constraint more transversal to the step */
      if( ap / as->anorm[i] < apmin / as->anorm[imin] ){
        imin = i;
        apmin = ap;
      }
      if( d < *ratio ) *ratio = d;
    }
  }
  return imin;
}

/* move the current feasible solution x toward the minimum point with the active constraints, and add
 * a blocking constraint to active set if any. If no constraint blocks, x is replaced with the minimum
 * point and the false value is returned.
 * The cost at x is updated where cost points. */
static bool _zQPASMAddEq(zQPActiveSet *as, const zMat a, const zVec b, zVec x, double *cost)
{
  int i;
  double ratio, dnorm, d2norm;

  /* the minimum point coincides with the current solution if active set determines the solution uniquely. */
  if( zIndexSizeNC(as->ia) >= zVecSizeNC(x) ) return false;
  _zQPActiveSetFindPoint( as, a, b );
  while( ( i = _zQPASMFindBlocking( as, a, b, x, &ratio ) ) >= 0 ){
    if( _zQPActiveSetIsIndep( as, a, i, &dnorm, &d2norm ) ){
      *cost = as->cost + ( 1 - ratio ) * ( 1 - ratio ) * ( *cost - as->cost );
      zVecInterDivDRC( x, as->x, ratio );
      _zQPActiveSetAdd( as, i );
      return true;
    }
    /* a constraint linearly dependent on the active constraints blocks only due to the round-off error. */
    as->is_passed[i] = true;
  }
  *cost = as->cost;
  zVecCopyNC( as->x, x );
  return false;
}

/* delete an active constraint with the most negative Lagrange multiplier. */
static bool _zQPASMDelEq(zQPActiveSet *as)
{
  int i, imin;
  double lambda_min;

  for( lambda_min=0, imin=-1, i=0; i<zIndexSizeNC(as->ia); i++ )
    if( zVecElemNC(as->lambda,i) < lambda_min ){
      lambda_min = zVecElemNC(as->lambda,i);
      imin = i;
    }
  if( imin < 0 ) return false;
  _zQPActiveSetDel( as, imin );
  return true;
}

/* solve quadratic programming by active set method. */
bool zQPSolveASM(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost)
{
  zQPActiveSet as;
  zVec x;
  double cost_x, cost_min;
  int stall = 0, stall_max;
  bool ret = false;

  if( !_zQPCheck( q, c, a, b, ans ) ) return false;
  x = zVecAlloc( zVecSizeNC(c) ); /* current feasible solution */
  if( !_zQPActiveSetInit( &as, q, c, a ) || !x ) goto TERMINATE;
  if( a && !_zQPASMInitBase( &as, a, b, x ) ) goto TERMINATE;
  cost_x = cost_min = zQuadraticValue( q, c, x );
  /* an exchange of active constraints takes two iterations, and might be repeated more times than
   * the number of constraints at a point where many constraints cross. */
  stall_max = 5 * ( zVecSizeNC(c) + zMatRowSize(a) );
  do{
    _zQPActiveSetFindMultiplier( &as, b );
    if( !_zQPASMAddEq( &as, a, b, x, &cost_x ) && !_zQPASMDelEq( &as ) ) break; /* optimal */
    /* the cost strictly decreases whenever the current solution moves in theory, so that active set never
     * returns to the previous ones. The iteration is regarded as stalled if the minimum cost is not
     * updated more than stall_max times consecutively. The move of the solution is not a sign of progress,
     * since the solution might go around due to the round-off error without reducing the cost. */
    if( cost_x < cost_min ){
      cost_min = cost_x;
      stall = 0;
    } else
      stall++;
  } while( stall <= stall_max );
  if( stall > stall_max ){
    ZRUNWARN( ZM_ERR_OPT_TRAPPED );
    goto TERMINATE;
  }
  _zQPActiveSetFindPoint( &as, a, b );
  zVecCopyNC( as.x, ans );
  if( cost ) *cost = zQuadraticValue( q, c, ans );
  ret = true;
 TERMINATE:
  _zQPActiveSetDestroy( &as );
  zVecFree( x );
  return ret;
}

/* ********************************************************** */
/* Goldfarb-Idnani's dual active set method
 *
 * D. Goldfarb and A. Idnani, A numerically stable dual method for solving strictly convex quadratic
 * programs, Mathematical Programming, 27(1), pp. 1-33, 1983.
 *
 * The method starts from the unconstrained minimum, and adds violated constraints to the active set
 * one by one with the Lagrange multipliers kept non-negative.
 * V and L_W correspond to J^T and R^T in the paper, respectively.
 *//* ******************************************************* */

/* residual of the i-th constraint. */
static double _zQPGIResidual(const zQPActiveSet *as, const zMat a, const zVec b, int i)
{
  return zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(as->x), zVecSizeNC(as->x) ) - zVecElemNC(b,i);
}

/* find the most violated constraint in terms of the distance from the current solution.
 * -1 is returned if all constraints are satisfied. */
static int _zQPGIFindViolated(const zQPActiveSet *as, const zMat a, const zVec b)
{
  int i, p = -1;
  double s, s_min;

  s_min = -zTOL * zVecNorm(as->x);
  for( i=0; i<zMatRowSize(a); i++ ){
    if( as->is_active[i] || as->is_passed[i] ) continue;
    s = _zQPGIResidual( as, a, b, i );
    if( as->anorm[i] == 0 ){ /* inconsistent if s < 0, which is found when it is added */
      if( s < 0 ) return i;
      continue;
    }
    if( ( s /= as->anorm[i] ) < s_min ){
      s_min = s;
      p = i;
    }
  }
  return p;
}

/* move the current solution and the Lagrange multipliers until the p-th constraint is satisfied,
 * where the active constraints of which the Lagrange multipliers vanish on the way are deleted,
 * and add the constraint to the active set. */
static bool _zQPGIStep(zQPActiveSet *as, const zMat a, const zVec b, int p)
{
  int i, j, n, k;
  double *d, *r, s, t1, t2, d2, rnorm, scale;
  bool is_dependent, is_first;

  n = zVecSizeNC(as->x);
  d = zVecBufNC(as->d);
  r = zVecBufNC(as->r);
  for( i=0; i<zIndexSizeNC(as->ia); i++ ) /* negative only due to the round-off error */
    if( zVecElemNC(as->lambda,i) < 0 ) zVecSetElemNC( as->lambda, i, 0 );
  for( is_first=true; ; is_first=false ){
    k = zIndexSizeNC(as->ia);
    s = _zQPGIResidual( as, a, b, p );
    is_dependent = !_zQPActiveSetIsIndep( as, a, p, &scale, &d2 );
    for( i=0; i<k; i++ )
      scale += fabs( r[i] ) * zRawVecNorm( zMatRowBufNC(as->lw,i), i+1 );
    /* a constraint linearly dependent on the active constraints is consistent with them if it is
     * violated only due to the round-off error. */
    if( is_dependent && is_first && -s <= zTOL * scale * as->znorm ){
      as->is_passed[p] = true;
      return true;
    }
    /* step length to make a Lagrange multiplier vanish */
    for( t1=HUGE_VAL, j=-1, i=0; i<k; i++ ){
      rnorm = r[i] * zRawVecNorm( zMatRowBufNC(as->lw,i), i+1 );
      if( rnorm > zTOL * scale && zVecElemNC(as->lambda,i) < t1 * r[i] ){
        t1 = zVecElemNC(as->lambda,i) / r[i];
        j = i;
      }
    }
    /* step length to satisfy the constraint */
    t2 = is_dependent ? HUGE_VAL : zMax( -s, 0 ) / ( d2 * d2 );
    if( !is_dependent && t2 <= t1 ){
      _zQPActiveSetAdd( as, p );
      return true;
    }
    if( j < 0 ){
      ZRUNWARN( ZM_ERR_OPT_UNSOLVABLE );
      return false;
    }
    if( !is_dependent )
      for( i=k; i<n; i++ )
        zRawVecCatDRC( zVecBufNC(as->x), t1*d[i], zMatRowBufNC(as->v,i), n );
    for( i=0; i<k; i++ )
      zVecSetElemNC( as->lambda, i, zMax( zVecElemNC(as->lambda,i) - t1*r[i], 0 ) );
    _zQPActiveSetDel( as, j );
  }
}

/* solve quadratic programming by Goldfarb-Idnani's dual method. */
bool zQPSolveGI(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost)
{
  zQPActiveSet as;
  double cost_max;
  int p, stall = 0;
  bool ret = false;

  if( !_zQPCheck( q, c, a, b, ans ) ) return false;
  if( !_zQPActiveSetInit( &as, q, c, a ) ) goto TERMINATE;
  _zQPActiveSetFindMultiplier( &as, b );
  _zQPActiveSetFindPoint( &as, a, b );
  cost_max = as.cost;
  while( ( p = _zQPGIFindViolated( &as, a, b ) ) >= 0 ){
    if( !_zQPGIStep( &as, a, b, p ) ) goto TERMINATE;
    if( as.is_passed[p] ) continue;
    _zQPActiveSetFindMultiplier( &as, b );
    _zQPActiveSetFindPoint( &as, a, b );
    /* the cost strictly increases whenever a constraint is added, so that the active set never
     * returns to the previous ones. the iteration is regarded as stalled if the cost does not
     * increase more times consecutively than the number of constraints. */
    if( as.cost > cost_max ){
      cost_max = as.cost;
      stall = 0;
    } else
    if( ++stall > zMatRowSizeNC(a) ){
      ZRUNWARN( ZM_ERR_OPT_TRAPPED );
      goto TERMINATE;
    }
  }
  zVecCopyNC( as.x, ans );
  if( cost ) *cost = zQuadraticValue( q, c, ans );
  ret = true;
 TERMINATE:
  _zQPActiveSetDestroy( &as );
  return ret;
}

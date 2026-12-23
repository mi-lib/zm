/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_opt_qp_gi - optimization tools: Goldfarb-Idnani's dual method for quadratic programming.
 */

#include <zm/zm_opt.h>

/* D. Goldfarb and A. Idnani, A numerically stable dual method for solving strictly convex quadratic
 * programs, Mathematical Programming, 27(1), pp. 1-33, 1983.
 *
 * The method starts from the unconstrained minimum, and adds violated constraints to the active set
 * one by one with the Lagrange multipliers kept non-negative.
 * With the Cholesky factor L of Q (Q = L L^T), an orthogonal matrix U and the coefficient matrix A_W of
 * the active constraints, V = U L^-1 and a lower triangular matrix L_W that satisfy
 *   A_W V^T = [ L_W O ]
 * are maintained. The minimum point with the active constraints satisfied in equality is
 *   x = V1^T y - V2^T V2 c, L_W y = b_W,
 * and the Lagrange multipliers are the solution of L_W^T lambda = y + V1 c, where V1 and V2 are the
 * upper rows of V corresponding to the active constraints and the rest, respectively.
 * V and L_W correspond to J^T and R^T in the paper, respectively.
 */
typedef struct{
  zMat v;          /* U L^-1 */
  zMat lw;         /* lower triangular factor of the active constraints */
  zIndex ia;       /* active constraints corresponding to the rows of lw */
  zVec lambda;     /* Lagrange multipliers corresponding to the rows of lw */
  zVec x;          /* current solution */
  double cost;     /* cost of the current solution */
  double znorm;    /* norm of L^T x */
  double *anorm;   /* norms of the coefficient vectors of the constraints */
  bool *is_active; /* flags of the active constraints */
  bool *is_passed; /* flags of the constraints violated only due to the round-off error */
  /* workspace */
  zVec _d;
  zVec _r;
  zVec _t;
  zVec _y;
  zVec _w;
} zQPGI;

/* initialize working space. */
static bool _zQPGIInit(zQPGI *qpgi, const zMat q, const zMat a)
{
  zMat l;
  zIndex il;
  double *vi;
  int i, j, n, m;
  bool ret = false;

  n = zMatRowSizeNC(q);
  m = zMatRowSize(a); /* a is the null pointer if no constraint is given */
  l = zMatAllocSqr( n );
  il = zIndexCreate( n );
  qpgi->v = zMatAllocSqr( n );
  qpgi->lw = zMatAllocSqr( n );
  qpgi->ia = zIndexAlloc( n );
  qpgi->lambda = zVecAlloc( n );
  qpgi->x = zVecAlloc( n );
  qpgi->anorm = zAlloc( double, m );
  qpgi->is_active = zAlloc( bool, m );
  qpgi->is_passed = zAlloc( bool, m );
  qpgi->_d = zVecAlloc( n );
  qpgi->_r = zVecAlloc( n );
  qpgi->_t = zVecAlloc( n );
  qpgi->_y = zVecAlloc( n );
  qpgi->_w = zVecAlloc( n );
  if( !l || !il || !qpgi->v || !qpgi->lw || !qpgi->ia || !qpgi->lambda || !qpgi->x ||
      ( m > 0 && ( !qpgi->anorm || !qpgi->is_active || !qpgi->is_passed ) ) ||
      !qpgi->_d || !qpgi->_r || !qpgi->_t || !qpgi->_y || !qpgi->_w ) goto TERMINATE;
  if( zMatDecompCholesky( q, l, il ) < n ){
    ZRUNERROR( ZM_ERR_OPT_NONCONVEX );
    goto TERMINATE;
  }
  for( i=0; i<n; i++ ){ /* V = L^-1 */
    vi = zMatRowBufNC(qpgi->v,i);
    vi[zIndexElemNC(il,i)] = 1;
    for( j=0; j<i; j++ )
      zRawVecCatDRC( vi, -zMatElemNC(l,zIndexElemNC(il,i),j), zMatRowBufNC(qpgi->v,j), n );
    zRawVecDivDRC( vi, zMatElemNC(l,zIndexElemNC(il,i),i), n );
  }
  for( i=0; i<m; i++ ){
    qpgi->anorm[i] = zRawVecNorm( zMatRowBufNC(a,i), n );
    qpgi->is_active[i] = qpgi->is_passed[i] = false;
  }
  zIndexSetSize( qpgi->ia, 0 );
  ret = true;
 TERMINATE:
  zMatFree( l );
  zIndexFree( il );
  return ret;
}

/* destroy working space. */
static void _zQPGIDestroy(zQPGI *qpgi)
{
  zMatFreeAtOnce( 2, qpgi->v, qpgi->lw );
  zIndexFree( qpgi->ia );
  zVecFreeAtOnce( 7, qpgi->lambda, qpgi->x, qpgi->_d, qpgi->_r, qpgi->_t, qpgi->_y, qpgi->_w );
  zFree( qpgi->anorm );
  zFree( qpgi->is_active );
  zFree( qpgi->is_passed );
}

/* y = L_W^-1 y. */
static void _zQPGIFwdSubst(const zQPGI *qpgi, double *y)
{
  int i;

  for( i=0; i<zIndexSizeNC(qpgi->ia); i++ )
    y[i] = ( y[i] - zRawVecInnerProd( zMatRowBufNC(qpgi->lw,i), y, i ) ) / zMatElemNC(qpgi->lw,i,i);
}

/* y = L_W^-T y. */
static void _zQPGIBwdSubst(const zQPGI *qpgi, double *y)
{
  int i;

  for( i=zIndexSizeNC(qpgi->ia)-1; i>=0; i-- ){
    y[i] /= zMatElemNC(qpgi->lw,i,i);
    zRawVecCatDRC( y, -y[i], zMatRowBufNC(qpgi->lw,i), i );
  }
}

/* add the p-th constraint to the active set, where the factors are updated by Householder's
 * reflection. d = V a_p is supposed to be computed in advance. */
static void _zQPGIAddCon(zQPGI *qpgi, int p)
{
  int i, k, n;
  double *d, *w, sigma, vv;

  n = zVecSizeNC(qpgi->x);
  k = zIndexSizeNC(qpgi->ia);
  d = zVecBufNC(qpgi->_d);
  w = zVecBufNC(qpgi->_w);
  sigma = zRawVecNorm( d+k, n-k );
  if( d[k] > 0 ) sigma = -sigma;
  zRawVecCopy( d, zMatRowBufNC(qpgi->lw,k), k );
  zMatSetElemNC( qpgi->lw, k, k, sigma );
  /* the reflection to map the lower part of d onto the k-th axis is applied to the lower rows of V. */
  d[k] -= sigma;
  vv = zRawVecSqrNorm( d+k, n-k );
  zRawVecZero( w, n );
  for( i=k; i<n; i++ )
    zRawVecCatDRC( w, d[i], zMatRowBufNC(qpgi->v,i), n );
  for( i=k; i<n; i++ )
    zRawVecCatDRC( zMatRowBufNC(qpgi->v,i), -2*d[i]/vv, w, n );
  zIndexSetSize( qpgi->ia, k+1 );
  zIndexSetElemNC( qpgi->ia, k, p );
  qpgi->is_active[p] = true;
}

/* delete the j-th active constraint, where the factors are updated by Givens's rotations. */
static void _zQPGIDelCon(zQPGI *qpgi, int j)
{
  int i, r, n, k;
  double a, b, h, cs, sn, t1, t2;

  n = zVecSizeNC(qpgi->x);
  k = zIndexSizeNC(qpgi->ia) - 1;
  qpgi->is_active[zIndexElemNC(qpgi->ia,j)] = false;
  for( i=j; i<k; i++ ){
    zRawVecCopy( zMatRowBufNC(qpgi->lw,i+1), zMatRowBufNC(qpgi->lw,i), i+2 );
    zIndexSetElemNC( qpgi->ia, i, zIndexElemNC(qpgi->ia,i+1) );
    zVecSetElemNC( qpgi->lambda, i, zVecElemNC(qpgi->lambda,i+1) );
  }
  zIndexSetSize( qpgi->ia, k );
  /* each of the rows from the j-th has a non-zero component next to the diagonal, which is
   * eliminated by a rotation of the columns applied to the corresponding rows of V. */
  for( i=j; i<k; i++ ){
    a = zMatElemNC(qpgi->lw,i,i);
    b = zMatElemNC(qpgi->lw,i,i+1); /* non-zero, since it was a diagonal component */
    h = sqrt( a*a + b*b );
    cs = a / h;
    sn = b / h;
    for( r=i; r<k; r++ ){
      t1 = zMatElemNC(qpgi->lw,r,i);
      t2 = zMatElemNC(qpgi->lw,r,i+1);
      zMatSetElemNC( qpgi->lw, r, i,   cs*t1 + sn*t2 );
      zMatSetElemNC( qpgi->lw, r, i+1,-sn*t1 + cs*t2 );
    }
    for( r=0; r<n; r++ ){
      t1 = zMatElemNC(qpgi->v,i,r);
      t2 = zMatElemNC(qpgi->v,i+1,r);
      zMatSetElemNC( qpgi->v, i,   r, cs*t1 + sn*t2 );
      zMatSetElemNC( qpgi->v, i+1, r,-sn*t1 + cs*t2 );
    }
  }
}

/* find the minimum point with the active constraints satisfied in equality, the Lagrange multipliers
 * and the cost directly from the factors, so that the round-off error is not accumulated. */
static void _zQPGISolveEq(zQPGI *qpgi, const zVec c, const zMat a, const zVec b)
{
  int i, n, k;
  double *t, *y, *lambda;

  n = zVecSizeNC(qpgi->x);
  k = zIndexSizeNC(qpgi->ia);
  t = zVecBufNC(qpgi->_t);
  y = zVecBufNC(qpgi->_y);
  lambda = zVecBufNC(qpgi->lambda);
  zMulMatVecNC( qpgi->v, c, qpgi->_t );
  for( i=0; i<k; i++ )
    y[i] = zVecElemNC(b,zIndexElemNC(qpgi->ia,i));
  _zQPGIFwdSubst( qpgi, y );
  for( qpgi->cost=0, i=0; i<k; i++ ){
    qpgi->cost += ( 0.5*y[i] + t[i] ) * y[i];
    lambda[i] = y[i] + t[i];
  }
  _zQPGIBwdSubst( qpgi, lambda );
  for( i=0; i<k; i++ )
    if( lambda[i] < 0 ) lambda[i] = 0; /* negative only due to the round-off error */
  for( i=k; i<n; i++ ){
    qpgi->cost -= 0.5*t[i]*t[i];
    y[i] = -t[i];
  }
  qpgi->znorm = zRawVecNorm( y, n );
  zVecZero( qpgi->x );
  for( i=0; i<n; i++ )
    zRawVecCatDRC( zVecBufNC(qpgi->x), y[i], zMatRowBufNC(qpgi->v,i), n );
  /* refine the solution by one step to satisfy the active constraints accurately. */
  for( i=0; i<k; i++ )
    y[i] = zVecElemNC(b,zIndexElemNC(qpgi->ia,i))
      - zRawVecInnerProd( zMatRowBufNC(a,zIndexElemNC(qpgi->ia,i)), zVecBufNC(qpgi->x), n );
  _zQPGIFwdSubst( qpgi, y );
  for( i=0; i<k; i++ )
    zRawVecCatDRC( zVecBufNC(qpgi->x), y[i], zMatRowBufNC(qpgi->v,i), n );
}

/* residual of the i-th constraint. */
static double _zQPGIResidual(const zQPGI *qpgi, const zMat a, const zVec b, int i)
{
  return zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(qpgi->x), zVecSizeNC(qpgi->x) ) - zVecElemNC(b,i);
}

/* find the most violated constraint in terms of the distance from the current solution.
 * -1 is returned if all constraints are satisfied. */
static int _zQPGIFindViolated(const zQPGI *qpgi, const zMat a, const zVec b)
{
  int i, p = -1;
  double s, s_min;

  s_min = -zTOL * zVecNorm(qpgi->x);
  for( i=0; i<zMatRowSize(a); i++ ){
    if( qpgi->is_active[i] || qpgi->is_passed[i] ) continue;
    s = _zQPGIResidual( qpgi, a, b, i );
    if( qpgi->anorm[i] == 0 ){ /* inconsistent if s < 0, which is found when it is added */
      if( s < 0 ) return i;
      continue;
    }
    if( ( s /= qpgi->anorm[i] ) < s_min ){
      s_min = s;
      p = i;
    }
  }
  return p;
}

/* move the current solution and the Lagrange multipliers until the p-th constraint is satisfied,
 * where the active constraints of which the Lagrange multipliers vanish on the way are deleted,
 * and add the constraint to the active set. */
static bool _zQPGIStep(zQPGI *qpgi, const zMat a, const zVec b, int p)
{
  int i, j, n, k;
  double *d, *r, s, t1, t2, d2, rnorm, scale;
  bool is_dependent, is_first;

  n = zVecSizeNC(qpgi->x);
  d = zVecBufNC(qpgi->_d);
  r = zVecBufNC(qpgi->_r);
  for( is_first=true; ; is_first=false ){
    k = zIndexSizeNC(qpgi->ia);
    s = _zQPGIResidual( qpgi, a, b, p );
    zRawMulMatVec( zMatBufNC(qpgi->v), n, zMatRowBufNC(a,p), n, n, d ); /* d = V a_p */
    zRawVecCopy( d, r, k );
    _zQPGIBwdSubst( qpgi, r );
    scale = zRawVecNorm( d, n );
    d2 = zRawVecNorm( d+k, n-k );
    is_dependent = d2 <= zTOL * scale;
    for( i=0; i<k; i++ )
      scale += fabs( r[i] ) * zRawVecNorm( zMatRowBufNC(qpgi->lw,i), i+1 );
    /* a constraint linearly dependent on the active constraints is consistent with them if it is
     * violated only due to the round-off error. */
    if( is_dependent && is_first && -s <= zTOL * scale * qpgi->znorm ){
      qpgi->is_passed[p] = true;
      return true;
    }
    /* step length to make a Lagrange multiplier vanish */
    for( t1=HUGE_VAL, j=-1, i=0; i<k; i++ ){
      rnorm = r[i] * zRawVecNorm( zMatRowBufNC(qpgi->lw,i), i+1 );
      if( rnorm > zTOL * scale && zVecElemNC(qpgi->lambda,i) < t1 * r[i] ){
        t1 = zVecElemNC(qpgi->lambda,i) / r[i];
        j = i;
      }
    }
    /* step length to satisfy the constraint */
    t2 = is_dependent ? HUGE_VAL : zMax( -s, 0 ) / ( d2 * d2 );
    if( !is_dependent && t2 <= t1 ){
      _zQPGIAddCon( qpgi, p );
      for( i=0; i<zMatRowSizeNC(a); i++ ) qpgi->is_passed[i] = false;
      return true;
    }
    if( j < 0 ){
      ZRUNWARN( ZM_ERR_OPT_UNSOLVABLE );
      return false;
    }
    if( !is_dependent )
      for( i=k; i<n; i++ )
        zRawVecCatDRC( zVecBufNC(qpgi->x), t1*d[i], zMatRowBufNC(qpgi->v,i), n );
    for( i=0; i<k; i++ )
      zVecSetElemNC( qpgi->lambda, i, zMax( zVecElemNC(qpgi->lambda,i) - t1*r[i], 0 ) );
    _zQPGIDelCon( qpgi, j );
  }
}

/* check if vector/matrix sizes are consistent and the quadratic term matrix is symmetric.
 * a and b have to be both the null pointers if no constraint is given. */
static bool _zQPGICheck(const zMat q, const zVec c, const zMat a, const zVec b, const zVec ans)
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

/* solve quadratic programming by Goldfarb-Idnani's dual method. */
bool zQPSolveGI(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost)
{
  zQPGI qpgi;
  double cost_max;
  int p, stall = 0;
  bool ret = false;

  if( !_zQPGICheck( q, c, a, b, ans ) ) return false;
  if( !_zQPGIInit( &qpgi, q, a ) ) goto TERMINATE;
  _zQPGISolveEq( &qpgi, c, a, b );
  cost_max = qpgi.cost;
  while( ( p = _zQPGIFindViolated( &qpgi, a, b ) ) >= 0 ){
    if( !_zQPGIStep( &qpgi, a, b, p ) ) goto TERMINATE;
    if( qpgi.is_passed[p] ) continue;
    _zQPGISolveEq( &qpgi, c, a, b );
    /* the cost strictly increases whenever a constraint is added, so that the active set never
     * returns to the previous ones. the iteration is regarded as stalled if the cost does not
     * increase more times consecutively than the number of constraints. */
    if( qpgi.cost > cost_max ){
      cost_max = qpgi.cost;
      stall = 0;
    } else
    if( ++stall > zMatRowSizeNC(a) ){
      ZRUNWARN( ZM_ERR_OPT_TRAPPED );
      goto TERMINATE;
    }
  }
  zVecCopyNC( qpgi.x, ans );
  if( cost ) *cost = zQuadraticValue( q, c, ans );
  ret = true;
 TERMINATE:
  _zQPGIDestroy( &qpgi );
  return ret;
}

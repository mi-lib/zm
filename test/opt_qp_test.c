#include <zm/zm_opt.h>

typedef bool (* qp_solver_t)(const zMat q, const zVec c, const zMat a, const zVec b, zVec ans, double *cost);

bool generate_qp(int n, int m, double xmin, double xmax, zMat *q, zVec *c, zMat *a, zVec *b, zVec *ans)
{
  zMat r;
  zVec l, d;
  bool ret = false;
  int i;

  *q = zMatAllocSqr( n );
  *c = zVecAlloc( n );
  *a = zMatAlloc( m, n );
  *b = zVecAlloc( m );
  *ans = zVecAlloc( n );
  r = zMatAllocSqr( n );
  l = zVecAlloc( m );
  d = zVecAlloc( n );
  if( !*q || !*c || !*a || !*b || !*ans || !r || !l || !d ) goto TERMINATE;

  zVecRandUniform( *ans, xmin, xmax ); /* optimum answer */
  for( i=0; i<zVecSizeNC(l); i++ ) /* lambda vector */
    zVecSetElemNC( l, i, zRandI(0,1) == 0 ? zRandF( 1.0, 5.0 ) : 0 );

  zMatRandUniform( r, -10, 10 ); /* Q matrix */
  zMulMatTMat( r, r, *q );
  for( i=0; i<n; i++ )
    zMatElemNC(*q,i,i) += 1.0; /* to guarantee positive-definiteness of the matrix. */
  zMatRandUniform( *a, -10, 10 ); /* A matrix */
  zMulMatTVec( *a, l, *c ); /* c vector */
  zMulMatVec( *q, *ans, d );
  zVecSubDRC( *c, d );
  zMulMatVec( *a, *ans, *b ); /* b vector */
  for( i=0; i<zVecSizeNC(l); i++ )
    if( zVecElemNC(l,i) == 0 ) zVecElemNC(*b,i) -= zRandF( 1.0, 10.0 );
  ret = true;

 TERMINATE:
  zMatFree( r );
  zVecFree( l );
  zVecFree( d );
  if( !ret ){
    zMatFree( *q );
    zVecFree( *c );
    zMatFree( *a );
    zVecFree( *b );
    zVecFree( *ans );
  }
  return ret;
}

void check_answer(zVec x, zVec ans, double tol, bool *result)
{
  if( !zVecEqual( x, ans, tol ) ){
    *result = false;
    eprintf( ">> failure case detected <<\n" );
    zVecSubDRC( x, ans );
    zVecFPrint( stderr, x );
  }
}

bool check_qp_regular(qp_solver_t solver)
{
  zMat q, a;
  zVec c, b, ans, x;
  double cost;
  const int n = 10, m = 10;
  const double tol = 1.0e-8;
  int num_trial = 10;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp( n, m, -10, 10, &q, &c, &a, &b, &ans ) ) return false;
    x = zVecAlloc( n );
    if( !solver( q, c, a, b, x, &cost ) ) result = false;
    check_answer( x, ans, tol, &result );
    zMatFreeAtOnce( 2, q, a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  return result;
}

/* a random matrix with orthonormal rows (the row size has to be not greater than the column size). */
bool mat_rand_orthonormal_row(zMat m)
{
  zMat r, l;
  zIndex index;
  bool ret;

  r = zMatAlloc( zMatRowSizeNC(m), zMatColSizeNC(m) );
  l = zMatAllocSqr( zMatRowSizeNC(m) );
  index = zIndexCreate( zMatRowSizeNC(m) );
  if( ( ret = r && l && index ) ){
    zMatRandUniform( r, -1, 1 );
    ret = zMatDecompLQ( r, l, m, index ) == zMatRowSizeNC(m);
  }
  zMatFreeAtOnce( 2, r, l );
  zIndexFree( index );
  return ret;
}

/* generate a problem with a known solution, where the condition numbers of q and of the active
 * constraints are kq and ka, respectively, nd constraints linearly dependent on the active ones
 * are also active, and the solution is scaled by s. */
bool generate_qp_illcond(int n, int m, int na, int nd, double kq, double ka, double s, zMat q, zVec c, zMat a, zVec b, zVec ans)
{
  zMat u, f, g;
  zVec l, d;
  int i, j;
  bool ret = false;

  u = zMatAllocSqr( n );
  f = zMatAllocSqr( na );
  g = zMatAlloc( na, n );
  l = zVecAlloc( m );
  d = zVecAlloc( n );
  if( !u || !f || !g || !l || !d ) goto TERMINATE;
  if( !mat_rand_orthonormal_row( u ) || !mat_rand_orthonormal_row( f ) || !mat_rand_orthonormal_row( g ) ) goto TERMINATE;
  /* q = u^T diag(1...1/kq) u */
  for( i=0; i<n; i++ )
    zVecSetElemNC( d, i, pow( kq, -(double)i/(n-1) ) );
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ )
      zMatSetElemNC( q, i, j, 0 );
  for( i=0; i<n; i++ )
    for( j=0; j<n; j++ )
      zRawVecCatDRC( zMatRowBufNC(q,j), zVecElemNC(d,i)*zMatElemNC(u,i,j), zMatRowBufNC(u,i), n );
  for( i=0; i<n; i++ ) /* to be exactly symmetric */
    for( j=0; j<i; j++ )
      zMatElemNC(q,i,j) = zMatElemNC(q,j,i) = 0.5 * ( zMatElemNC(q,i,j) + zMatElemNC(q,j,i) );
  /* active constraints f diag(1...1/ka) g, and constraints dependent on them */
  zMatRandUniform( a, -1, 1 );
  for( i=0; i<na; i++ )
    zRawVecMulDRC( zMatRowBufNC(g,i), pow( ka, -(double)i/(na-1) ), n );
  for( i=0; i<na; i++ ){
    zRawVecZero( zMatRowBufNC(a,i), n );
    for( j=0; j<na; j++ )
      zRawVecCatDRC( zMatRowBufNC(a,i), zMatElemNC(f,i,j), zMatRowBufNC(g,j), n );
  }
  for( i=na; i<na+nd; i++ ){
    zRawVecMul( zMatRowBufNC(a,zRandI(0,na-1)), zRandF(-1,1), zMatRowBufNC(a,i), n );
    zRawVecCatDRC( zMatRowBufNC(a,i), zRandF(-1,1), zMatRowBufNC(a,zRandI(0,na-1)), n );
  }
  /* the solution, Lagrange multipliers and the constant vectors */
  zVecRandUniform( ans, -10*s, 10*s );
  zMulMatVec( a, ans, b );
  for( i=0; i<m; i++ ){
    if( i < na + nd )
      zVecSetElemNC( l, i, zRandF( 1, 5 ) * s );
    else{
      zVecSetElemNC( l, i, 0 );
      zVecElemNC(b,i) -= zRandF( 1, 10 ) * s * zRawVecNorm( zMatRowBufNC(a,i), n );
    }
  }
  zMulMatTVec( a, l, c );
  zMulMatVec( q, ans, d );
  zVecSubDRC( c, d );
  for( i=m-1; i>0; i-- ){ /* shuffle the constraints */
    j = zRandI( 0, i );
    zMatSwapRow( a, i, j );
    zVecSwap( b, i, j );
  }
  ret = true;
 TERMINATE:
  zMatFreeAtOnce( 3, u, f, g );
  zVecFreeAtOnce( 2, l, d );
  return ret;
}

/* relative error of the solution. */
bool check_answer_rel(zVec x, zVec ans, double tol)
{
  zVecSubDRC( x, ans );
  if( zVecNorm( x ) <= tol * zVecNorm( ans ) ) return true;
  eprintf( ">> failure case detected (relative error = %g) <<\n", zVecNorm( x ) / zVecNorm( ans ) );
  return false;
}

void check_qp_illcond(qp_solver_t solver, bool *result_illcond, bool *result_degenerate)
{
  zMat q, a;
  zVec c, b, ans, x;
  const int n = 30, m = 60, na = 15;
  const double tol_illcond = 1.0e-7, tol_degenerate = 1.0e-8;
  double s;
  int num_trial = 20;

  *result_illcond = *result_degenerate = true;
  q = zMatAllocSqr( n );
  a = zMatAlloc( m, n );
  c = zVecAlloc( n );
  b = zVecAlloc( m );
  ans = zVecAlloc( n );
  x = zVecAlloc( n );
  if( !q || !a || !c || !b || !ans || !x ) goto TERMINATE;
  for( ; num_trial>0; num_trial-- ){
    s = pow( 10, zRandF( -8, 8 ) );
    /* ill-conditioned quadratic term and active constraints */
    if( !generate_qp_illcond( n, m, na, 0, 1.0e6, 1.0e6, s, q, c, a, b, ans ) ) break;
    if( !solver( q, c, a, b, x, NULL ) || !check_answer_rel( x, ans, tol_illcond ) )
      *result_illcond = false;
    /* active constraints linearly dependent on each other */
    if( !generate_qp_illcond( n, m, na, 5, 1.0e4, 1.0e4, s, q, c, a, b, ans ) ) break;
    if( !solver( q, c, a, b, x, NULL ) || !check_answer_rel( x, ans, tol_degenerate ) )
      *result_degenerate = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 2, q, a );
  zVecFreeAtOnce( 4, c, b, ans, x );
}

/* unconstrained case, where both the constraint matrix and vector are the null pointers. */
void check_qp_unconstrained(qp_solver_t solver, bool *result, bool *result_mismatch)
{
  zMat q, r;
  zVec c, b, ans, x;
  const int n = 10;
  const double tol = 1.0e-10;
  int i, num_trial = 10;

  *result = *result_mismatch = true;
  q = zMatAllocSqr( n );
  r = zMatAllocSqr( n );
  c = zVecAlloc( n );
  b = zVecAlloc( n );
  ans = zVecAlloc( n );
  x = zVecAlloc( n );
  if( !q || !r || !c || !b || !ans || !x ) goto TERMINATE;
  for( ; num_trial>0; num_trial-- ){
    zMatRandUniform( r, -10, 10 );
    zMulMatTMat( r, r, q );
    for( i=0; i<n; i++ ) zMatElemNC(q,i,i) += 1.0; /* to guarantee positive-definiteness */
    zVecRandUniform( ans, -10, 10 );
    zMulMatVec( q, ans, c );
    zVecRevDRC( c ); /* c = -q ans */
    if( !solver( q, c, NULL, NULL, x, NULL ) || !check_answer_rel( x, ans, tol ) ) *result = false;
  }
  /* only one of the constraint matrix and vector is the null pointer */
  zEchoOff();
  if( solver( q, c, NULL, b, x, NULL ) || solver( q, c, r, NULL, x, NULL ) ) *result_mismatch = false;
  zEchoOn();
 TERMINATE:
  zMatFreeAtOnce( 2, q, r );
  zVecFreeAtOnce( 4, c, b, ans, x );
}

/* non-feasible problem, where a constraint a_i x >= b_i contradicts another constraint -a_i x >= -b_i + 1. */
bool check_qp_infeasible(qp_solver_t solver)
{
  zMat q, a;
  zVec c, b, ans, x;
  const int n = 10, m = 10;
  int num_trial = 10;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp( n, m, -10, 10, &q, &c, &a, &b, &ans ) ) return false;
    x = zVecAlloc( n );
    zRawVecRev( zMatRowBufNC(a,0), zMatRowBufNC(a,1), n );
    zVecSetElemNC( b, 1, -zVecElemNC(b,0) + 1 );
    zEchoOff();
    if( solver( q, c, a, b, x, NULL ) ) result = false;
    zEchoOn();
    zMatFreeAtOnce( 2, q, a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  return result;
}

/* equality constraints represented by pairs of opposite inequality constraints, where the coefficients
 * of the constraints have a variety of scales. */
bool check_qp_equality(qp_solver_t solver)
{
  zMat q, a;
  zVec c, b, ans, x;
  const int n = 10, m = 30, ne = 4;
  const double tol = 1.0e-9;
  double s;
  int i, num_trial = 100;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp( n, m, -10, 10, &q, &c, &a, &b, &ans ) ) return false;
    x = zVecAlloc( n );
    for( i=0; i<ne; i++ )
      zRawVecRev( zMatRowBufNC(a,i), zMatRowBufNC(a,ne+i), n );
    for( i=0; i<m; i++ ){
      s = pow( 10, zRandF( -6, 6 ) );
      zRawVecMulDRC( zMatRowBufNC(a,i), s, n );
      zVecSetElemNC( b, i, zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(ans), n ) );
      if( i >= 2*ne ) zVecElemNC(b,i) -= zRandF( 1.0, 10.0 ) * s;
    }
    zMulMatVec( q, ans, c );
    zVecRevDRC( c );
    for( i=0; i<ne; i++ ) /* the Lagrange multiplier of an equality constraint is either positive or negative. */
      zRawVecCatDRC( zVecBufNC(c), zRandF( -5, 5 ) / zRawVecNorm( zMatRowBufNC(a,i), n ), zMatRowBufNC(a,i), n );
    if( !solver( q, c, a, b, x, NULL ) || !check_answer_rel( x, ans, tol ) ) result = false;
    zMatFreeAtOnce( 2, q, a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  return result;
}

/* constraints with a variety of scales of coefficients. */
bool check_qp_scaled(qp_solver_t solver)
{
  zMat q, a;
  zVec c, b, ans, x;
  const int n = 8, m = 20, na = 4;
  const double tol = 1.0e-9;
  double s;
  int i, num_trial = 1000;
  bool result = true;

  q = zMatAllocSqr( n );
  a = zMatAlloc( m, n );
  c = zVecAlloc( n );
  b = zVecAlloc( m );
  ans = zVecAlloc( n );
  x = zVecAlloc( n );
  if( !q || !a || !c || !b || !ans || !x ){
    result = false;
    goto TERMINATE;
  }
  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp_illcond( n, m, na, 0, 1.0e2, 10, 1, q, c, a, b, ans ) ){
      result = false;
      break;
    }
    for( i=0; i<m; i++ ){
      s = pow( 10, zRandF( -6, 6 ) );
      zRawVecMulDRC( zMatRowBufNC(a,i), s, n );
      zVecElemNC(b,i) *= s;
    }
    if( !solver( q, c, a, b, x, NULL ) || !check_answer_rel( x, ans, tol ) ) result = false;
  }
 TERMINATE:
  zMatFreeAtOnce( 2, q, a );
  zVecFreeAtOnce( 4, c, b, ans, x );
  return result;
}

/* all constraints cross at the origin, where the solution is either the origin or another point on
 * some of the constraints. */
bool check_qp_cone(qp_solver_t solver)
{
  zMat q, a, r;
  zVec c, b, ans, x;
  const int n = 4, m = 8;
  const double tol = 1.0e-9;
  double d;
  int i, j, num_trial = 5000;
  bool result = true;

  q = zMatAllocSqr( n );
  r = zMatAllocSqr( n );
  a = zMatAlloc( m, n );
  c = zVecAlloc( n );
  b = zVecAlloc( m ); /* zero vector */
  ans = zVecAlloc( n );
  x = zVecAlloc( n );
  if( !q || !r || !a || !c || !b || !ans || !x ){
    result = false;
    goto TERMINATE;
  }
  for( ; num_trial>0; num_trial-- ){
    zMatRandUniform( r, -3, 3 );
    zMulMatTMat( r, r, q );
    for( i=0; i<n; i++ ){
      zMatElemNC(q,i,i) += 1.0; /* to guarantee positive-definiteness */
      zVecSetElemNC( ans, i, num_trial % 2 == 0 ? 0 : zRandI(-2,2) );
    }
    zMulMatVec( q, ans, c );
    zVecRevDRC( c );
    for( i=0; i<m; i++ ){
      for( j=0; j<n; j++ ) zMatSetElemNC( a, i, j, zRandI(-2,2) );
      d = zRawVecInnerProd( zMatRowBufNC(a,i), zVecBufNC(ans), n ); /* exact, since all values are integers */
      if( d < 0 ) zRawVecRevDRC( zMatRowBufNC(a,i), n );
      if( d == 0 ) /* active constraint with a positive Lagrange multiplier */
        zRawVecCatDRC( zVecBufNC(c), zRandF( 1, 5 ), zMatRowBufNC(a,i), n );
    }
    if( !solver( q, c, a, b, x, NULL ) || zVecDist( x, ans ) > tol ){
      eprintf( ">> failure case detected <<\n" );
      result = false;
    }
  }
 TERMINATE:
  zMatFreeAtOnce( 3, q, r, a );
  zVecFreeAtOnce( 4, c, b, ans, x );
  return result;
}

/* pairs of nearly parallel constraints with opposite directions, one of each pair is active with a
 * positive Lagrange multiplier. diff is the magnitude of difference between the paired constraints. */
bool check_qp_parallel(qp_solver_t solver, double diff)
{
  zMat q, a;
  zVec c, b, ans, x;
  const int n = 8, m = 20, np = 4;
  const double tol = 1.0e-4;
  int i, j, num_trial = 500;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp( n, m, -10, 10, &q, &c, &a, &b, &ans ) ) return false;
    x = zVecAlloc( n );
    for( i=0; i<np; i++ )
      for( j=0; j<n; j++ )
        zMatSetElemNC( a, np+i, j, -zMatElemNC(a,i,j) + zRandF( -10*diff, 10*diff ) );
    zMulMatVec( a, ans, b );
    for( i=2*np; i<m; i++ ) zVecElemNC(b,i) -= zRandF( 1.0, 10.0 );
    zMulMatVec( q, ans, c );
    zVecRevDRC( c );
    for( i=0; i<np; i++ )
      zRawVecCatDRC( zVecBufNC(c), zRandF( 1, 5 ), zMatRowBufNC(a,i), n );
    if( !solver( q, c, a, b, x, NULL ) || !check_answer_rel( x, ans, tol ) ) result = false;
    zMatFreeAtOnce( 2, q, a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  return result;
}

void assert_qp_asm(void)
{
  bool result1, result2;

  zAssert( zQPSolveASM (regular case), check_qp_regular( zQPSolveASM ) );
  check_qp_illcond( zQPSolveASM, &result1, &result2 );
  zAssert( zQPSolveASM (ill-conditioned case), result1 );
  zAssert( zQPSolveASM (linearly dependent active constraints), result2 );
  check_qp_unconstrained( zQPSolveASM, &result1, &result2 );
  zAssert( zQPSolveASM (unconstrained case), result1 );
  zAssert( zQPSolveASM (inconsistent null constraints), result2 );
  zAssert( zQPSolveASM (non-feasible case), check_qp_infeasible( zQPSolveASM ) );
  zAssert( zQPSolveASM (equality constraints), check_qp_equality( zQPSolveASM ) );
  zAssert( zQPSolveASM (nearly parallel constraints), check_qp_parallel( zQPSolveASM, 1.0e-7 ) );
  zAssert( zQPSolveASM (variously scaled constraints), check_qp_scaled( zQPSolveASM ) );
  zAssert( zQPSolveASM (constraints crossing at the origin), check_qp_cone( zQPSolveASM ) );
}

/* the example in the appendix of Goldfarb and Idnani (1983). */
bool check_qp_goldfarb_idnani_example(qp_solver_t solver)
{
  double qarray[] = { 4, -2, -2, 4 };
  double carray[] = { 6, 0 };
  double aarray[] = { 1, 0, 0, 1, 1, 1 };
  double barray[] = { 0, 0, 2 };
  zMat q, a;
  zVec c, b, x;
  double cost;
  bool result;

  q = zMatCloneArray( qarray, 2, 2 );
  c = zVecCloneArray( carray, 2 );
  a = zMatCloneArray( aarray, 3, 2 );
  b = zVecCloneArray( barray, 3 );
  x = zVecAlloc( 2 );
  result = solver( q, c, a, b, x, &cost ) &&
    zIsTol( zVecElemNC(x,0) - 0.5, zTOL ) && zIsTol( zVecElemNC(x,1) - 1.5, zTOL ) && zIsTol( cost - 6.5, zTOL );
  zMatFreeAtOnce( 2, q, a );
  zVecFreeAtOnce( 3, c, b, x );
  return result;
}

void assert_qp_gi(void)
{
  bool result1, result2;

  zAssert( zQPSolveGI (example of the original paper), check_qp_goldfarb_idnani_example( zQPSolveGI ) );
  zAssert( zQPSolveGI (regular case), check_qp_regular( zQPSolveGI ) );
  check_qp_illcond( zQPSolveGI, &result1, &result2 );
  zAssert( zQPSolveGI (ill-conditioned case), result1 );
  zAssert( zQPSolveGI (linearly dependent active constraints), result2 );
  check_qp_unconstrained( zQPSolveGI, &result1, &result2 );
  zAssert( zQPSolveGI (unconstrained case), result1 );
  zAssert( zQPSolveGI (inconsistent null constraints), result2 );
  zAssert( zQPSolveGI (non-feasible case), check_qp_infeasible( zQPSolveGI ) );
  zAssert( zQPSolveGI (equality constraints), check_qp_equality( zQPSolveGI ) );
  zAssert( zQPSolveGI (nearly parallel constraints), check_qp_parallel( zQPSolveGI, 1.0e-9 ) );
  zAssert( zQPSolveGI (variously scaled constraints), check_qp_scaled( zQPSolveGI ) );
  zAssert( zQPSolveGI (constraints crossing at the origin), check_qp_cone( zQPSolveGI ) );
}

/* zQPSolveASM and zQPSolveGI have to provide the same result for random problems, some of which are
 * not feasible. */
void assert_qp_asm_gi(void)
{
  zMat q, a, r;
  zVec c, b, x1, x2;
  const int n = 4, m = 8;
  const double tol = 1.0e-9;
  double cost1, cost2;
  int i, num_trial = 1000;
  bool ret1, ret2, result = true;

  q = zMatAllocSqr( n );
  r = zMatAllocSqr( n );
  a = zMatAlloc( m, n );
  c = zVecAlloc( n );
  b = zVecAlloc( m );
  x1 = zVecAlloc( n );
  x2 = zVecAlloc( n );
  if( !q || !r || !a || !c || !b || !x1 || !x2 ){
    result = false;
    goto TERMINATE;
  }
  zEchoOff();
  for( ; num_trial>0; num_trial-- ){
    zMatRandUniform( r, -3, 3 );
    zMulMatTMat( r, r, q );
    for( i=0; i<n; i++ ) zMatElemNC(q,i,i) += 1.0; /* to guarantee positive-definiteness */
    zVecRandUniform( c, -10, 10 );
    zMatRandUniform( a, -3, 3 );
    zVecRandUniform( b, -1, 1 );
    ret1 = zQPSolveASM( q, c, a, b, x1, &cost1 );
    ret2 = zQPSolveGI( q, c, a, b, x2, &cost2 );
    if( ret1 != ret2 ) result = false;
    if( ret1 && ret2 &&
        ( zVecDist( x1, x2 ) > tol * ( 1 + zVecNorm(x2) ) || fabs( cost1 - cost2 ) > tol * ( 1 + fabs(cost2) ) ) )
      result = false;
  }
  zEchoOn();
 TERMINATE:
  zMatFreeAtOnce( 3, q, r, a );
  zVecFreeAtOnce( 4, c, b, x1, x2 );
  zAssert( zQPSolveASM + zQPSolveGI (consistency), result );
}

void assert_qp_lemke(void)
{
  zMat q, a;
  zVec c, b, ans, x;
  double cost;
  const int n = 100, m = 50;
  const double tol = 1.0e-8;
  int num_trial = 10;
  bool result = true;

  for( ; num_trial>0; num_trial-- ){
    if( !generate_qp( n, m, 0, 10, &q, &c, &a, &b, &ans ) ) return;
    x = zVecAlloc( n );
    zQPSolveLemke( q, c, a, b, x, &cost );
    check_answer( x, ans, tol, &result );
    zMatFreeAtOnce( 2, q, a );
    zVecFreeAtOnce( 4, c, b, x, ans );
  }
  zAssert( zQPSolveLemke (regular case), result );
}

int main(void)
{
  zRandInit();
  assert_qp_asm();
  assert_qp_gi();
  assert_qp_asm_gi();
  assert_qp_lemke();
  return 0;
}

#include <zm/zm.h>

#define TOL_RES 1.0e-10
#define TOL     1.0e-8
#define N       100

void assert_lyapunov_equation(void)
{
  zMat a, b, x, tmp1, tmp2;
  const int size = 10, testnum = 100;
  const double tol = 1.0e-14; /* tolerance of the normwise backward error */
  int k;
  double err;
  bool result = true;

  a = zMatAllocSqr( size );
  b = zMatAllocSqr( size );
  x = zMatAllocSqr( size );
  tmp1 = zMatAllocSqr( size );
  tmp2 = zMatAllocSqr( size );
  for( k=0; k<testnum; k++ ){
    zMatRandUniform( a, -10, 10 );
    zMatRandUniform( b, -10, 10 );
    zLyapunovSolveKronecker( a, b, x );
    zMulMatMat( x, a, tmp1 );
    zMulMatTMat( a, x, tmp2 );
    zMatAddDRC( tmp1, tmp2 );
    zMatSubDRC( tmp1, b );
    /* normwise backward error of x a + a^T x = b */
    if( ( err = zMatInfNorm( tmp1 ) / ( 2 * zMatInfNorm( a ) * zMatInfNorm( x ) + zMatInfNorm( b ) ) ) > tol ){
      eprintf( "case #%d: backward error = %g\n", k, err );
      result = false;
    }
  }
  zMatFreeAtOnce( 5, a, b, x, tmp1, tmp2 );
  zAssert( zLyapunovSolveKronecker, result );
}

void assert_lyapunov_equation_capacity(void)
{
  zMat a, b, x, xc;
  const int size = 10, testnum = 100;
  int i, k;
  bool result = true;

  a = zMatAllocSqr( size );
  b = zMatAllocSqr( size );
  x = zMatAllocSqr( size );
  xc = zMatAlloc( size, size*2 );
  zMatSetColSize( xc, size ); /* the column capacity is larger than the column size */
  for( k=0; k<testnum; k++ ){
    zMatRandUniform( a, -10, 10 );
    zMatRandUniform( b, -10, 10 );
    zLyapunovSolveKronecker( a, b, x );
    zLyapunovSolveKronecker( a, b, xc );
    for( i=0; i<size; i++ )
      if( memcmp( zMatRowBufNC(x,i), zMatRowBufNC(xc,i), sizeof(double)*size ) != 0 ){
        eprintf( "case #%d: the solution differs at the %dth row\n", k, i );
        result = false;
        break;
      }
  }
  zMatFreeAtOnce( 4, a, b, x, xc );
  zAssert( zLyapunovSolveKronecker (more-capacity case), result );
}

/* normwise backward error of a solution x of x a + a^T x = b in the infinity norm. */
double lyapunov_backward_error(const zMat a, const zMat b, const zMat x)
{
  zMat tmp1, tmp2;
  double err;

  tmp1 = zMatAllocSqr( zMatRowSizeNC(a) );
  tmp2 = zMatAllocSqr( zMatRowSizeNC(a) );
  zMulMatMat( x, a, tmp1 );
  zMulMatTMat( a, x, tmp2 );
  zMatAddDRC( tmp1, tmp2 );
  zMatSubDRC( tmp1, b );
  err = zMatInfNorm( tmp1 ) / ( 2 * zMatInfNorm( a ) * zMatInfNorm( x ) + zMatInfNorm( b ) );
  zMatFreeAtOnce( 2, tmp1, tmp2 );
  return err;
}

void assert_lyapunov_equation_bs(void)
{
  zMat a, b, x, x0, xc;
  const double tol = 1.0e-14; /* tolerance of the normwise backward error */
  int i, k, n;
  double err;
  bool result = true, result_ref = true, result_cap = true, result_alias = true, result_nonunique = true, result_default = true;

  for( k=0; k<N; k++ ){
    n = zRandI( 1, 30 );
    a = zMatAllocSqr( n );
    b = zMatAllocSqr( n );
    x = zMatAllocSqr( n );
    x0 = zMatAllocSqr( n );
    xc = zMatAlloc( n, n*2 );
    zMatSetColSize( xc, n ); /* the column capacity is larger than the column size */
    zMatRandUniform( a, -10, 10 );
    zMatRandUniform( b, -10, 10 );
    if( !zLyapunovSolveBS( a, b, x ) || !( ( err = lyapunov_backward_error( a, b, x ) ) <= tol ) ){
      eprintf( "case #%d (n=%d): backward error = %g\n", k, n, err );
      result = false;
    }
    /* the same solution with zLyapunovSolveKronecker() */
    if( n <= 10 && ( !zLyapunovSolveKronecker( a, b, x0 ) || !zMatEqual( x0, x, 1.0e-8 * zMatNorm( x ) ) ) )
      result_ref = false;
    zLyapunovSolveBS( a, b, xc );
    for( i=0; i<n; i++ )
      if( memcmp( zMatRowBufNC(x,i), zMatRowBufNC(xc,i), sizeof(double)*n ) != 0 ) result_cap = false;
    zLyapunovSolve( a, b, x0 ); /* the default solver */
    if( !zMatEqual( x0, x, 0 ) ) result_default = false;
    zLyapunovSolveBS( a, b, b ); /* the solution overwrites the right-hand side */
    if( !zMatEqual( b, x, 0 ) ) result_alias = false;
    zMatFreeAtOnce( 5, a, b, x, x0, xc );
  }
  /* A with eigenvalues i and -i, of which the sum is zero */
  a = zMatAllocSqr( 2 );
  b = zMatAllocSqr( 2 );
  x = zMatAllocSqr( 2 );
  zMatSetElemNC( a, 0, 1, 1 );
  zMatSetElemNC( a, 1, 0, -1 );
  zMatIdent( b );
  if( zLyapunovSolveBS( a, b, x ) ) result_nonunique = false;
  zMatFreeAtOnce( 3, a, b, x );
  zAssert( zLyapunovSolveBS, result );
  zAssert( zLyapunovSolveBS (comparison with zLyapunovSolveKronecker), result_ref );
  zAssert( zLyapunovSolveBS (more-capacity case), result_cap );
  zAssert( zLyapunovSolveBS (solution on the right-hand side), result_alias );
  zAssert( zLyapunovSolveBS (non-unique solution), result_nonunique );
  zAssert( zLyapunovSolve (default solver), result_default );
}

typedef zMat (* riccati_solver_t)(const zMat, const zMat, const zMat, double, int, zMat);

riccati_solver_t solver[] = {
  zRiccatiSolveKleinman,
  zRiccatiSolveAP,
};
#define NUM_SOLVER ( sizeof(solver) / sizeof(riccati_solver_t) )

/* check if A - G P is stable. */
bool check_stable(const zMat a, const zMat g, const zMat p)
{
  zMat ak;
  zCVec eig;
  int i;
  bool result = true;

  ak = zMatAllocSqr( zMatRowSizeNC(a) );
  eig = zCVecAlloc( zMatRowSizeNC(a) );
  zMulMatMat( g, p, ak );
  zMatSub( a, ak, ak );
  if( !zMatEig( ak, eig, NULL, 0 ) ) result = false;
  for( i=0; i<zCVecSizeNC(eig); i++ )
    if( zCVecElemNC(eig,i)->re >= 0 ) result = false;
  zMatFree( ak );
  zCVecFree( eig );
  return result;
}

/* residual of Riccati equation relative to the magnitude of the terms ||Q||+2||P A||+||P G P||. */
double relative_residual(const zMat a, const zMat g, const zMat q, const zMat p)
{
  zMat pa, gp, pgp;
  double err, scale;

  pa = zMatAllocSqr( zMatRowSizeNC(a) );
  gp = zMatAllocSqr( zMatRowSizeNC(a) );
  pgp = zMatAllocSqr( zMatRowSizeNC(a) );
  err = zRiccatiResidual( a, g, q, p, NULL );
  zMulMatMat( p, a, pa );
  zMulMatMat( g, p, gp );
  zMulMatMat( p, gp, pgp );
  scale = zMatNorm( q ) + 2 * zMatNorm( pa ) + zMatNorm( pgp );
  zMatFreeAtOnce( 3, pa, gp, pgp );
  return err / scale;
}

/* scalar case: p = ( a + sqrt( a^2 + g q ) ) / g */
void assert_riccati_scalar(void)
{
  zMat a, g, q, p;
  double ans;
  int i, j;
  bool result[NUM_SOLVER];

  a = zMatAllocSqr( 1 );
  g = zMatAllocSqr( 1 );
  q = zMatAllocSqr( 1 );
  p = zMatAllocSqr( 1 );
  for( j=0; j<NUM_SOLVER; j++ ) result[j] = true;
  for( i=0; i<N; i++ ){
    zMatSetElemNC( a, 0, 0, zRandF(-10,10) );
    zMatSetElemNC( g, 0, 0, zRandF(0.1,10) );
    zMatSetElemNC( q, 0, 0, zRandF(0.1,10) );
    ans = ( zMatElemNC(a,0,0) + sqrt( zSqr(zMatElemNC(a,0,0)) + zMatElemNC(g,0,0)*zMatElemNC(q,0,0) ) ) / zMatElemNC(g,0,0);
    for( j=0; j<NUM_SOLVER; j++ )
      if( !solver[j]( a, g, q, TOL_RES, 0, p ) || !zIsTol( zMatElemNC(p,0,0) - ans, TOL * ( 1 + ans ) ) ) result[j] = false;
  }
  zMatFreeAtOnce( 4, a, g, q, p );
  zAssert( zRiccatiSolveKleinman (scalar cases), result[0] );
  zAssert( zRiccatiSolveAP (scalar cases), result[1] );
}

/* linear quadratic regulator of a second-order system:
 * A = [ 0 1; -2 -3 ], B = [ 0; 1 ], Q = I, R = 2 */
void assert_riccati_lqr(void)
{
  zMat a, g, q, p;
  int j;
  bool result[NUM_SOLVER], result_default, result_tol = true;
  const double ans[] = { 3*sqrt(2)-3, 3*sqrt(2)-4, 3*sqrt(2)-4, 3*sqrt(2)-4 };

  a = zMatAllocSqr( 2 );
  g = zMatAllocSqr( 2 );
  q = zMatAllocSqr( 2 );
  p = zMatAllocSqr( 2 );
  zMatSetElemNC( a, 0, 1, 1 );
  zMatSetElemNC( a, 1, 0, -2 );
  zMatSetElemNC( a, 1, 1, -3 );
  zMatSetElemNC( g, 1, 1, 0.5 );
  zMatIdent( q );
  for( j=0; j<NUM_SOLVER; j++ ){
    result[j] = solver[j]( a, g, q, TOL_RES, 0, p ) &&
      zIsTol( zMatElemNC(p,0,0) - ans[0], TOL ) && zIsTol( zMatElemNC(p,0,1) - ans[1], TOL ) &&
      zIsTol( zMatElemNC(p,1,0) - ans[2], TOL ) && zIsTol( zMatElemNC(p,1,1) - ans[3], TOL );
  }
  result_default = zRiccatiSolve( a, g, q, TOL_RES, 0, p ) && zIsTol( zMatElemNC(p,0,0) - ans[0], TOL );
  for( j=0; j<NUM_SOLVER; j++ ) /* the default tolerance */
    if( !solver[j]( a, g, q, 0, 0, p ) ||
        !zIsTol( zMatElemNC(p,0,0) - ans[0], TOL ) || !zIsTol( zMatElemNC(p,0,1) - ans[1], TOL ) ||
        !zIsTol( zMatElemNC(p,1,0) - ans[2], TOL ) || !zIsTol( zMatElemNC(p,1,1) - ans[3], TOL ) ) result_tol = false;
  zMatFreeAtOnce( 4, a, g, q, p );
  zAssert( zRiccatiSolve (default solver), result_default );
  zAssert( zRiccatiSolveKleinman + zRiccatiSolveAP (default tolerance), result_tol );
  zAssert( zRiccatiSolveKleinman (second-order system), result[0] );
  zAssert( zRiccatiSolveAP (second-order system), result[1] );
}

/* random systems with multiple inputs, G = B B^T and Q = C^T C. Nearly uncontrollable systems, the
 * solutions of which are too large to be accurate, are skipped, for which zRiccatiSolveAP() may fail. */
void assert_riccati_random(void)
{
  zMat a, b, c, g, q, p, p0;
  int i, j, n, m;
  bool result[NUM_SOLVER];

  for( j=0; j<NUM_SOLVER; j++ ) result[j] = true;
  for( i=0; i<N; i++ ){
    n = zRandI( 2, 6 );
    m = zRandI( 1, n );
    a = zMatAllocSqr( n );
    b = zMatAlloc( n, m );
    c = zMatAllocSqr( n );
    g = zMatAllocSqr( n );
    q = zMatAllocSqr( n );
    p = zMatAllocSqr( n );
    p0 = zMatAllocSqr( n );
    zMatRandUniform( a, -2, 2 );
    zMatRandUniform( b, -1, 1 );
    zMatRandUniform( c, -1, 1 );
    zMulMatMatT( b, b, g );
    zMulMatTMat( c, c, q );
    /* the solution by Arimoto-Potter's method as the reference */
    if( !zRiccatiSolveAP( a, g, q, TOL_RES, 0, p0 ) ){
      /* allowed if the system is so nearly uncontrollable that Kleinman's method cannot find a
       * moderate solution, either */
      if( zRiccatiSolveKleinman( a, g, q, TOL_RES, 0, p ) && zMatNorm(p) <= 1.0e4 ){
        eprintf( "Arimoto-Potter failed (n=%d, m=%d)\n", n, m );
        result[1] = false;
      }
      goto SKIP; /* no reference solution */
    }
    if( zMatNorm(p0) > 1.0e4 ) goto SKIP;
    if( relative_residual( a, g, q, p0 ) > TOL_RES || !check_stable( a, g, p0 ) ){
      eprintf( "Arimoto-Potter failed (n=%d, m=%d)\n", n, m );
      result[1] = false;
    }
    if( !zRiccatiSolveKleinman( a, g, q, TOL_RES, 0, p ) ||
        !zMatEqual( p, p0, TOL * ( 1 + zMatNorm(p0) ) ) || !check_stable( a, g, p ) ){
      eprintf( "Kleinman failed (n=%d, m=%d)\n", n, m );
      result[0] = false;
    }
   SKIP:
    zMatFreeAtOnce( 7, a, b, c, g, q, p, p0 );
  }
  zAssert( zRiccatiSolveKleinman (random systems), result[0] );
  zAssert( zRiccatiSolveAP (random systems), result[1] );
}

/* unstabilizable system: A = 1, G = 0, Q = 1 */
/* a stabilizable but uncontrollable system:
 * A = diag(1,-2), G = diag(g,0), Q = diag(q,q), and P = diag((1+sqrt(1+g q))/g,q/4) */
void assert_riccati_stabilizable(void)
{
  zMat a, g, q, p;
  double gs, qs, ans0, ans1;
  int i;
  bool result = true;

  a = zMatAllocSqr( 2 );
  g = zMatAllocSqr( 2 );
  q = zMatAllocSqr( 2 );
  p = zMatAllocSqr( 2 );
  zMatSetElemNC( a, 0, 0, 1 );
  zMatSetElemNC( a, 1, 1,-2 );
  for( i=0; i<N; i++ ){
    gs = pow( 10, zRandF(-8,8) );
    qs = pow( 10, zRandF(-8,8) );
    zMatSetElemNC( g, 0, 0, gs );
    zMatSetElemNC( q, 0, 0, qs );
    zMatSetElemNC( q, 1, 1, qs );
    ans0 = ( 1 + sqrt( 1 + gs*qs ) ) / gs;
    ans1 = qs / 4;
    if( !zRiccatiSolveAP( a, g, q, TOL_RES, 0, p ) ||
        !zIsTol( zMatElemNC(p,0,0) / ans0 - 1, TOL ) || !zIsTol( zMatElemNC(p,1,1) / ans1 - 1, TOL ) ||
        !zIsTol( zMatElemNC(p,0,1), TOL * zMax(ans0,ans1) ) || !zIsTol( zMatElemNC(p,1,0), TOL * zMax(ans0,ans1) ) ){
      eprintf( "failed (g=%g, q=%g)\n", gs, qs );
      result = false;
    }
  }
  zMatFreeAtOnce( 4, a, g, q, p );
  zAssert( zRiccatiSolveAP (stabilizable uncontrollable system of various scales), result );
}

/* systems without the stabilizing solution */
void assert_riccati_unstabilizable(void)
{
  zMat a, g, q, p;
  int j;
  const double damping = 1.0e-4;
  bool result = true, result_unstable = true, result_axis = true, result_damped = true;

  /* scalar system without input */
  a = zMatAllocSqr( 1 );
  g = zMatAllocSqr( 1 );
  q = zMatAllocSqr( 1 );
  p = zMatAllocSqr( 1 );
  zMatSetElemNC( a, 0, 0, 1 );
  zMatSetElemNC( q, 0, 0, 1 );
  for( j=0; j<NUM_SOLVER; j++ )
    if( solver[j]( a, g, q, TOL_RES, 0, p ) ) result = false;
  zMatFreeAtOnce( 4, a, g, q, p );
  /* an unstable mode without input: A = diag(1,2), G = diag(1,0), Q = I */
  a = zMatAllocSqr( 2 );
  g = zMatAllocSqr( 2 );
  q = zMatAllocSqr( 2 );
  p = zMatAllocSqr( 2 );
  zMatSetElemNC( a, 0, 0, 1 );
  zMatSetElemNC( a, 1, 1, 2 );
  zMatSetElemNC( g, 0, 0, 1 );
  zMatIdent( q );
  for( j=0; j<NUM_SOLVER; j++ )
    if( solver[j]( a, g, q, TOL_RES, 0, p ) ) result_unstable = false;
  zMatFreeAtOnce( 4, a, g, q, p );
  /* modes on the imaginary axis: A = diag(1,[0 1; -1 0]), and G = diag(1,0,0) and Q = diag(1,0,0)
   * (without input), G = diag(1,0,0) and Q = I (without input but observable), or G = I and
   * Q = diag(1,0,0) (unobservable) */
  a = zMatAllocSqr( 3 );
  g = zMatAllocSqr( 3 );
  q = zMatAllocSqr( 3 );
  p = zMatAllocSqr( 3 );
  zMatSetElemNC( a, 0, 0, 1 );
  zMatSetElemNC( a, 1, 2, 1 );
  zMatSetElemNC( a, 2, 1,-1 );
  zMatSetElemNC( q, 0, 0, 1 );
  zMatSetElemNC( g, 0, 0, 1 );
  for( j=0; j<NUM_SOLVER; j++ )
    if( solver[j]( a, g, q, TOL_RES, 0, p ) ) result_axis = false;
  zMatIdent( q );
  for( j=0; j<NUM_SOLVER; j++ )
    if( solver[j]( a, g, q, TOL_RES, 0, p ) ) result_axis = false;
  zMatZero( q );
  zMatSetElemNC( q, 0, 0, 1 );
  zMatIdent( g );
  for( j=0; j<NUM_SOLVER; j++ )
    if( solver[j]( a, g, q, TOL_RES, 0, p ) ) result_axis = false;
  /* a lightly damped stable mode, which is unobservable, has the stabilizing solution
   * P = diag(1+sqrt(2),0,0), where the error of the block for the mode is amplified by the inverse
   * of the damping */
  zMatSetElemNC( a, 1, 1, -damping );
  zMatSetElemNC( a, 2, 2, -damping );
  for( j=0; j<NUM_SOLVER; j++ )
    if( !solver[j]( a, g, q, TOL_RES, 0, p ) || !zIsTol( zMatElemNC(p,0,0) - ( 1 + sqrt(2) ), TOL ) ||
        !zIsTol( zMatElemNC(p,1,1), 100 * TOL_RES / damping ) || !zIsTol( zMatElemNC(p,2,2), 100 * TOL_RES / damping ) )
      result_damped = false;
  zMatFreeAtOnce( 4, a, g, q, p );
  zAssert( zRiccatiSolveKleinman + zRiccatiSolveAP (unstabilizable system), result );
  zAssert( zRiccatiSolveKleinman + zRiccatiSolveAP (unstable mode without input), result_unstable );
  zAssert( zRiccatiSolveKleinman + zRiccatiSolveAP (modes on the imaginary axis), result_axis );
  zAssert( zRiccatiSolveKleinman + zRiccatiSolveAP (lightly damped unobservable mode), result_damped );
}

/* two decoupled double integrators with multiple inputs, A = diag([0 1; 0 0],[0 1; 0 0]),
 * B = diag([0; 1],[0; 1]), Q = diag(1,q1,1,q2) and R = diag(r1,r2), the optimal gains of which are
 * K_k = [ 1/sqrt(r_k) sqrt(2 sqrt(r_k)+q_k)/sqrt(r_k) ]. The gains, the errors of which are amplified
 * by 1/sqrt(r_k) from those of P, have to be as accurate as possible even for small r_k. */
#define TOL_GAIN 1.0e-12
void assert_riccati_decoupled(void)
{
  zMat a, g, q, p;
  double qk[2], rk[2], ans[2], scale;
  int i, j, k;
  bool result[NUM_SOLVER];

  a = zMatAllocSqr( 4 );
  g = zMatAllocSqr( 4 );
  q = zMatAllocSqr( 4 );
  p = zMatAllocSqr( 4 );
  for( j=0; j<NUM_SOLVER; j++ ) result[j] = true;
  for( i=0; i<N; i++ ){
    for( k=0; k<2; k++ ){
      qk[k] = zRandF( 0.1, 10 );
      rk[k] = pow( 10, zRandF( -6, 0 ) );
      zMatSetElemNC( a, 2*k, 2*k+1, 1 );
      zMatSetElemNC( g, 2*k+1, 2*k+1, 1 / rk[k] );
      zMatSetElemNC( q, 2*k, 2*k, 1 );
      zMatSetElemNC( q, 2*k+1, 2*k+1, qk[k] );
    }
    for( j=0; j<NUM_SOLVER; j++ ){
      if( !solver[j]( a, g, q, 0, 0, p ) ){
        result[j] = false;
        continue;
      }
      for( k=0; k<2; k++ ){ /* K_k = P_(2k+1) / r_k */
        ans[0] = 1 / sqrt( rk[k] );
        ans[1] = sqrt( 2 * sqrt( rk[k] ) + qk[k] ) / sqrt( rk[k] );
        scale = zMax( ans[0], ans[1] );
        if( !zIsTol( zMatElemNC(p,2*k+1,2*k  ) / rk[k] - ans[0], TOL_GAIN * scale ) ||
            !zIsTol( zMatElemNC(p,2*k+1,2*k+1) / rk[k] - ans[1], TOL_GAIN * scale ) ||
            !zIsTol( zMatElemNC(p,2*k+1,2-2*k  ) / rk[k], TOL_GAIN * scale ) ||
            !zIsTol( zMatElemNC(p,2*k+1,3-2*k  ) / rk[k], TOL_GAIN * scale ) ){
          eprintf( "%s: r = %g, q = %g, gain error = %g\n", j == 0 ? "Kleinman" : "AP", rk[k], qk[k],
            zMax( fabs( zMatElemNC(p,2*k+1,2*k) / rk[k] - ans[0] ), fabs( zMatElemNC(p,2*k+1,2*k+1) / rk[k] - ans[1] ) ) / scale );
          result[j] = false;
        }
      }
    }
  }
  zMatFreeAtOnce( 4, a, g, q, p );
  zAssert( zRiccatiSolveKleinman (decoupled multiple-input system), result[0] );
  zAssert( zRiccatiSolveAP (decoupled multiple-input system), result[1] );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_lyapunov_equation();
  assert_lyapunov_equation_capacity();
  assert_lyapunov_equation_bs();
  assert_riccati_scalar();
  assert_riccati_lqr();
  assert_riccati_random();
  assert_riccati_decoupled();
  assert_riccati_stabilizable();
  assert_riccati_unstabilizable();
  return EXIT_SUCCESS;
}

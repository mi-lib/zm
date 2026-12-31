#include <zm/zm.h>
#include <float.h>

#define N 100

/* tolerance of the normwise relative residual in the unit of n eps (TOL_SIZE(n) eps for the eigenvalue
 * analysis and the real Schur decomposition) */
#define TOL_EIG 10.0
/* a factor of the tolerances for an n x n matrix, since the backward errors of the eigenvalue
 * analysis and the real Schur decomposition hardly depend on n, which are about 20 and 40 times
 * DBL_EPSILON for random matrices of n=3,...,30. */
#define TOL_SIZE(n) zMax( n, 10 )

bool check_mat_hessenberg(zMat h)
{
  int i, j;

  for( i=2; i<zMatRowSizeNC(h); i++ )
    for( j=0; j<i-1; j++ )
      if( zMatElemNC(h,i,j) != 0 ) return false;
  return true;
}

/* check if p h p^T = m and p^T p = I with relative errors. */
bool check_mat_hessenberg_decomp(zMat m, zMat h, zMat p)
{
  zMat tmp, mc;
  int n;
  double norm;
  bool result = true;

  n = zMatRowSizeNC(m);
  tmp = zMatAllocSqr( n );
  mc = zMatAllocSqr( n );
  if( !check_mat_hessenberg( h ) ){
    eprintf( "not a Hessenberg matrix.\n" );
    result = false;
  }
  zMulMatMatT( h, p, tmp );
  zMulMatMat( p, tmp, mc );
  zMatSubDRC( mc, m );
  norm = zMatNorm( m );
  if( zMatNorm( mc ) > TOL_EIG * n * DBL_EPSILON * norm ){
    eprintf( "relative error = %g\n", zMatNorm(mc) / norm );
    result = false;
  }
  zMulMatTMat( p, p, tmp );
  zMatSubDRC( tmp, zMatIdentNC( mc ) );
  if( zMatNorm( tmp ) > TOL_EIG * n * DBL_EPSILON ){
    eprintf( "orthogonality error = %g\n", zMatNorm(tmp) );
    result = false;
  }
  zMatFreeAtOnce( 2, tmp, mc );
  return result;
}

void assert_mat_hessenberg(void)
{
  zMat m, h, p;
  const int size = 20;
  double scale[] = { 1.0, 1.0e-10, 1.0e-13, 1.0e-100, 1.0e10, 1.0e100 };
  bool result = true, result_scale = true;
  int i, k;

  m = zMatAllocSqr( size );
  h = zMatAllocSqr( size );
  p = zMatAllocSqr( size );
  for( i=0; i<N; i++ ){
    zMatRandUniform( m, -10, 10 );
    zMatToHessenberg( m, h, p );
    if( !check_mat_hessenberg_decomp( m, h, p ) ) result = false;
    for( k=0; k<sizeof(scale)/sizeof(double); k++ ){ /* scaled matrices */
      zMatMulDRC( m, scale[k] );
      if( !zMatToHessenberg( m, h, p ) || !check_mat_hessenberg_decomp( m, h, p ) ){
        eprintf( "failed for a matrix scaled by %g\n", scale[k] );
        result_scale = false;
      }
      zMatRandUniform( m, -10, 10 );
    }
  }
  zMatFreeAtOnce( 3, m, h, p );
  zAssert( zMatToHessenberg, result );
  zAssert( zMatToHessenberg (scaled matrix), result_scale );
}

/* check the normwise relative residuals of eigenpairs and the normalization of eigenvectors. */
bool check_mat_eig(zMat m, zCVec eigval, zCMat eigbase, double tol)
{
  int i, n;
  zCMat cm;
  zCVec eigvec, r;
  zComplex z;
  double norm;
  bool result = true;

  n = zMatRowSizeNC(m);
  cm = zCMatAllocSqr( n );
  eigvec = zCVecAlloc( n );
  r = zCVecAlloc( n );
  zMatToCMat( m, cm );
  norm = zMatNorm( m );
  for( i=0; i<n; i++ ){
    zCMatGetCol( eigbase, i, eigvec );
    if( !zIsTol( zCVecNorm(eigvec) - 1, TOL_EIG * TOL_SIZE(n) * DBL_EPSILON ) ){
      eprintf( "eigenvector #%d not normalized: norm = %g\n", i, zCVecNorm(eigvec) );
      result = false;
    }
    zCMulMatVec( cm, eigvec, r );
    zComplexRev( zCVecElemNC(eigval,i), &z );
    zCVecCatDRC( r, &z, eigvec );
    if( !( zCVecNorm( r ) <= tol * TOL_SIZE(n) * DBL_EPSILON * norm ) ){ /* negated to reject NaN */
      eprintf( "eigenpair #%d: relative residual = %g\n", i, zCVecNorm(r) / norm );
      result = false;
    }
  }
  zCMatFree( cm );
  zCVecFree( eigvec );
  zCVecFree( r );
  return result;
}

bool assert_mat_eig_one(double a[], int n)
{
  zCVec eigval;
  zMat ma;
  zCMat eigbase;
  bool result;

  ma = zMatCloneArray( a, n, n );
  eigval = zCVecAlloc( n );
  eigbase = zCMatAllocSqr( n );
  result = zMatEig( ma, eigval, eigbase, 0 ) && check_mat_eig( ma, eigval, eigbase, TOL_EIG );
  zMatFree( ma );
  zCMatFree( eigbase );
  zCVecFree( eigval );
  return result;
}

bool assert_mat_eig_testcase1(void)
{
  int n = 3;
  double a[] = {
    0.0,-6.0, -1.0,
    6.0, 2.0,-16.0,
   -5.0,20.0,-10.0,
  };
  /* eigv = -3.0710, -2.4645+17.6008i, -2.4645-17.6008i
     eigm =
       -0.8326  0.2003-0.1394i   0.2003+0.1394i
       -0.3553 -0.2110-0.6447i  -0.2110+0.6447i
       -0.4248 -0.6930          -0.6930
   */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase2(void)
{
  int n = 3;
  double a[] = {
    6.0, 12.0, 19.0,
   -9.0,-20.0,-33.0,
    4.0,  9.0, 15.0,
  };
  /* eigv = -1, 1, 1
     eigm =
       -0.4741   -0.4082   -0.4082
        0.8127    0.8165    0.8165
       -0.3386   -0.4082   -0.4082
   */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase3(void)
{
  int n = 3;
  double a[] = {
    3.0, 0.0, 0.0,
    0.0, 2.0,-5.0,
    0.0, 1.0,-2.0,
  };
  /* eigv = 3, i, -i */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase4(void)
{
  int n = 3;
  double a[] = {
    0, 1, 1,
   -4, 4, 2,
    4,-3,-1,
  };
  /* eigv = 0, 1, 2 */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase5(void)
{
  int n = 3;
  double a[] = {
    1, 0,-1,
   -2, 1, 3,
    2, 1, 2,
  };
  /* eigv = 3, w, w^2 */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase6(void)
{
  int n = 3;
  double a[] = {
    1, 4,-4,
   -1,-3, 2,
    0, 2,-1,
  };
  /* eigv =-3,-1, 1
     eigm =
       -0.8165   0.8165   0.8944
        0.4082  -0.4082   0
       -0.4082  -0.4082   0.4472
   */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase7(void)
{
  int n = 3;
  double a[] = {
    2, 1, 0,
    0, 1,-1,
    0, 2, 4,
  };
  /* eigv = 2, 2, 3,
     eigm =
        1  1 -0.4082
        0  0 -0.4082
        0  0  0.8165
   */
  return assert_mat_eig_one( a, n );
}

bool assert_mat_eig_testcase8(void)
{
  int n = 4;
  double a[] = {
    2, 1, 5, 1,
    1, 3, 7, 0,
    0, 0, 2, 1,
    2, 4, 1, 4,
  };
  /* eigv = 7.03608, 1.38087, 1.29152-2.62195i, 1.29152+2.62195i */
  return assert_mat_eig_one( a, n );
}

#define ASSERT_MAT_EIG_TESTCASE(n) do{\
  if( !assert_mat_eig_testcase##n() ){\
    eprintf( "failure in testcase "#n "\n" );\
    result = false;\
  }\
} while(0)

void assert_mat_eig(void)
{
  bool result = true;

  ASSERT_MAT_EIG_TESTCASE( 1 );
  ASSERT_MAT_EIG_TESTCASE( 2 );
  ASSERT_MAT_EIG_TESTCASE( 3 );
  ASSERT_MAT_EIG_TESTCASE( 4 );
  ASSERT_MAT_EIG_TESTCASE( 5 );
  ASSERT_MAT_EIG_TESTCASE( 6 );
  ASSERT_MAT_EIG_TESTCASE( 7 );
  ASSERT_MAT_EIG_TESTCASE( 8 );
  zAssert( zMatEig, result );
}

/* check if eigenvalues coincide with expected ones, regardless of the order. Each eigenvalue is
 * matched with the nearest one among the expected eigenvalues that are not matched yet. */
bool check_mat_eig_val(zCVec eigval, zCVec expected, double tol)
{
  int i, j, jmin, n;
  bool *used, result = true;
  double d, dmin;
  zComplex diff;

  n = zCVecSizeNC(eigval);
  used = zAlloc( bool, n );
  for( i=0; i<n; i++ ){
    for( dmin=HUGE_VAL, jmin=-1, j=0; j<n; j++ ){
      if( used[j] ) continue;
      zComplexSub( zCVecElemNC(eigval,i), zCVecElemNC(expected,j), &diff );
      if( ( d = zComplexAbs( &diff ) ) < dmin ){
        dmin = d;
        jmin = j;
      }
    }
    if( jmin < 0 ){ /* the eigenvalue is NaN */
      eprintf( "eigenvalue %g%+gi is invalid\n", zCVecElemNC(eigval,i)->re, zCVecElemNC(eigval,i)->im );
      result = false;
      continue;
    }
    used[jmin] = true;
    if( dmin > tol ){
      eprintf( "eigenvalue %g%+gi mismatches %g%+gi\n",
        zCVecElemNC(eigval,i)->re, zCVecElemNC(eigval,i)->im, zCVecElemNC(expected,jmin)->re, zCVecElemNC(expected,jmin)->im );
      result = false;
    }
  }
  zFree( used );
  return result;
}

/* eigenvectors are independent of the scale, and eigenvalues are proportional to it. */
bool assert_mat_eig_scale_one(double a[], int n, double s, zMat m, zCVec eigval, zCMat eigbase)
{
  int i;

  zMatCopyArray( a, n, n, m );
  zMatMulDRC( m, s );
  if( !zMatEig( m, eigval, eigbase, 0 ) ){
    eprintf( "failed for a matrix scaled by %g\n", s );
    return false;
  }
  zMatCopyArray( a, n, n, m );
  for( i=0; i<n; i++ ){
    zCVecElemNC(eigval,i)->re /= s;
    zCVecElemNC(eigval,i)->im /= s;
  }
  if( !check_mat_eig( m, eigval, eigbase, TOL_EIG ) ){
    eprintf( "inaccurate for a matrix scaled by %g\n", s );
    return false;
  }
  return true;
}

void assert_mat_eig_scale(void)
{
  double a[] = {
    1, 2, 3,
    4, 5, 6,
    7, 8,10,
  };
  const int n = 3;
  zMat m;
  zCVec eigval;
  zCMat eigbase;
  double s;
  bool result = true;

  m = zMatAllocSqr( n );
  eigval = zCVecAlloc( n );
  eigbase = zCMatAllocSqr( n );
  for( s=1.0e-300; s<1.0e300; s*=1.0e20 )
    if( !assert_mat_eig_scale_one( a, n, s, m, eigval, eigbase ) ) result = false;
  /* the maximum component 1e308 is greater than 2^1023, while the eigenvalues do not overflow. */
  if( !assert_mat_eig_scale_one( a, n, 1.0e307, m, eigval, eigbase ) ) result = false;
  zMatFree( m );
  zCVecFree( eigval );
  zCMatFree( eigbase );
  zAssert( zMatEig (scaled matrix), result );
}

/* matrices that are difficult for the double-shift QR method. */
bool assert_mat_eig_special_one(zMat m, zCVec expected, double tol)
{
  zCVec eigval;
  zCMat eigbase;
  bool result;

  eigval = zCVecAlloc( zMatRowSizeNC(m) );
  eigbase = zCMatAllocSqr( zMatRowSizeNC(m) );
  result = zMatEig( m, eigval, eigbase, 0 ) && check_mat_eig( m, eigval, eigbase, TOL_EIG );
  if( result && expected ) result = check_mat_eig_val( eigval, expected, tol );
  zCVecFree( eigval );
  zCMatFree( eigbase );
  zMatFree( m );
  zCVecFree( expected );
  return result;
}

void assert_mat_eig_special(void)
{
  zMat m;
  zCVec expected;
  const int n = 8;
  double coeff[] = { 1, -21, 175, -735, 1624, -1764, 720 }; /* (x-1)(x-2)...(x-6) */
  int i;
  bool result_cyclic, result_companion, result_jordan, result_trivial = true, result_day = true, result_hamiltonian;
  double eps;
  /* a Hamiltonian matrix of Riccati equation, the eigenvalues of which are +-1.98+-0.54i and
   * +-1.62+-1.80i, and for which the shifts become symmetric about the imaginary axis */
  double hamiltonian[] = {
    0.1494872473, -1.710528331, -0.8569793503, 0.7643698842, -1.74394947, -0.3966449852, 0.5592388646, -0.8368000436,
    1.313268163, -1.224331982, -0.4925650727, -0.4524467183, -0.3966449852, -0.5585827657, 0.6243467654, 0.1902877053,
    -0.290693889, -0.5346674674, 1.047462409, -0.853706924, 0.5592388646, 0.6243467654, -1.031379004, 0.03297091735,
    1.889164352, 1.998594901, 1.215830808, -1.388959448, -0.8368000436, 0.1902877053, 0.03297091735, -0.9444785714,
    -1.37456725, -0.6187067631, -0.4949822771, 0.299306868, -0.1494872473, -1.313268163, 0.290693889, -1.889164352,
    -0.6187067631, -1.560788205, 0.4299234433, 0.6112130368, 1.710528331, 1.224331982, 0.5346674674, -1.998594901,
    -0.4949822771, 0.4299234433, -0.9166679706, -0.5533515636, 0.8569793503, 0.4925650727, -1.047462409, -1.215830808,
    0.299306868, 0.6112130368, -0.5533515636, -1.666897789, -0.7643698842, 0.4524467183, 0.853706924, 1.388959448,
  };

  /* cyclic permutation matrix, for which the shifts stagnate without exceptional shifts */
  m = zMatAllocSqr( n );
  expected = zCVecAlloc( n );
  for( i=0; i<n; i++ ){
    zMatSetElemNC( m, (i+1)%n, i, 1 );
    zComplexCreatePolar( zCVecElemNC(expected,i), 1, 2*zPI*i/n );
  }
  result_cyclic = assert_mat_eig_special_one( m, expected, TOL_EIG * n * DBL_EPSILON );
  /* companion matrix */
  m = zMatAllocSqr( 6 );
  expected = zCVecAlloc( 6 );
  for( i=0; i<6; i++ ){
    zMatSetElemNC( m, 0, i, -coeff[i+1] );
    if( i > 0 ) zMatSetElemNC( m, i, i-1, 1 );
    zComplexCreate( zCVecElemNC(expected,i), i+1, 0 );
  }
  result_companion = assert_mat_eig_special_one( m, expected, 1.0e-9 );
  /* Jordan block, a defective matrix */
  m = zMatAllocSqr( 4 );
  for( i=0; i<4; i++ ){
    zMatSetElemNC( m, i, i, 2 );
    if( i > 0 ) zMatSetElemNC( m, i-1, i, 1 );
  }
  result_jordan = assert_mat_eig_special_one( m, NULL, 0 );
  /* zero and identity matrices */
  if( !assert_mat_eig_special_one( zMatAllocSqr( 5 ), NULL, 0 ) ) result_trivial = false;
  if( !assert_mat_eig_special_one( zMatIdentNC( zMatAllocSqr( 5 ) ), NULL, 0 ) ) result_trivial = false;
  /* matrices with eigenvalues symmetric about the imaginary axis:
   * [ 0 1 0 0; 1 0 e 0; 0 -e 0 1; 0 0 1 0 ] (J. Day, 1996) and a Hamiltonian matrix */
  for( eps=1.0e-1; eps>1.0e-12; eps*=1.0e-1 ){
    m = zMatAllocSqr( 4 );
    zMatSetElemNC( m, 0, 1, 1 );
    zMatSetElemNC( m, 1, 0, 1 );
    zMatSetElemNC( m, 1, 2, eps );
    zMatSetElemNC( m, 2, 1,-eps );
    zMatSetElemNC( m, 2, 3, 1 );
    zMatSetElemNC( m, 3, 2, 1 );
    if( !assert_mat_eig_special_one( m, NULL, 0 ) ){
      eprintf( "failed for e = %g\n", eps );
      result_day = false;
    }
  }
  result_hamiltonian = assert_mat_eig_special_one( zMatCloneArray( hamiltonian, 8, 8 ), NULL, 0 );
  zAssert( zMatEig (cyclic permutation matrix), result_cyclic );
  zAssert( zMatEig (companion matrix), result_companion );
  zAssert( zMatEig (Jordan block), result_jordan );
  zAssert( zMatEig (zero and identity matrices), result_trivial );
  zAssert( zMatEig (eigenvalues symmetric about the imaginary axis), result_day );
  zAssert( zMatEig (Hamiltonian matrix), result_hamiltonian );
}

void assert_mat_eig_random(void)
{
  zMat m, d, q, qinv;
  zCVec eigval, eigval_only;
  zCMat eigbase;
  int i, j, n;
  bool result = true, result_val = true, result_cluster = true;

  for( i=0; i<N; i++ ){
    n = zRandI( 1, 30 );
    m = zMatAllocSqr( n );
    eigval = zCVecAlloc( n );
    eigval_only = zCVecAlloc( n );
    eigbase = zCMatAllocSqr( n );
    zMatRandUniform( m, -10, 10 );
    if( !zMatEigDQR( m, eigval, eigbase, 0 ) || !check_mat_eig( m, eigval, eigbase, TOL_EIG ) )
      result = false;
    /* eigenvalues computed without eigenvectors */
    if( !zMatEigDQR( m, eigval_only, NULL, 0 ) ||
        !check_mat_eig_val( eigval_only, eigval, TOL_EIG * TOL_SIZE(n) * DBL_EPSILON * zMatNorm(m) ) )
      result_val = false;
    zMatFree( m );
    zCVecFree( eigval );
    zCVecFree( eigval_only );
    zCMatFree( eigbase );
  }
  for( i=0; i<N; i++ ){ /* clusters of multiple eigenvalues */
    n = zRandI( 2, 15 );
    m = zMatAllocSqr( n );
    d = zMatAllocSqr( n );
    q = zMatAllocSqr( n );
    qinv = zMatAllocSqr( n );
    eigval = zCVecAlloc( n );
    eigbase = zCMatAllocSqr( n );
    for( j=0; j<n; j++ ) zMatSetElemNC( d, j, j, zRandI(-2,2) );
    do{
      zMatRandUniform( q, -1, 1 );
    } while( !zMatInv( q, qinv ) );
    zMulMatMat( q, d, m );
    zMulMatMat( m, qinv, d );
    if( !zMatEigDQR( d, eigval, eigbase, 0 ) || !check_mat_eig( d, eigval, eigbase, 10*TOL_EIG ) )
      result_cluster = false;
    zMatFreeAtOnce( 4, m, d, q, qinv );
    zCVecFree( eigval );
    zCMatFree( eigbase );
  }
  zAssert( zMatEigDQR (random), result );
  zAssert( zMatEigDQR (eigenvalues only), result_val );
  zAssert( zMatEigDQR (multiple eigenvalues), result_cluster );
}

/* a scalar matrix perturbed by rounding-level errors, which had made the double-shift QR iteration
 * stagnate due to the cancellation in the first column of the shift polynomial. */
void assert_mat_eig_dqr_scalar(void)
{
  const double lambda[] = { -1.0, 2.5, -1.0e3, 1.0e-3 };
  zMat m;
  zCVec eigval;
  zCMat eigbase;
  int i, j, k, t, n;
  bool result = true;

  for( t=0; t<N; t++ )
    for( k=0; k<(int)(sizeof(lambda)/sizeof(double)); k++ ){
      n = zRandI( 2, 10 );
      m = zMatAllocSqr( n );
      eigval = zCVecAlloc( n );
      eigbase = zCMatAllocSqr( n );
      for( i=0; i<n; i++ )
        for( j=0; j<n; j++ )
          zMatSetElemNC( m, i, j, ( i == j ? lambda[k] : 0 ) + zRandF(-10,10) * DBL_EPSILON * fabs( lambda[k] ) );
      if( !zMatEigDQR( m, eigval, eigbase, 0 ) || !check_mat_eig( m, eigval, eigbase, 10*TOL_EIG ) ){
        eprintf( "failed for %d x %d matrix around %g I\n", n, n, lambda[k] );
        result = false;
      }
      zMatFree( m );
      zCVecFree( eigval );
      zCMatFree( eigbase );
    }
  zAssert( zMatEigDQR (perturbed scalar matrices), result );
}

/* check if m = u t u^T, u^T u = I, and t is quasi-upper triangular with 2x2 diagonal blocks only for
 * pairs of complex conjugate eigenvalues. */
bool check_mat_decomp_schur(const zMat m, const zMat t, const zMat u, double tol)
{
  zMat ut, utu;
  int i, j, n;
  double norm, a, b, c, d;
  bool result = true;

  n = zMatRowSizeNC(m);
  ut = zMatAllocSqr( n );
  utu = zMatAllocSqr( n );
  if( ( norm = zMatNorm( m ) ) == 0 ) norm = 1;
  zMulMatMat( u, t, ut );
  zMulMatMatT( ut, u, utu );
  zMatSubDRC( utu, m );
  if( !( zMatNorm( utu ) <= tol * TOL_SIZE(n) * DBL_EPSILON * norm ) ){ /* negated to reject NaN */
    eprintf( "relative residual = %g\n", zMatNorm(utu) / norm );
    result = false;
  }
  zMulMatTMat( u, u, utu );
  for( i=0; i<n; i++ ) zMatElemNC(utu,i,i) -= 1;
  if( !( zMatNorm( utu ) <= tol * TOL_SIZE(n) * DBL_EPSILON ) ){
    eprintf( "Schur vectors not orthonormal: |U^T U - I| = %g\n", zMatNorm(utu) );
    result = false;
  }
  for( i=0; i<n; i++ )
    for( j=0; j<i-1; j++ )
      if( zMatElemNC(t,i,j) != 0 ) result = false;
  for( i=0; i<n-1; i++ ){
    if( zMatElemNC(t,i+1,i) == 0 ) continue;
    if( i < n-2 && zMatElemNC(t,i+2,i+1) != 0 ){
      eprintf( "consecutive nonzero subdiagonal components at %d\n", i );
      result = false;
    }
    a = zMatElemNC(t,i,i);   b = zMatElemNC(t,i,i+1);
    c = zMatElemNC(t,i+1,i); d = zMatElemNC(t,i+1,i+1);
    if( !( zSqr( 0.5*(a-d) ) + b*c < 0 ) ){
      eprintf( "2x2 block at %d has real eigenvalues\n", i );
      result = false;
    }
  }
  zMatFreeAtOnce( 2, ut, utu );
  return result;
}

/* real Schur decomposition of random matrices of various scales, perturbed scalar matrices and
 * special matrices. */
void assert_mat_decomp_schur(void)
{
  const double scale[] = { 1.0e-8, 1.0, 1.0e8 };
  zMat m, t, u;
  int i, j, k, n;
  bool result = true, result_scalar = true, result_special = true;

  for( i=0; i<N; i++ )
    for( k=0; k<(int)(sizeof(scale)/sizeof(double)); k++ ){
      n = zRandI( 1, 30 );
      m = zMatAllocSqr( n );
      t = zMatAllocSqr( n );
      u = zMatAllocSqr( n );
      zMatRandUniform( m, -scale[k], scale[k] );
      if( !zMatDecompSchur( m, t, u, 0 ) || !check_mat_decomp_schur( m, t, u, TOL_EIG ) ){
        eprintf( "failed for a %d x %d matrix of scale %g\n", n, n, scale[k] );
        result = false;
      }
      zMatFreeAtOnce( 3, m, t, u );
    }
  for( i=0; i<N; i++ ){
    n = zRandI( 2, 10 );
    m = zMatAllocSqr( n );
    t = zMatAllocSqr( n );
    u = zMatAllocSqr( n );
    for( j=0; j<n; j++ )
      for( k=0; k<n; k++ )
        zMatSetElemNC( m, j, k, ( j == k ? 2.5 : 0 ) + zRandF(-10,10) * DBL_EPSILON );
    if( !zMatDecompSchur( m, t, u, 0 ) || !check_mat_decomp_schur( m, t, u, 10*TOL_EIG ) )
      result_scalar = false;
    zMatFreeAtOnce( 3, m, t, u );
  }
  /* zero matrix, a rotation matrix with a pair of purely imaginary eigenvalues, and size mismatch */
  m = zMatAllocSqr( 3 );
  t = zMatAllocSqr( 3 );
  u = zMatAllocSqr( 3 );
  if( !zMatDecompSchur( m, t, u, 0 ) || !zMatIsTol( t, 0 ) || !check_mat_decomp_schur( m, t, u, TOL_EIG ) )
    result_special = false;
  zMatSetElemNC( m, 0, 1, -1 );
  zMatSetElemNC( m, 1, 0, 1 );
  zMatSetElemNC( m, 2, 2, 1 );
  if( !zMatDecompSchur( m, t, u, 0 ) || !check_mat_decomp_schur( m, t, u, TOL_EIG ) )
    result_special = false;
  zMatFree( u );
  u = zMatAllocSqr( 2 );
  if( zMatDecompSchur( m, t, u, 0 ) ) result_special = false;
  zMatFreeAtOnce( 3, m, t, u );
  zAssert( zMatDecompSchur (random), result );
  zAssert( zMatDecompSchur (perturbed scalar matrices), result_scalar );
  zAssert( zMatDecompSchur (special cases), result_special );
}

/* check if m eigbase = eigbase diag{eigval} and eigbase^T eigbase = I with relative errors. */
bool check_mat_sym_eig_rel(zMat m, zVec eigval, zMat eigbase, double tol)
{
  int i, n;
  zMat vtv;
  zVec v, e;
  double norm;
  bool result = true;

  n = zMatRowSizeNC(m);
  vtv = zMatAllocSqr( n );
  v = zVecAlloc( n );
  e = zVecAlloc( n );
  norm = zMatNorm( m );
  for( i=0; i<n; i++ ){
    zMatGetCol( eigbase, i, v );
    zMulMatVec( m, v, e );
    zVecCatDRC( e, -zVecElem(eigval,i), v );
    if( !( zVecNorm( e ) <= tol * n * DBL_EPSILON * norm ) ){ /* negated to reject NaN */
      eprintf( "eigenpair #%d: relative residual = %g\n", i, zVecNorm(e) / norm );
      result = false;
    }
  }
  zMulMatTMat( eigbase, eigbase, vtv );
  for( i=0; i<n; i++ ) zMatElemNC(vtv,i,i) -= 1;
  if( !( zMatNorm( vtv ) <= tol * n * DBL_EPSILON ) ){
    eprintf( "eigenvectors not orthonormal: |V^T V - I| = %g\n", zMatNorm(vtv) );
    result = false;
  }
  zMatFree( vtv );
  zVecFree( v );
  zVecFree( e );
  return result;
}

void assert_mat_sym_eig(void)
{
#define R 1.41421356237
  double array[] = {
    1, R, R, 2,
    R,-R,-1, R,
    R,-1, R, R,
    2, R, R,-3,
  };
  zMat m, eigbase;
  zVec eigval;
  const int n = 4;
  bool result;

  m = zMatCloneArray( array, n, n );
  eigbase = zMatAllocSqr( n );
  eigval = zVecAlloc( n );
  result = zMatSymEigJacobi( m, eigval, eigbase ) && check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG );
  zMatFree( m );
  zMatFree( eigbase );
  zVecFree( eigval );
  zAssert( zMatSymEigJacobi, result );
}

void assert_mat_sym_eig_random(void)
{
  int n, i, j;
  zMat m, eigbase;
  zVec eigval;
  clock_t c1, c2;
  bool result_bisec, result_jacobi;

  n = N;
  m = zMatAllocSqr( n );
  eigbase = zMatAllocSqr( n );
  eigval = zVecAlloc( n );
  for( i=0; i<n; i++ )
    for( j=i; j<n; j++ ){
      zMatSetElem( m, i, j, zRandF(-10,10) );
      zMatSetElem( m, j, i, zMatElem(m,i,j) );
    }

  c1 = clock();
  zMatSymEigBisec( m, eigval, eigbase );
  c2 = clock();
  eprintf( "computation time(clk) = %d\n", (int)( c2 - c1 ) );
  result_bisec = check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG );

  c1 = clock();
  result_jacobi = zMatSymEigJacobi( m, eigval, eigbase );
  c2 = clock();
  eprintf( "computation time(clk) = %d\n", (int)( c2 - c1 ) );
  if( result_jacobi ) result_jacobi = check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG );

  zMatFree( m );
  zMatFree( eigbase );
  zVecFree( eigval );

  zAssert( zMatSymEigBisec (random), result_bisec );
  zAssert( zMatSymEigJacobi (random), result_jacobi );
}

/* eigenvectors are independent of the scale, and eigenvalues are proportional to it. */
bool assert_mat_sym_eig_jacobi_scale_one(double a[], int n, double s, zMat m, zVec eigval, zMat eigbase)
{
  zMatCopyArray( a, n, n, m );
  zMatMulDRC( m, s );
  if( !zMatSymEigJacobi( m, eigval, eigbase ) ){
    eprintf( "failed for a matrix scaled by %g\n", s );
    return false;
  }
  zMatCopyArray( a, n, n, m );
  zVecDivDRC( eigval, s );
  if( !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ){
    eprintf( "inaccurate for a matrix scaled by %g\n", s );
    return false;
  }
  return true;
}

void assert_mat_sym_eig_jacobi_scale(void)
{
  double a[] = {
    4, 1,-2, 2,
    1, 2, 0, 1,
   -2, 0, 3,-2,
    2, 1,-2,-1,
  };
  const int n = 4;
  zMat m, eigbase;
  zVec eigval;
  double s;
  bool result = true;

  m = zMatAllocSqr( n );
  eigbase = zMatAllocSqr( n );
  eigval = zVecAlloc( n );
  for( s=1.0e-300; s<1.0e300; s*=1.0e20 )
    if( !assert_mat_sym_eig_jacobi_scale_one( a, n, s, m, eigval, eigbase ) ) result = false;
  /* the maximum component 1e308 is greater than 2^1023, while the eigenvalues do not overflow. */
  if( !assert_mat_sym_eig_jacobi_scale_one( a, n, 2.5e307, m, eigval, eigbase ) ) result = false;
  zMatFree( m );
  zMatFree( eigbase );
  zVecFree( eigval );
  zAssert( zMatSymEigJacobi (scaled matrix), result );
}

/* expected is sorted and freed in this function. */
bool assert_mat_sym_eig_jacobi_special_one(zMat m, zVec expected)
{
  zMat eigbase;
  zVec eigval;
  int i;
  bool result;

  eigbase = zMatAllocSqr( zMatRowSizeNC(m) );
  eigval = zVecAlloc( zMatRowSizeNC(m) );
  result = zMatSymEigJacobi( m, eigval, eigbase ) && check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG );
  if( result && expected ){
    zDataSort( zVecBuf(eigval), zVecSizeNC(eigval) );
    zDataSort( zVecBuf(expected), zVecSizeNC(expected) );
    for( i=0; i<zVecSizeNC(eigval); i++ )
      if( !( fabs( zVecElemNC(eigval,i) - zVecElemNC(expected,i) ) <=
             TOL_EIG * zVecSizeNC(eigval) * DBL_EPSILON * zMax( zMatNorm(m), 1 ) ) ){
        eprintf( "eigenvalue #%d: %.17g / %.17g\n", i, zVecElemNC(eigval,i), zVecElemNC(expected,i) );
        result = false;
      }
  }
  zMatFree( m );
  zMatFree( eigbase );
  zVecFree( eigval );
  zVecFree( expected );
  return result;
}

void assert_mat_sym_eig_jacobi_special(void)
{
  zMat m;
  zVec e;
  int n, i, j;
  bool result = true;

  for( n=1; n<=20; n++ ){
    /* zero matrix */
    if( !assert_mat_sym_eig_jacobi_special_one( zMatAllocSqr( n ), zVecAlloc( n ) ) ){
      eprintf( "failed for the zero matrix (n=%d)\n", n );
      result = false;
    }
    /* matrix of ones, the eigenvalues of which are n and zeros */
    m = zMatAllocSqr( n );
    e = zVecAlloc( n );
    for( i=0; i<n; i++ )
      for( j=0; j<n; j++ ) zMatSetElemNC( m, i, j, 1 );
    zVecSetElemNC( e, 0, n );
    if( !assert_mat_sym_eig_jacobi_special_one( m, e ) ){
      eprintf( "failed for the matrix of ones (n=%d)\n", n );
      result = false;
    }
    /* tridiagonal matrix of 2 and -1, the eigenvalues of which are 2 - 2 cos(k pi/(n+1)) */
    m = zMatAllocSqr( n );
    e = zVecAlloc( n );
    for( i=0; i<n; i++ ){
      zMatSetElemNC( m, i, i, 2 );
      if( i > 0 ) zMatSetElemNC( m, i, i-1, -1 );
      if( i < n-1 ) zMatSetElemNC( m, i, i+1, -1 );
      zVecSetElemNC( e, i, 2 - 2*cos( (i+1)*zPI/(n+1) ) );
    }
    if( !assert_mat_sym_eig_jacobi_special_one( m, e ) ){
      eprintf( "failed for the tridiagonal matrix (n=%d)\n", n );
      result = false;
    }
    /* identity matrix with off-diagonal components much smaller than zTOL */
    m = zMatAllocSqr( n );
    e = zVecAlloc( n );
    for( i=0; i<n; i++ )
      for( j=0; j<n; j++ ) zMatSetElemNC( m, i, j, i == j ? 1 : 1.0e-20 );
    zVecSetAll( e, 1 - 1.0e-20 );
    zVecSetElemNC( e, 0, 1 + ( n - 1 ) * 1.0e-20 );
    if( !assert_mat_sym_eig_jacobi_special_one( m, e ) ){
      eprintf( "failed for the identity matrix with tiny perturbation (n=%d)\n", n );
      result = false;
    }
    /* components of very different magnitudes */
    m = zMatAllocSqr( n );
    for( i=0; i<n; i++ )
      for( j=0; j<n; j++ ) zMatSetElemNC( m, i, j, i == j ? ( i % 2 ? 1.0e100 : -1.0e-100 ) : 1.0e-75 );
    if( !assert_mat_sym_eig_jacobi_special_one( m, NULL ) ){
      eprintf( "failed for the matrix of very different components (n=%d)\n", n );
      result = false;
    }
  }
  zAssert( zMatSymEigJacobi (special matrix), result );
}

/* check if m = u diag{sv} v, u^T u = I and v v^T = I for the first rank columns of u and rows of v,
 * and the singular values are in descending order, with relative errors. */
bool check_mat_svd(zMat m, zMat u, zVec sv, zMat v, int rank, double tol)
{
  int r, c, i, j, l;
  double norm, d, e, f;
  bool result = true;

  r = zMatRowSizeNC(m);
  c = zMatColSizeNC(m);
  if( rank < 0 || rank > zMin( r, c ) || zMatRowSizeNC(v) != rank ){
    eprintf( "invalid rank %d or row size of v %d\n", rank, zMatRowSizeNC(v) );
    return false;
  }
  for( i=0; i<zVecSizeNC(sv); i++ )
    if( i < rank ? !( zVecElemNC(sv,i) > 0 ) || ( i > 0 && zVecElemNC(sv,i) > zVecElemNC(sv,i-1) ) :
                   zVecElemNC(sv,i) != 0 ){
      eprintf( "invalid singular value #%d = %g\n", i, zVecElemNC(sv,i) );
      result = false;
    }
  /* the residual is computed with the matrix scaled by the greatest singular value to avoid overflow */
  f = rank > 0 ? zVecElemNC(sv,0) : 1;
  for( norm=0, e=0, i=0; i<r; i++ )
    for( j=0; j<c; j++ ){
      norm += _zSqr( zMatElemNC(m,i,j) / f );
      for( d=zMatElemNC(m,i,j)/f, l=0; l<rank; l++ )
        d -= zMatElemNC(u,i,l) * ( zVecElemNC(sv,l) / f ) * zMatElemNC(v,l,j);
      e += d * d;
    }
  norm = sqrt( norm );
  if( !( sqrt( e ) <= tol * zMax( r, c ) * DBL_EPSILON * norm ) ){
    eprintf( "relative residual |m - u s v| / |m| = %g\n", sqrt( e ) / norm );
    result = false;
  }
  for( i=0; i<rank; i++ )
    for( j=0; j<rank; j++ ){
      for( d=( i == j ? -1 : 0 ), l=0; l<r; l++ )
        d += zMatElemNC(u,l,i) * zMatElemNC(u,l,j);
      if( !( fabs( d ) <= tol * zMax( r, c ) * DBL_EPSILON ) ){
        eprintf( "left singular vectors #%d and #%d not orthonormal: %g\n", i, j, d );
        result = false;
      }
      for( d=( i == j ? -1 : 0 ), l=0; l<c; l++ )
        d += zMatElemNC(v,i,l) * zMatElemNC(v,j,l);
      if( !( fabs( d ) <= tol * zMax( r, c ) * DBL_EPSILON ) ){
        eprintf( "right singular vectors #%d and #%d not orthonormal: %g\n", i, j, d );
        result = false;
      }
    }
  return result;
}

bool assert_mat_svd_one(double a[], int n, int m)
{
  zMat ma, u, v;
  zVec sv;
  int rank;
  bool result;

  ma = zMatCloneArray( a, n, m );
  u = zMatAllocSqr( n );
  v = zMatAlloc( n, m );
  sv = zVecAlloc( n );
  rank = zMatSVD( ma, u, sv, v );
  result = check_mat_svd( ma, u, sv, v, rank, TOL_EIG );
  zMatFreeAtOnce( 3, ma, u, v );
  zVecFree( sv );
  return result;
}

bool assert_mat_svd_testcase1(void)
{
  double a[] = {
    2, 3,-2,
   -3,14,-7,
   -5,19,-9,
  };
  int n = 3, m = 3;
  /* ans =
     | 0.11 -0.97  0.21 || 27.02 0    0    || -0.21  0.88 -0.43 |
     | 0.59  0.11 -0.80 ||  0    2.82 0    ||  0.96 -0.10  0.26 |
     | 0.80  0.22  0.56 ||  0    0    0.16 ||  0.19  0.46  0.87 |
   */
  return assert_mat_svd_one( a, n, m );
}

bool assert_mat_svd_testcase2(void)
{
  double a[] = {
    9, 4,
    6, 8,
    2, 7,
  };
  int n = 3, m = 2;
  /* ans =
     | -0.6105  0.7174  0.3355 || 14.9359 0      || -0.6925 -0.7214 |
     | -0.6646 -0.2336 -0.7098 ||  0      5.1883 ||  0.7214 -0.6925 |
     | -0.4308 -0.6563  0.6194 ||  0      0      |
   */
  return assert_mat_svd_one( a, n, m );
}

bool assert_mat_svd_testcase3(void)
{
  double a[] = {
    1, 2,
    3, 4,
    5, 6,
    7, 8,
  };
  int n = 4, m = 2;
  /* ans =
 | 0.1525  0.8226 -0.3945   -0.3800 ||
 | 0.3499  0.4214  0.2428    0.8007 || 14.2691 0      || 0.6414 -0.7672 |
 | 0.5474  0.0201  0.6979   -0.4614 ||  0      0.6268 || 0.7672  0.6414 |
 | 0.7448 -0.3812 -0.5462    0.0407 ||  0      0      |
   */
  return assert_mat_svd_one( a, n, m );
}

bool assert_mat_svd_testcase4(void)
{
  double a[] = {
    1, 2, 3, 4, 5,
    5, 6, 7, 8, 9,
    9,10,11,12,13,
  };
  int n = 3, m = 5;
  return assert_mat_svd_one( a, n, m );
}

void assert_mat_svd(void)
{
  bool result = true;

  if( !assert_mat_svd_testcase1() ) result = false;
  if( !assert_mat_svd_testcase2() ) result = false;
  if( !assert_mat_svd_testcase3() ) result = false;
  if( !assert_mat_svd_testcase4() ) result = false;
  zAssert( zMatSVD, result );
}

void assert_mat_svd_random(void)
{
  zMat a;
  bool result = true;
  int i;

  for( i=0; i<N; i++ ){
    a = zMatAlloc( zRandI(1,40), zRandI(1,40) );
    zMatRandUniform( a, -10, 10 );
    if( !assert_mat_svd_one( zMatBuf(a), zMatRowSize(a), zMatColSize(a) ) ) result = false;
    zMatFree( a );
  }
  zAssert( zMatSVD (random case), result );
}

void assert_mat_svd_scale(void)
{
  double a[] = {
    2, 3,-2,
   -3,14,-7,
   -5,19,-9,
  };
  const int n = 3;
  zMat m, u, v;
  zVec sv;
  double s;
  bool result = true;

  m = zMatAllocSqr( n );
  u = zMatAllocSqr( n );
  v = zMatAllocSqr( n );
  sv = zVecAlloc( n );
  /* the maximum component 1.9e308 at the last is greater than 2^1023, while the singular values do
   * not overflow. */
  for( s=1.0e-300; s<1.0e300; s = s < 1.0e280 ? s*1.0e20 : 1.0e307 ){
    zMatCopyArray( a, n, n, m );
    zMatMulDRC( m, s );
    zMatSetRowSize( v, n );
    if( zMatSVD( m, u, sv, v ) != n ||
        !check_mat_svd( m, u, sv, v, n, TOL_EIG ) ){
      eprintf( "failed for a matrix scaled by %g\n", s );
      result = false;
    }
    if( s == 1.0e307 ) break;
  }
  zMatFree( m );
  zMatFree( u );
  zMatFree( v );
  zVecFree( sv );
  zAssert( zMatSVD (scaled matrix), result );
}

/* a random orthogonal matrix as the eigenvectors of a random symmetric matrix */
void rand_orthogonal(zMat q)
{
  zMat s;
  zVec e;
  int i, j;

  s = zMatAllocSqr( zMatRowSizeNC(q) );
  e = zVecAlloc( zMatRowSizeNC(q) );
  for( i=0; i<zMatRowSizeNC(q); i++ )
    for( j=0; j<=i; j++ )
      zMatSetElemNC( s, i, j, ( zMatElemNC(s,j,i) = zRandF(-1,1) ) );
  zMatSymEigJacobi( s, e, q );
  zMatFree( s );
  zVecFree( e );
}

/* matrices of known ranks */
void assert_mat_svd_rank(void)
{
  zMat m, u, v, u0, v0;
  zVec sv;
  int k, r, c, q, i, j, l, rank;
  double sigma[40], d, scale;
  bool result = true;

  for( k=0; k<N; k++ ){
    r = zRandI( 1, 20 );
    c = zRandI( 1, 20 );
    q = zRandI( 0, zMin( r, c ) );
    scale = pow( 10, zRandF( -200, 200 ) );
    m = zMatAlloc( r, c );
    u = zMatAllocSqr( r );
    v = zMatAlloc( r, c );
    sv = zVecAlloc( r );
    u0 = zMatAllocSqr( r );
    v0 = zMatAllocSqr( c );
    rand_orthogonal( u0 );
    rand_orthogonal( v0 );
    /* singular values from scale to scale x 1e-8, which are distinguished from zero */
    for( i=0; i<q; i++ ) sigma[i] = scale * pow( 10, -8.0*i/q );
    for( i=0; i<r; i++ )
      for( j=0; j<c; j++ ){
        for( d=0, l=0; l<q; l++ ) d += zMatElemNC(u0,i,l) * sigma[l] * zMatElemNC(v0,j,l);
        zMatSetElemNC( m, i, j, d );
      }
    if( ( rank = zMatSVD( m, u, sv, v ) ) != q ){
      eprintf( "rank of a %dx%d matrix = %d (expected %d)\n", r, c, rank, q );
      result = false;
    } else
    if( !check_mat_svd( m, u, sv, v, rank, TOL_EIG ) ){
      result = false;
    } else
      for( i=0; i<q; i++ )
        if( !( fabs( zVecElemNC(sv,i) - sigma[i] ) <= TOL_EIG * zMax( r, c ) * DBL_EPSILON * sigma[0] ) ){
          eprintf( "singular value #%d = %.17g (expected %.17g)\n", i, zVecElemNC(sv,i), sigma[i] );
          result = false;
        }
    zMatFreeAtOnce( 5, m, u, v, u0, v0 );
    zVecFree( sv );
  }
  for( r=1; r<=10; r++ )
    for( c=1; c<=10; c++ ){
      m = zMatAlloc( r, c );
      u = zMatAllocSqr( r );
      v = zMatAlloc( r, c );
      sv = zVecAlloc( r );
      /* zero matrix */
      if( ( rank = zMatSVD( m, u, sv, v ) ) != 0 || !check_mat_svd( m, u, sv, v, rank, TOL_EIG ) ){
        eprintf( "failed for the %dx%d zero matrix\n", r, c );
        result = false;
      }
      /* matrix of ones */
      for( i=0; i<r; i++ )
        for( j=0; j<c; j++ ) zMatSetElemNC( m, i, j, 1 );
      zMatSetRowSize( v, r );
      if( ( rank = zMatSVD( m, u, sv, v ) ) != 1 || !check_mat_svd( m, u, sv, v, rank, TOL_EIG ) ||
          !( fabs( zVecElemNC(sv,0) - sqrt(r*c) ) <= TOL_EIG * zMax( r, c ) * DBL_EPSILON * sqrt(r*c) ) ){
        eprintf( "failed for the %dx%d matrix of ones\n", r, c );
        result = false;
      }
      /* identity matrix multiplied by a small value */
      zMatZero( m );
      for( i=0; i<zMin(r,c); i++ ) zMatSetElemNC( m, i, i, 1.0e-3 );
      zMatSetRowSize( v, r );
      if( ( rank = zMatSVD( m, u, sv, v ) ) != zMin(r,c) || !check_mat_svd( m, u, sv, v, rank, TOL_EIG ) ){
        eprintf( "failed for the %dx%d identity matrix multiplied by 1e-3\n", r, c );
        result = false;
      }
      zMatFreeAtOnce( 3, m, u, v );
      zVecFree( sv );
    }
  zAssert( zMatSVD (rank-deficient matrix), result );
}

void assert_mat_svd_invalid(void)
{
  zMat m, u, v;
  zVec sv;
  bool result = true;

  m = zMatAlloc( 3, 4 );
  u = zMatAllocSqr( 3 );
  v = zMatAlloc( 3, 4 );
  sv = zVecAlloc( 4 );
  if( zMatSVD( m, u, sv, v ) != -1 ) result = false; /* size mismatch of sv */
  zVecFree( sv );
  sv = zVecAlloc( 3 );
  zMatFree( u );
  u = zMatAllocSqr( 4 );
  if( zMatSVD( m, u, sv, v ) != -1 ) result = false; /* size mismatch of u */
  zMatFreeAtOnce( 3, m, u, v );
  zVecFree( sv );
  zAssert( zMatSVD (invalid size), result );
}

/* a matrix q diag(d) q^-1 with a random orthogonal (sym) or non-orthogonal (!sym) matrix q. */
void mat_known_eig(zMat m, zVec d, bool sym)
{
  zMat q, qinv, t;
  int i, j;

  q = zMatAllocSqr( zVecSizeNC(d) );
  qinv = zMatAllocSqr( zVecSizeNC(d) );
  t = zMatAllocSqr( zVecSizeNC(d) );
  if( sym ){
    rand_orthogonal( q );
    zMatTNC( q, qinv );
  } else{ /* |q - I|_inf <= 1/2, so that the condition number of q is not greater than 3, since the power
           * method cannot satisfy the convergence criterion for a highly non-normal matrix. */
    zMatRandUniform( q, -0.5/zVecSizeNC(d), 0.5/zVecSizeNC(d) );
    for( i=0; i<zVecSizeNC(d); i++ ) zMatElemNC(q,i,i) += 1;
    zMatInv( q, qinv );
  }
  for( i=0; i<zVecSizeNC(d); i++ )
    for( j=0; j<zVecSizeNC(d); j++ ) zMatSetElemNC( t, i, j, zMatElemNC(q,i,j) * zVecElemNC(d,j) );
  zMulMatMat( t, qinv, m );
  zMatFreeAtOnce( 3, q, qinv, t );
}

/* check an eigenvalue and a unit eigenvector computed by the (inverse) power method, where the residual
 * of the eigenvector is evaluated relative to res_scale (the eigenvalue for the power method, and the norm
 * of m for the inverse power method, since the convergence is judged for the inverse of m). */
bool check_mat_eig_power(zMat m, double eigval, zVec eigvec, double eigval_ref, double tol, double res_scale)
{
  zVec r;
  bool result = true;

  r = zVecAlloc( zVecSizeNC(eigvec) );
  zMulMatVec( m, eigvec, r );
  zVecCatDRC( r, -eigval, eigvec );
  if( !( fabs( eigval - eigval_ref ) <= tol * fabs( eigval_ref ) ) ){
    eprintf( "eigenvalue = %.17g (expected %.17g)\n", eigval, eigval_ref );
    result = false;
  }
  if( !( fabs( zVecNorm( eigvec ) - 1 ) <= 10 * DBL_EPSILON ) ){
    eprintf( "eigenvector not normalized (norm = %.17g)\n", zVecNorm( eigvec ) );
    result = false;
  }
  if( !( zVecNorm( r ) <= 10 * zTOL * res_scale ) ){
    eprintf( "residual of the eigenvector = %g (eigenvalue = %g)\n", zVecNorm( r ), eigval );
    result = false;
  }
  zVecFree( r );
  return result;
}

/* the dominant and least-dominant eigenvalues of matrices with known eigenvalues of various scales. */
void assert_mat_eig_power(void)
{
  const int size = 10;
  const double scale[] = { -1.0e-8, 1.0e-8, -1.0, 1.0, -1.0e8, 1.0e8 };
  const double ratio = 0.5; /* ratio of the second dominant eigenvalue to the dominant one */
  const double kappa[] = { 1.0e1, 1.0e4 }; /* ratio of the dominant eigenvalue to the least-dominant one */
  zMat m;
  zVec d, v;
  double s;
  int i, k, kk, t;
  bool result_max = true, result_min = true, result_special = true;

  m = zMatAllocSqr( size );
  d = zVecAlloc( size );
  v = zVecAlloc( size );
  for( t=0; t<N; t++ ){
    for( k=0; k<(int)(sizeof(scale)/sizeof(double)); k++ ){
      /* dominant eigenvalue */
      zVecSetElemNC( d, 0, scale[k] );
      for( i=1; i<size; i++ ) zVecSetElemNC( d, i, zRandF(-ratio,ratio) * scale[k] );
      mat_known_eig( m, d, t % 2 == 0 ); /* the error of a non-symmetric case is amplified by the condition number of the eigenvalue */
      s = zMatEigPower( m, v, 0 );
      if( !check_mat_eig_power( m, s, v, scale[k], t % 2 == 0 ? 1.0e-14 : 1.0e-10, fabs( s ) ) ) result_max = false;
      /* least-dominant eigenvalue of symmetric matrices */
      kk = t % 2;
      zVecSetElemNC( d, 0, scale[k] / kappa[kk] );
      for( i=1; i<size; i++ ) zVecSetElemNC( d, i, zRandF(2,kappa[kk]) * ( zRandI(0,1) ? 1 : -1 ) * fabs( scale[k] ) / kappa[kk] );
      mat_known_eig( m, d, true );
      s = zMatEigPowerInv( m, v, 0 );
      if( !check_mat_eig_power( m, s, v, scale[k] / kappa[kk], 100 * kappa[kk] * DBL_EPSILON, zMatNorm( m ) ) ) result_min = false;
    }
  }
  /* zero matrix: the eigenvalue is zero and any unit vector is an eigenvector. */
  zMatZero( m );
  if( zMatEigPower( m, v, 0 ) != 0 || !( fabs( zVecNorm( v ) - 1 ) <= 10 * DBL_EPSILON ) ) result_special = false;
  /* singular matrix for the inverse power method */
  if( zMatEigPowerInv( m, v, 0 ) != 0 || !zVecIsTol( v, 0 ) ) result_special = false;
  /* size mismatch */
  zVecSetSize( v, size-1 );
  if( zMatEigPower( m, v, 0 ) != 0 || zMatEigPowerInv( m, v, 0 ) != 0 ) result_special = false;
  zMatFree( m );
  zVecFreeAtOnce( 2, d, v );
  zAssert( zMatEigPower, result_max );
  zAssert( zMatEigPowerInv, result_min );
  zAssert( zMatEigPower + zMatEigPowerInv (zero matrix and size mismatch), result_special );
}

/* reproducibility of the (inverse) power method and independence of the random number sequence of the caller. */
void assert_mat_eig_power_reproducible(void)
{
  const int size = 10;
  zMat m, eigbase;
  zVec d, v1, v2, eigval;
  zRandMT mt;
  double s1, s2, r1, r2;
  int i;
  bool result_rep = true, result_seq;

  m = zMatAllocSqr( size );
  eigbase = zMatAllocSqr( size );
  d = zVecAlloc( size );
  v1 = zVecAlloc( size );
  v2 = zVecAlloc( size );
  eigval = zVecAlloc( size );
  for( i=0; i<size; i++ ) zVecSetElemNC( d, i, zRandF(-1,1) );
  mat_known_eig( m, d, true );
  /* the same results for the same matrix */
  s1 = zMatEigPower( m, v1, 0 );
  s2 = zMatEigPower( m, v2, 0 );
  if( s1 != s2 || !zVecMatch( v1, v2 ) ) result_rep = false;
  s1 = zMatEigPowerInv( m, v1, 0 );
  s2 = zMatEigPowerInv( m, v2, 0 );
  if( s1 != s2 || !zVecMatch( v1, v2 ) ) result_rep = false;
  /* the random number sequence of the caller is not affected */
  mt = *zRandMTDefault();
  r1 = zRandF( 0, 1 );
  *zRandMTDefault() = mt;
  zMatEigPower( m, v1, 0 );
  zMatEigPowerInv( m, v1, 0 );
  zMatSymEigBisec( m, eigval, eigbase );
  r2 = zRandF( 0, 1 );
  result_seq = r1 == r2;
  zMatFreeAtOnce( 2, m, eigbase );
  zVecFreeAtOnce( 4, d, v1, v2, eigval );
  zAssert( zMatEigPower + zMatEigPowerInv (reproducibility), result_rep );
  zAssert( zMatEigPower + zMatEigPowerInv + zMatSymEigBisec (random number sequence of the caller), result_seq );
}

/* singular values and condition numbers of matrices with known singular values of various scales. */
void assert_mat_singular_value(void)
{
  const int rowsize = 20, colsize = 10;
  const double scale[] = { 1.0e-8, 1.0, 1.0e8 };
  const double kappa[] = { 1.0e2, 1.0e6 };
  zMat m, u, v;
  double sv[10], smax, smin, c;
  int i, j, k, ks, kk, t;
  bool result = true, result_deg = true;

  m = zMatAlloc( rowsize, colsize );
  u = zMatAllocSqr( rowsize );
  v = zMatAllocSqr( colsize );
  for( t=0; t<N; t++ )
    for( ks=0; ks<(int)(sizeof(scale)/sizeof(double)); ks++ )
      for( kk=0; kk<(int)(sizeof(kappa)/sizeof(double)); kk++ ){
        rand_orthogonal( u );
        rand_orthogonal( v );
        for( k=0; k<colsize; k++ ) sv[k] = scale[ks] * pow( kappa[kk], -(double)k/(colsize-1) );
        for( i=0; i<rowsize; i++ )
          for( j=0; j<colsize; j++ ){
            for( c=0, k=0; k<colsize; k++ ) c += zMatElemNC(u,i,k) * sv[k] * zMatElemNC(v,j,k);
            zMatSetElemNC( m, i, j, c );
          }
        smax = zMatSingularValueMax( m );
        smin = zMatSingularValueMin( m );
        c = zMatCondNum( m );
        if( !( fabs( smax - sv[0] ) <= 1.0e-13 * sv[0] ) ||
            !( fabs( smin - sv[colsize-1] ) <= 100 * kappa[kk] * DBL_EPSILON * sv[colsize-1] ) ||
            !( fabs( c - kappa[kk] ) <= 100 * kappa[kk] * DBL_EPSILON * kappa[kk] ) ){
          eprintf( "scale = %g, kappa = %g: max = %.17g, min = %.17g, condition number = %.17g\n", scale[ks], kappa[kk], smax, smin, c );
          result = false;
        }
      }
  /* rank-deficient and zero matrices */
  zMatRandUniform( m, -1, 1 );
  zMatSetElemNC( m, 0, 0, 0 );
  for( i=0; i<rowsize; i++ ) zMatSetElemNC( m, i, colsize-1, 2 * zMatElemNC(m,i,0) );
  if( zMatSingularValueMin( m ) != 0 || zMatCondNum( m ) != HUGE_VAL ) result_deg = false;
  zMatZero( m );
  if( zMatSingularValueMax( m ) != 0 || zMatSingularValueMin( m ) != 0 || zMatCondNum( m ) != HUGE_VAL ) result_deg = false;
  zMatFreeAtOnce( 3, m, u, v );
  zAssert( zMatSingularValueMax + zMatSingularValueMin + zMatCondNum, result );
  zAssert( zMatSingularValueMin + zMatCondNum (rank-deficient matrices), result_deg );
}

/* symmetric matrices with multiple eigenvalues of various scales, the zero matrix, and the identity
 * matrix for the bisection method. */
void assert_mat_sym_eig_bisec_special(void)
{
  const double scale[] = { 1.0e-200, 1.0e-8, 1.0, 1.0e8, 1.0e200 };
  zMat m, q, eigbase;
  zVec eigval;
  double s;
  int i, j, k, n, t, ks;
  bool result_multiple = true, result_special = true;

  for( t=0; t<N; t++ )
    for( ks=0; ks<(int)( sizeof(scale)/sizeof(double) ); ks++ ){
      n = zRandI( 2, 10 );
      m = zMatAllocSqr( n );
      q = zMatAllocSqr( n );
      eigbase = zMatAllocSqr( n );
      eigval = zVecAlloc( n );
      rand_orthogonal( q );
      for( k=0; k<n; k++ ) zVecSetElemNC( eigval, k, zRandI(-2,2) * scale[ks] ); /* multiple eigenvalues */
      for( i=0; i<n; i++ )
        for( j=0; j<=i; j++ ){
          for( s=0, k=0; k<n; k++ ) s += zMatElemNC(q,i,k) * zVecElemNC(eigval,k) * zMatElemNC(q,j,k);
          zMatSetElemNC( m, i, j, s );
          zMatSetElemNC( m, j, i, s );
        }
      if( !zMatSymEigBisec( m, eigval, eigbase ) || !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ){
        eprintf( "failed for a %d x %d matrix of scale %g\n", n, n, scale[ks] );
        result_multiple = false;
      }
      zMatFreeAtOnce( 3, m, q, eigbase );
      zVecFree( eigval );
    }
  n = 5;
  m = zMatAllocSqr( n );
  eigbase = zMatAllocSqr( n );
  eigval = zVecAlloc( n );
  zMatZero( m );
  if( !zMatSymEigBisec( m, eigval, eigbase ) || !zVecIsTol( eigval, 0 ) ||
      !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ) result_special = false;
  zMatIdent( m );
  if( !zMatSymEigBisec( m, eigval, eigbase ) || !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ) result_special = false;
  for( i=0; i<n; i++ )
    if( !( fabs( zVecElemNC(eigval,i) - 1 ) <= TOL_EIG * n * DBL_EPSILON ) ) result_special = false;
  zMatFreeAtOnce( 2, m, eigbase );
  zVecFree( eigval );
  zAssert( zMatSymEigBisec (multiple eigenvalues of various scales), result_multiple );
  zAssert( zMatSymEigBisec (zero and identity matrices), result_special );
}

/* symmetric matrices for which Sturm's count meets zero pivots, or which have many multiple eigenvalues. */
void assert_mat_sym_eig_bisec_degenerate(void)
{
  zMat m, eigbase;
  zVec eigval;
  int i, j, k, n;
  const int num = 300;
  bool result_pivot = true, result_ones = true, result_graph = true;

  for( n=2; n<=40; n++ ){
    m = zMatAllocSqr( n );
    eigbase = zMatAllocSqr( n );
    eigval = zVecAlloc( n );
    /* tridiagonal matrix with zero diagonal components, the eigenvalues of which are 2 cos( k pi / (n+1) ) */
    for( i=1; i<n; i++ ){
      zMatSetElemNC( m, i, i-1, 1 );
      zMatSetElemNC( m, i-1, i, 1 );
    }
    if( !zMatSymEigBisec( m, eigval, eigbase ) || !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ) result_pivot = false;
    for( i=0; i<n; i++ )
      if( !( fabs( zVecElemNC(eigval,i) - 2 * cos( (i+1)*zPI/(n+1) ) ) <= TOL_EIG * n * DBL_EPSILON ) ) result_pivot = false;
    /* matrix of ones, the eigenvalues of which are n and zeros */
    zRawVecSetAll( zMatBuf(m), n*n, 1 );
    if( !zMatSymEigBisec( m, eigval, eigbase ) || !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ) result_ones = false;
    zMatFreeAtOnce( 2, m, eigbase );
    zVecFree( eigval );
  }
  /* Laplacian matrices of random graphs */
  for( k=0; k<num; k++ ){
    n = zRandI( 2, 15 );
    m = zMatAllocSqr( n );
    eigbase = zMatAllocSqr( n );
    eigval = zVecAlloc( n );
    for( i=1; i<n; i++ )
      for( j=0; j<i; j++ ){
        if( zRandI( 0, 2 ) > 0 ) continue;
        zMatSetElemNC( m, i, j, -1 );
        zMatSetElemNC( m, j, i, -1 );
        zMatElemNC(m,i,i) += 1;
        zMatElemNC(m,j,j) += 1;
      }
    if( !zMatSymEigBisec( m, eigval, eigbase ) || !check_mat_sym_eig_rel( m, eigval, eigbase, TOL_EIG ) ) result_graph = false;
    zMatFreeAtOnce( 2, m, eigbase );
    zVecFree( eigval );
  }
  zAssert( zMatSymEigBisec (zero pivots), result_pivot );
  zAssert( zMatSymEigBisec (matrices of ones), result_ones );
  zAssert( zMatSymEigBisec (Laplacian matrices of graphs), result_graph );
}

void assert_mat_svd_minmax(void)
{
  zMat m, u, v;
  zVec sv;
  int i, rank;
  const int rowsize = 20, colsize = 10;
  double s_max, s_min;
  bool result = true;

  m = zMatAlloc( rowsize, colsize );
  u = zMatAllocSqr( rowsize );
  v = zMatAlloc( rowsize, colsize );
  sv = zVecAlloc( rowsize );
  for( i=0; i<N; i++ ){
    zMatRandUniform( m, -10, 10 );
    s_max = zMatSingularValueMax( m );
    s_min = zMatSingularValueMin( m );
    rank = zMatSVD( m, u, sv, v );
    if( !zEqual( s_max, zVecElemNC(sv,0), zTOL ) ){
      eprintf( "mismatch the greatest singular value: %g / %g\n", s_max, zVecElemNC(sv,0) );
      result = false;
    }
    if( !zEqual( s_min, zVecElemNC(sv,rank-1), zTOL ) ){
      eprintf( "mismatch the least singular value: %g / %g\n", s_min, zVecElemNC(sv,rank-1) );
      result = false;
    }
  }
  zMatFree( m );
  zMatFree( u );
  zMatFree( v );
  zVecFree( sv );
  zAssert( zMatSingularValueMax & zMatSingularValueMin, result );
}

/* sum of the squares of the r x r minors of an r x c matrix (r=2,3), which is the squared volume by
 * the Cauchy-Binet formula. */
double row_volume_cauchy_binet_sqr(zMat m)
{
  zMat minor;
  double s = 0, d;
  int c[3], i, k, r;

  r = zMatRowSizeNC(m);
  minor = zMatAllocSqr( r );
  for( c[0]=0; c[0]<zMatColSizeNC(m); c[0]++ )
    for( c[1]=c[0]+1; c[1]<zMatColSizeNC(m); c[1]++ )
      for( c[2]=( r > 2 ? c[1]+1 : zMatColSizeNC(m)-1 ); c[2]<zMatColSizeNC(m); c[2]++ ){
        for( i=0; i<r; i++ )
          for( k=0; k<r; k++ ) zMatSetElemNC( minor, i, k, zMatElemNC(m,i,c[k]) );
        d = zMatDet( minor );
        s += d * d;
      }
  zMatFree( minor );
  return s;
}

void assert_mat_row_volume(void)
{
  zMat m, mcp, u, v, q;
  double sv[6], vol, ref, norm;
  int i, j, k, r, c, t, e;
  bool result_det = true, result_sv = true, result_scale = true, result_cb = true, result_inv = true, result_dst = true, result_deg = true;

  /* the relative errors of the volume and the references, which are proportional to the condition
   * number of the matrix, are compared with r cond(m) DBL_EPSILON times TOL_EIG for r rows, except
   * for the cases of exactly scaled rows and of the controlled singular values. */
  for( t=0; t<N; t++ ){
    /* square matrices */
    r = zRandI( 1, 8 );
    m = zMatAllocSqr( r );
    zMatRandUniform( m, -1, 1 );
    vol = zMatRowVolume( m );
    ref = fabs( zMatDet( m ) );
    if( !( fabs( vol - ref ) <= TOL_EIG * r * zMatCondNum( m ) * DBL_EPSILON * ref ) ){
      eprintf( "%d x %d: volume = %.17g, |det| = %.17g\n", r, r, vol, ref );
      result_det = false;
    }
    zMatFree( m );
    /* products of singular values */
    r = zRandI( 1, 6 );
    c = zRandI( r, 10 );
    m = zMatAlloc( r, c );
    u = zMatAllocSqr( r );
    v = zMatAllocSqr( c );
    rand_orthogonal( u );
    rand_orthogonal( v );
    norm = pow( 10, zRandI( -40, 40 ) ); /* the scale of the whole matrix */
    for( k=0; k<r; k++ ) sv[k] = norm * pow( 10, zRandF( -2, 2 ) );
    for( i=0; i<r; i++ )
      for( j=0; j<c; j++ ){
        for( vol=0, k=0; k<r; k++ ) vol += zMatElemNC(u,i,k) * sv[k] * zMatElemNC(v,k,j);
        zMatSetElemNC( m, i, j, vol );
      }
    for( ref=1, k=0; k<r; k++ ) ref *= sv[k];
    vol = zMatRowVolume( m );
    if( !( fabs( vol - ref ) <= 1.0e-10 * ref ) ){
      eprintf( "%d x %d: volume = %.17g, product of singular values = %.17g\n", r, c, vol, ref );
      result_sv = false;
    }
    zMatFreeAtOnce( 3, m, u, v );
    /* rows of extremely different scales, exactly scaled by powers of two */
    r = zRandI( 2, 6 );
    c = zRandI( r, 10 );
    m = zMatAlloc( r, c );
    zMatRandUniform( m, -1, 1 );
    ref = zMatRowVolume( m );
    for( e=0, i=0; i<r; i++ ){
      k = i % 2 == 0 ? zRandI( 600, 700 ) : -zRandI( 600, 700 );
      if( i == r-1 ) k = _zLimit( -e, -700, 700 ); /* the volume is kept representable */
      zRawVecMulDRC( zMatRowBufNC(m,i), ldexp( 1, k ), c );
      e += k;
    }
    ref = ldexp( ref, e );
    vol = zMatRowVolume( m );
    if( !( fabs( vol - ref ) <= 1.0e-12 * ref ) ){
      eprintf( "%d x %d: volume = %.17g, expected = %.17g (2^%d)\n", r, c, vol, ref, e );
      result_scale = false;
    }
    zMatFree( m );
    /* Cauchy-Binet formula */
    r = zRandI( 2, 3 );
    c = zRandI( r, 6 );
    m = zMatAlloc( r, c );
    zMatRandUniform( m, -1, 1 );
    vol = zMatRowVolume( m );
    ref = sqrt( row_volume_cauchy_binet_sqr( m ) );
    if( !( fabs( vol - ref ) <= TOL_EIG * r * zMatCondNum( m ) * DBL_EPSILON * ref ) ){
      eprintf( "%d x %d: volume = %.17g, by Cauchy-Binet = %.17g\n", r, c, vol, ref );
      result_cb = false;
    }
    zMatFree( m );
    /* invariance against swaps of rows and orthogonal transformations from the right side */
    r = zRandI( 2, 6 );
    c = zRandI( r, 10 );
    m = zMatAlloc( r, c );
    mcp = zMatAlloc( r, c );
    q = zMatAllocSqr( c );
    zMatRandUniform( m, -1, 1 );
    rand_orthogonal( q );
    ref = zMatRowVolume( m );
    zMulMatMatNC( m, q, mcp );
    zMatSwapRowNC( mcp, 0, r-1 );
    vol = zMatRowVolume( mcp );
    if( !( fabs( vol - ref ) <= TOL_EIG * r * zMatCondNum( m ) * DBL_EPSILON * ref ) ){
      eprintf( "%d x %d: volume = %.17g, after transformation = %.17g\n", r, c, ref, vol );
      result_inv = false;
    }
    /* destructive version */
    zMatCopyNC( m, mcp );
    if( zMatRowVolumeDST( mcp ) != ref ) result_dst = false;
    zMatFreeAtOnce( 3, m, mcp, q );
  }
  /* row-long, rank-deficient and zero matrices */
  m = zMatAlloc( 4, 3 );
  zMatRandUniform( m, -1, 1 );
  if( zMatRowVolume( m ) != 0 ) result_deg = false;
  zMatFree( m );
  m = zMatAlloc( 3, 5 );
  zMatRandUniform( m, -1, 1 );
  for( j=0; j<5; j++ ) zMatSetElemNC( m, 2, j, zMatElemNC(m,0,j) - 2 * zMatElemNC(m,1,j) );
  for( norm=1, i=0; i<3; i++ ) norm *= zRawVecNorm( zMatRowBufNC(m,i), 5 );
  if( !( zMatRowVolume( m ) <= 1.0e-14 * norm ) ) result_deg = false;
  zMatZero( m );
  if( zMatRowVolume( m ) != 0 ) result_deg = false;
  zMatFree( m );
  zAssert( zMatRowVolume (absolute determinants of square matrices), result_det );
  zAssert( zMatRowVolume (products of singular values), result_sv );
  zAssert( zMatRowVolume (rows of extremely different scales), result_scale );
  zAssert( zMatRowVolume (Cauchy-Binet formula), result_cb );
  zAssert( zMatRowVolume (invariance against row swaps and orthogonal transformations), result_inv );
  zAssert( zMatRowVolumeDST, result_dst );
  zAssert( zMatRowVolume (row-long, rank-deficient and zero matrices), result_deg );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_mat_hessenberg();
  assert_mat_eig();
  assert_mat_eig_scale();
  assert_mat_eig_special();
  assert_mat_eig_random();
  assert_mat_eig_dqr_scalar();
  assert_mat_decomp_schur();
  assert_mat_sym_eig();
  assert_mat_sym_eig_random();
  assert_mat_sym_eig_bisec_special();
  assert_mat_sym_eig_bisec_degenerate();
  assert_mat_sym_eig_jacobi_scale();
  assert_mat_sym_eig_jacobi_special();
  assert_mat_svd();
  assert_mat_svd_random();
  assert_mat_svd_scale();
  assert_mat_svd_rank();
  assert_mat_svd_invalid();
  assert_mat_svd_minmax();
  assert_mat_eig_power();
  assert_mat_eig_power_reproducible();
  assert_mat_singular_value();
  assert_mat_row_volume();
  return 0;
}

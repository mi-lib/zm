#include <zm/zm.h>
#include <float.h>

#define TOL 10.0 /* tolerance in the unit of n eps */

/* check if the scores are in descending order, the loading is orthonormal, and cov loading = loading diag(score). */
bool check_pca(zMat cov, zVec score, zMat loading)
{
  int i, n;
  zMat ltl;
  zVec v, e;
  double norm;
  bool result = true;

  n = zVecSizeNC(score);
  for( i=1; i<n; i++ )
    if( zVecElemNC(score,i-1) < zVecElemNC(score,i) ){
      eprintf( "scores not in descending order: %g < %g\n", zVecElemNC(score,i-1), zVecElemNC(score,i) );
      result = false;
    }
  ltl = zMatAllocSqr( n );
  v = zVecAlloc( n );
  e = zVecAlloc( n );
  norm = zMatNorm( cov );
  for( i=0; i<n; i++ ){
    zMatGetCol( loading, i, v );
    zMulMatVec( cov, v, e );
    zVecCatDRC( e, -zVecElemNC(score,i), v );
    if( !( zVecNorm( e ) <= TOL * n * DBL_EPSILON * norm ) ){
      eprintf( "principal component #%d: relative residual = %g\n", i, zVecNorm(e) / norm );
      result = false;
    }
  }
  zMulMatTMat( loading, loading, ltl );
  for( i=0; i<n; i++ ) zMatElemNC(ltl,i,i) -= 1;
  if( !( zMatNorm( ltl ) <= TOL * n * DBL_EPSILON ) ){
    eprintf( "loading not orthonormal: |L^T L - I| = %g\n", zMatNorm(ltl) );
    result = false;
  }
  zMatFree( ltl );
  zVecFree( v );
  zVecFree( e );
  return result;
}

/* the smallest number of components, the cumulative contribution ratio of which is not less than cr. */
int pca_num(zVec score, double cr)
{
  int n;
  double sum = 0, total;

  total = zVecElemSum( score );
  for( n=0; n<zVecSizeNC(score); n++ ){
    if( sum >= cr * total ) break;
    sum += zVecElemNC(score,n);
  }
  return n;
}

/* points on the coordinate axes, the variances along which are 1/3, 4/3 and 3 in ascending order. */
void assert_pca_axis(void)
{
  zVecData points;
  zVec mean, score, p;
  zMat loading, cov;
  double expected[] = { 3.0, 4.0/3, 1.0/3 };
  double cr[] =       { 0.0, 0.5, 0.9, 0.95, 1.0 };
  int num[] =         { 0,   1,   2,   3,    3 };
  int i, k, n;
  bool result = true;

  zVecDataInitList( &points );
  p = zVecAlloc( 3 );
  for( k=0; k<3; k++ )
    for( i=-1; i<=1; i+=2 ){
      zVecZero( p );
      zVecSetElemNC( p, k, i*(k+1) );
      zVecDataAdd( &points, p ); /* a clone of p is inserted */
    }
  zVecFree( p );
  mean = zVecAlloc( 3 );
  score = zVecAlloc( 3 );
  loading = zMatAllocSqr( 3 );
  cov = zMatAllocSqr( 3 );
  zVecDataMeanCov( &points, mean, cov );
  for( i=0; i<5; i++ ){
    if( ( n = zVecDataPCA( &points, cr[i], mean, score, loading ) ) != num[i] ){
      eprintf( "cr = %g: number of principal components = %d (expected %d)\n", cr[i], n, num[i] );
      result = false;
    }
    if( !check_pca( cov, score, loading ) ) result = false;
    for( k=0; k<3; k++ ){
      if( !( fabs( zVecElemNC(score,k) - expected[k] ) <= TOL * DBL_EPSILON ) ){
        eprintf( "score #%d = %.17g (expected %.17g)\n", k, zVecElemNC(score,k), expected[k] );
        result = false;
      }
      /* the k-th principal axis is the (2-k)-th coordinate axis */
      if( !( fabs( fabs( zMatElemNC(loading,2-k,k) ) - 1 ) <= TOL * DBL_EPSILON ) ){
        eprintf( "principal axis #%d is not the coordinate axis #%d\n", k, 2-k );
        result = false;
      }
    }
  }
  zVecDataDestroy( &points );
  zVecFree( mean );
  zVecFree( score );
  zMatFree( loading );
  zMatFree( cov );
  zAssert( zVecDataPCA (points on axes), result );
}

#define N_TEST 100
#define N_POINT 200
void assert_pca_random(void)
{
  zVecData points;
  zVec mean, score, p;
  zMat loading, cov;
  int i, j, k, dim, n;
  double cr;
  bool result = true;

  for( k=0; k<N_TEST; k++ ){
    dim = zRandI( 1, 10 );
    mean = zVecAlloc( dim );
    score = zVecAlloc( dim );
    loading = zMatAllocSqr( dim );
    cov = zMatAllocSqr( dim );
    zVecDataInitList( &points );
    p = zVecAlloc( dim );
    for( i=0; i<N_POINT; i++ ){ /* components with various scales */
      for( j=0; j<dim; j++ ) zVecSetElemNC( p, j, zRandF(-1,1) * pow( 10, (j*7)%5 - 2 ) );
      zVecDataAdd( &points, p ); /* a clone of p is inserted */
    }
    zVecFree( p );
    cr = zRandF( 0, 1 );
    n = zVecDataPCA( &points, cr, mean, score, loading );
    zVecDataMeanCov( &points, mean, cov );
    if( !check_pca( cov, score, loading ) ) result = false;
    if( n != pca_num( score, cr ) ){
      eprintf( "cr = %g: number of principal components = %d (expected %d)\n", cr, n, pca_num( score, cr ) );
      result = false;
    }
    zVecDataDestroy( &points );
    zVecFree( mean );
    zVecFree( score );
    zMatFree( loading );
    zMatFree( cov );
  }
  zAssert( zVecDataPCA (random), result );
}

void assert_pca_invalid(void)
{
  zVecData points;
  zVec mean, score, p;
  zMat loading;
  bool result = true;

  zVecDataInitList( &points );
  mean = zVecAlloc( 2 );
  score = zVecAlloc( 2 );
  loading = zMatAllocSqr( 2 );
  if( zVecDataPCA( &points, 0.9, mean, score, loading ) != -1 ) result = false; /* empty set */
  p = zVecCreateList( 3, 1.0, 2.0, 3.0 );
  zVecDataAdd( &points, p );
  zVecFree( p );
  if( zVecDataPCA( &points, 0.9, mean, score, loading ) != -1 ) result = false; /* size mismatch */
  zVecDataDestroy( &points );
  zVecFree( mean );
  zVecFree( score );
  zMatFree( loading );
  zAssert( zVecDataPCA (invalid input), result );
}

void assert_cluster_method_invalid(void)
{
  zVecMultiCluster mc;
  zVecData points;
  bool result;

  zVecDataInitList( &points );
  zVecMultiClusterInit( &mc, 2 );
  zEchoOff();
  result = !zVecMultiClusterSetErrorFunc( &mc, 0, NULL, NULL ) && zVecSizeNC(mc.method.error) == 2 && /* kept */
           zVecMultiClusterKMedoids( &mc, &points, 2 ) == -1;
  zEchoOn();
  zVecMultiClusterDestroy( &mc );
  zVecDataDestroy( &points );
  zAssert( zVecMultiCluster (invalid error function and empty samples), result );
}

/* statistics of the same samples in an array and a list */
void assert_stat_array_list(void)
{
  zVecData array, list;
  zVec v, w, min1, max1, min2, max2, mean1, mean2;
  zMat cov1, cov2;
  int i;
  bool result;

  zVecDataInitArray( &array, 3, 50 );
  zVecDataInitList( &list );
  v = zVecAlloc( 3 );
  for( i=0; i<50; i++ ){
    zVecRandUniform( v, -2, 3 );
    zVecDataAdd( &array, v );
    zVecDataAdd( &list, v );
  }
  min1 = zVecAlloc( 3 ); max1 = zVecAlloc( 3 ); mean1 = zVecAlloc( 3 );
  min2 = zVecAlloc( 3 ); max2 = zVecAlloc( 3 ); mean2 = zVecAlloc( 3 );
  cov1 = zMatAllocSqr( 3 ); cov2 = zMatAllocSqr( 3 );
  result = zVecDataMinMax( &array, min1, max1 ) && zVecDataMinMax( &list, min2, max2 ) &&
           zVecEqual( min1, min2, 0 ) && zVecEqual( max1, max2, 0 );
  result = result && zVecDataMeanCov( &array, mean1, cov1 ) && zVecDataMeanCov( &list, mean2, cov2 ) &&
           zVecEqual( mean1, mean2, zTOL ) && zMatEqual( cov1, cov2, zTOL );
  result = result && zIsTiny( zVecDataMeanVar( &array, mean1 ) - zMatTrace( cov1 ) );
  w = zVecAlloc( 2 );
  zEchoOff();
  result = result && !zVecDataSum( &array, w ) && !zVecDataMean( &array, w ) && zVecDataVar( &array, w ) == HUGE_VAL &&
           !zVecDataMinMax( &array, w, w );
  zEchoOn();
  zAssert( zVecDataMinMax + zVecDataMeanCov + zVecDataMeanVar (array and list), result );
  zVecFreeAtOnce( 8, v, w, min1, max1, mean1, min2, max2, mean2 );
  zMatFree( cov1 ); zMatFree( cov2 );
  zVecDataDestroy( &array );
  zVecDataDestroy( &list );
}

/* random vectors from normal distribution */
void assert_rand_nd(void)
{
  zVecData data, addr;
  zVec mean, m;
  zMat cov, c;
  const int n = 20000;
  bool result;

  mean = zVecCreateList( 2, 1.0, -2.0 );
  cov = zMatCreateList( 2, 2, 2.0, 0.5, 0.5, 1.0 );
  m = zVecAlloc( 2 );
  c = zMatAllocSqr( 2 );
  zVecDataInitList( &data );
  result = zVecDataGenRandND( &data, n, mean, cov ) == n && zVecDataSize( &data ) == n &&
           zVecDataMeanCov( &data, m, c ) && zVecEqual( m, mean, 0.05 ) && zMatEqual( c, cov, 0.1 );
  result = result && zVecDataAddRandND( &data, 10, mean, cov ) == 10 && zVecDataSize( &data ) == n+10;
  result = result && zVecDataGenRandND( &data, 10, mean, cov ) == 10 && zVecDataSize( &data ) == 10; /* cleared */
  zVecDataDestroy( &data );
  zVecDataInitArray( &data, 2, 10 );
  result = result && zVecDataAddRandND( &data, 15, mean, cov ) == 10 && zVecDataGenRandND( &data, 5, mean, cov ) == 5 &&
           zVecDataSize( &data ) == 5;
  zVecDataDestroy( &data );
  zVecDataInitAddrList( &addr );
  zEchoOff();
  result = result && zVecDataAddRandND( &addr, 5, mean, cov ) == 0 && zVecDataGenRandND( &addr, 5, mean, cov ) == 0 &&
           zVecDataIsEmpty( &addr );
  zEchoOn();
  zVecDataDestroy( &addr );
  zAssert( zVecDataAddRandND + zVecDataGenRandND, result );
  zVecFreeAtOnce( 2, mean, m );
  zMatFree( cov );
  zMatFree( c );
}

/* RANSAC for a line y = a x + b, where q = (a, b) */
static double ransac_error(const zVec q, const zVec s, void *util)
{
  return zVecElemNC(q,0)*zVecElemNC(s,0) + zVecElemNC(q,1) - zVecElemNC(s,1);
}

static zVec ransac_fit(zVec q, zVecData *data, void *util)
{
  zMat m;
  zVec b, phi, s;

  m = zMatAllocSqr( 2 );
  b = zVecAlloc( 2 );
  phi = zVecAlloc( 2 );
  zVecDataRewind( data );
  while( ( s = zVecDataFetch( data ) ) ){
    zVecSetElemList( phi, zVecElemNC(s,0), 1.0 );
    zMatAddDyadNC( m, phi, phi );
    zVecCatNCDRC( b, zVecElemNC(s,1), phi );
  }
  zLESolveGauss( m, b, q );
  zMatFree( m );
  zVecFree( b );
  zVecFree( phi );
  return q;
}

#define N_RANSAC 100
void assert_ransac(void)
{
  zVecData sample, inlier, inlier_copy;
  zVec q, v, s, addr[N_RANSAC];
  double x;
  int i, n_in = 0;
  bool result = true, result_inlier = true;

  zVecDataInitList( &sample );
  v = zVecAlloc( 2 );
  for( i=0; i<N_RANSAC; i++ ){
    x = zRandF( -5, 5 );
    if( i % 10 < 3 ) /* outliers */
      zVecSetElemList( v, x, 2*x + 1 + ( i % 2 ? 1 : -1 ) * zRandF( 5, 20 ) );
    else{
      zVecSetElemList( v, x, 2*x + 1 + zRandF( -0.05, 0.05 ) );
      n_in++;
    }
    zVecDataAdd( &sample, v );
  }
  zVecDataRewind( &sample );
  for( i=0; ( s = zVecDataFetch( &sample ) ); i++ ) addr[i] = s;
  q = zVecAlloc( 2 );
  zVecDataInitAddrList( &inlier );
  zVecDataInitList( &inlier_copy );
  if( !zRANSACSaveInlier( q, &sample, ransac_fit, ransac_error, NULL, 4, 100, 0.2, &inlier ) ||
      !zIsTol( zVecElemNC(q,0) - 2, 0.05 ) || !zIsTol( zVecElemNC(q,1) - 1, 0.05 ) ) result = false;
  /* the samples are kept */
  zVecDataRewind( &sample );
  for( i=0; ( s = zVecDataFetch( &sample ) ); i++ )
    if( i >= N_RANSAC || s != addr[i] ) result = false;
  if( i != N_RANSAC ) result = false;
  /* inliers refer to the samples */
  if( zVecDataSize( &inlier ) != n_in ) result_inlier = false;
  zVecDataRewind( &inlier );
  while( ( s = zVecDataFetch( &inlier ) ) ){
    for( i=0; i<N_RANSAC; i++ ) if( s == addr[i] ) break;
    if( i == N_RANSAC || fabs( ransac_error( q, s, NULL ) ) >= 0.4 ) result_inlier = false;
  }
  zVecZero( q );
  if( !zRANSAC( q, &sample, ransac_fit, ransac_error, NULL, 4, 100, 0.2 ) ||
      !zIsTol( zVecElemNC(q,0) - 2, 0.05 ) || !zIsTol( zVecElemNC(q,1) - 1, 0.05 ) ) result = false;
  if( !zRANSACSaveInlier( q, &sample, ransac_fit, ransac_error, NULL, 4, 100, 0.2, &inlier_copy ) ||
      zVecDataSize( &inlier_copy ) != n_in ) result_inlier = false;
  zEchoOff();
  if( zRANSAC( q, &sample, ransac_fit, ransac_error, NULL, N_RANSAC+1, 10, 0.2 ) ) result = false; /* too many selected samples */
  zEchoOn();
  zAssert( zRANSAC + zRANSACSaveInlier (samples are kept), result );
  zAssert( zRANSACSaveInlier (inliers), result_inlier );
  zVecDataDestroy( &inlier );
  zVecDataDestroy( &inlier_copy );
  zVecDataDestroy( &sample );
  zVecFreeAtOnce( 2, q, v );
}

/* X-means with test functions that always keep or always divide clusters */
static bool xmeans_keep(const zVecClusterMethod *method, const zVecCluster *c, const zVecCluster *c1, const zVecCluster *c2){ return true; }
static bool xmeans_divide(const zVecClusterMethod *method, const zVecCluster *c, const zVecCluster *c1, const zVecCluster *c2){ return false; }

void assert_xmeans(void)
{
  zVecMultiCluster mc;
  zVecClusterListCell *cc;
  zVecData points;
  zVec v;
  int i, n;
  bool result;

  zVecDataInitArray( &points, 2, 200 );
  v = zVecAlloc( 2 );
  for( i=0; i<200; i++ ){
    zVecRandUniform( v, -1, 1 );
    zVecDataAdd( &points, v );
  }
  zVecFree( v );
  zVecMultiClusterInit( &mc, 2 );
  result = zVecMultiClusterXMeans( &mc, &points, xmeans_keep ) == 0 && zListSize(zVecMultiClusterClusterList(&mc)) == 1 &&
           zListSize(zVecClusterSampleList(&zListHead(zVecMultiClusterClusterList(&mc))->data)) == 200;
  result = result && zVecMultiClusterXMeans( &mc, &points, xmeans_divide ) >= 0 && zListSize(zVecMultiClusterClusterList(&mc)) > 1;
  n = 0;
  zListForEach( zVecMultiClusterClusterList(&mc), cc )
    n += zListSize(zVecClusterSampleList(&cc->data));
  result = result && n == 200;
  zVecMultiClusterDestroy( &mc );
  zVecDataDestroy( &points );
  zAssert( zVecMultiClusterXMeans, result );
}

/* find clusters of samples uniformly distributed in boxes at (0,0) and (10,0) by X-means, and check if they are the boxes. */
static bool check_xmeans_box(int (* xmeans)(zVecMultiCluster*,zVecData*), int n1, int n2)
{
  zVecMultiCluster mc;
  zVecClusterListCell *cc;
  zVecAddrListCell *pc;
  zVecData points;
  zVec v;
  int i;
  bool result;

  zVecDataInitArray( &points, 2, n1 + n2 );
  v = zVecAlloc( 2 );
  for( i=0; i<n1+n2; i++ ){
    zVecRandUniform( v, -1, 1 );
    if( i >= n1 ) zVecElemNC(v,0) += 10;
    zVecDataAdd( &points, v );
  }
  zVecFree( v );
  zVecMultiClusterInit( &mc, 2 );
  result = xmeans( &mc, &points ) >= 0 && zListSize(zVecMultiClusterClusterList(&mc)) == ( n2 > 0 ? 2 : 1 );
  zListForEach( zVecMultiClusterClusterList(&mc), cc ){
    i = zListSize(zVecClusterSampleList(&cc->data));
    if( i != n1 && i != n2 ) result = false;
    zListForEach( zVecClusterSampleList(&cc->data), pc )
      if( !zIsTol( zVecElemNC(pc->data,0) - zVecElemNC(cc->data.core,0), 2 ) ) result = false;
  }
  zVecMultiClusterDestroy( &mc );
  zVecDataDestroy( &points );
  return result;
}

/* X-means of samples which coincide with each other at k locations */
static bool check_xmeans_coincident(int k)
{
  zVecMultiCluster mc;
  zVecData points;
  zVec v;
  int i;
  bool result;

  zVecDataInitArray( &points, 2, 20*k );
  v = zVecAlloc( 2 );
  for( i=0; i<20*k; i++ ){
    zVecSetElemList( v, 0.1 + i % k, 0.7 );
    zVecDataAdd( &points, v );
  }
  zVecFree( v );
  zVecMultiClusterInit( &mc, 2 );
  result = zVecMultiClusterXMeansBIC( &mc, &points ) >= 0 && zListSize(zVecMultiClusterClusterList(&mc)) == k;
  zVecMultiClusterDestroy( &mc );
  zVecDataDestroy( &points );
  return result;
}

void assert_xmeans_test(void)
{
  int i;
  bool result = false;

  zAssert( zVecMultiClusterXMeansBIC,
    check_xmeans_box( zVecMultiClusterXMeansBIC, 300, 0 ) &&
    check_xmeans_box( zVecMultiClusterXMeansBIC, 150, 150 ) );
  for( i=0; i<10 && !result; i++ ) /* K-means might fall into a local optimum depending on the initial cores */
    result = check_xmeans_box( zVecMultiClusterXMeansBIC, 285, 15 );
  zAssert( zVecMultiClusterXMeansBIC (uneven clusters), result );
  zAssert( zVecMultiClusterXMeansBIC (coincident samples), check_xmeans_coincident( 1 ) && check_xmeans_coincident( 2 ) );
  zAssert( zVecMultiClusterXMeansDensity,
    check_xmeans_box( zVecMultiClusterXMeansDensity, 300, 0 ) &&
    check_xmeans_box( zVecMultiClusterXMeansDensity, 150, 150 ) );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_pca_axis();
  assert_pca_random();
  assert_pca_invalid();
  assert_cluster_method_invalid();
  assert_stat_array_list();
  assert_rand_nd();
  assert_ransac();
  assert_xmeans();
  assert_xmeans_test();
  return EXIT_SUCCESS;
}

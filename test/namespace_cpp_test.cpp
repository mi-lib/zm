#include <zm/zm.h>

void assert_zm()
{
  double s1, c1, s2, c2, e1, e2;
  bool result;

  zm::sinCos( 0.3, &s1, &c1 ); zSinCos( 0.3, &s2, &c2 );
  result = s1 == s2 && c1 == c2;
  result = result && zm::sgn( -2.0 ) == -1 && zm::sqr( 3.0 ) == 9 && zm::cube( 2.0 ) == 8 && zm::powN( 2.0, 10 ) == 1024;
  result = result && zm::phaseNormalize( 3*zPI ) == zPhaseNormalize( 3*zPI ) && zm::sigmoid( 0.4 ) == zSigmoid( 0.4 );
  result = result && zm::add( 1.0, 1e-20, &e1 ) == zAdd( 1.0, 1e-20, &e2 ) && e1 == e2;
  result = result && zm::smoothStep( 0.3, 2 ) == zSmoothStep( 0.3, 2 );
  /* aliases of macros */
  result = result && zm::isTol( 0.1, 0.2 ) && !zm::isTol( 0.3, 0.2 ) && zm::isTiny( zTOL ) && !zm::isTiny( 2*zTOL );
  result = result && zm::isEven( 4 ) && !zm::isEven( 3 ) && zm::isOdd( 3 ) && !zm::isOdd( 4 );
  result = result && zm::isMax( 2, 1 ) && zm::isMin( 1, 2 ) && zm::isAbsMax( -3, 2 ) && zm::isAbsMin( 1, -2 ) && !zm::isMax( NAN, 1 );
  result = result && zm::fruct( 7.5, 2 ) == 1.5;
  result = result && zm::deg2rad( 180 ) == zPI && zm::rad2deg( zPI ) == 180;
  result = result && zm::isNan( NAN ) && zm::isInf( HUGE_VAL ) && zm::isFinite( 1.0 ) && !zm::isFinite( NAN );
  zAssert( C++::zm (miscellaneous functions), result );
}

void assert_sf()
{
  double s1, c1, s2, c2;
  bool result;

  result = zm::sf::gamma( 4.5 ) == zGamma( 4.5 ) && zm::sf::lnGamma( 4.5 ) == zLnGamma( 4.5 ) && zm::sf::beta( 2, 3 ) == zBeta( 2, 3 );
  result = result && zm::sf::erf( 0.5 ) == zErf( 0.5 ) && zm::sf::erf( 0.5, 10 ) == zErfN( 0.5, 10 );
  result = result && zm::sf::cdf( 1.0 ) == zCDF( 1.0 ) && zm::sf::cdf( 0 ) == 0.5;
  result = result && zm::sf::besselJ( 3, 1.5 ) == zBesselJ( 3, 1.5 ) && zm::sf::besselK0( 1.5 ) == zBesselK0( 1.5 );
  zm::sf::fresnelIntg( 0.7, &s1, &c1 ); zFresnelIntg( 0.7, &s2, &c2 );
  result = result && s1 == s2 && c1 == c2;
  zm::sf::fresnelIntg( 0.7, 2.0, &s1, &c1 ); zFresnelIntgScale( 0.7, 2.0, &s2, &c2 );
  result = result && s1 == s2 && c1 == c2;
  zm::sf::fresnelIntg( 0.7, 0.1, 0.2, 2.0, &s1, &c1 ); zFresnelIntgGen( 0.7, 0.1, 0.2, 2.0, &s2, &c2 );
  result = result && s1 == s2 && c1 == c2;
  zAssert( C++::zm::sf, result );
}

void assert_random()
{
  zRandMT mt1, mt2;
  bool result = true;
  int i;

  zRandInitSeedMT( &mt1, 1 );
  zRandInitSeedMT( &mt2, 1 );
  for( i=0; i<100; i++ ){
    if( zm::rnd::nd( &mt1, 1, 2 ) != zRandND( &mt2, 1, 2 ) ) result = false;
    if( zm::rnd::poisson( &mt1, 3 ) != zRandPoisson( &mt2, 3 ) ) result = false;
    if( zm::rnd::gamma( &mt1, 2 ) != zRandGamma( &mt2, 2 ) ) result = false;
    if( zm::rnd::nd( &mt1 ) != zRandND0( &mt2 ) ) result = false;
  }
  zAssert( C++::zm::rnd, result );
}

void assert_statistics_data()
{
  double data[] = { 3, -1, 4, 1, -5, 9, 2, 6 };
  double c[5];
  int im1, im2;
  bool result;

  result = zm::factorial( 5 ) == 120 && zm::combination( 5, 2 ) == 10 && zm::permutation( 5, 2 ) == 20;
  zm::combinationSeries( 4, 5, c );
  result = result && c[0] == 1 && c[1] == 4 && c[2] == 6 && c[3] == 4 && c[4] == 1;
  result = result && zm::statistics::normalDistrib( 0.3, 0, 1 ) == zNormalDistrib( 0.3, 0, 1 ) && zm::statistics::chi2CumDistrib( 2, 3 ) == zChi2CumDistrib( 2, 3 );
  zAssert( C++::zm (combinatorics) + zm::statistics, result );

  result = zm::data::max( data, 8, &im1 ) == 9 && im1 == 5 && zm::data::absMin( data, 8, &im2 ) == zDataAbsMin( data, 8, &im1 ) && im1 == im2;
  result = result && zm::data::mean( data, 8 ) == zDataMean( data, 8 ) && zm::data::var( data, 8 ) == zDataVar( data, 8 );
  result = result && zm::data::median( data, 8 ) == zDataMedian( data, 8 );
  zm::data::sort( data, 8 );
  result = result && data[0] == -5 && data[7] == 9;
  zAssert( C++::zm::data, result );
}

void assert_savgol()
{
  double src[20], dest1[20], dest2[20];
  int i;
  bool result = true;

  for( i=0; i<20; i++ ) src[i] = sin( 0.3*i ) + 0.01 * ( i % 3 - 1 );
  result = zm::savgol::smooth( src, 20, 7, 3, dest1 ) && zSavGol( src, 20, 7, 3, dest2 );
  for( i=0; i<20; i++ ) result = result && dest1[i] == dest2[i];
  result = result && zm::savgol::diff( src, 20, 7, 3, dest1 ) && zSavGolDiff( src, 20, 7, 3, dest2 );
  for( i=0; i<20; i++ ) result = result && dest1[i] == dest2[i];
  zAssert( C++::zm::savgol, result );
}

void assert_fft()
{
  zVec v, vi;
  zCVec f1, f2;
  bool result;

  v = zVecCreateList( 4, 1.0, 2.0, -1.0, 0.5 );
  vi = zVecAlloc( 4 );
  f1 = zCVecAlloc( 4 );
  f2 = zCVecAlloc( 4 );
  zm::fft::transform( v, f1 );
  zFFT( v, f2 );
  result = zCVecEqual( f1, f2, zTOL );
  zm::fft::inverse( f1, vi );
  result = result && zVecEqual( v, vi, zTOL );
  zVecFree( v ); zVecFree( vi );
  zCVecFree( f1 ); zCVecFree( f2 );
  zAssert( C++::zm::fft, result );
}

void assert_expansion()
{
  double e[] = { 1e-20, 1.0 };
  double h1[3], h2[3];
  bool result;

  result = zm::expansion::grow( 2, e, 3.0, h1 ) == zGrowExpansion( 2, e, 3.0, h2 ) && h1[0] == h2[0];
  result = result && zm::expansion::sgn( 2, e ) == 1 && zm::expansion::sgn( 0, e ) == 0;
  zAssert( C++::zm::expansion, result );
}

void assert_le_matrix()
{
  zMat a, inv, l, u;
  zVec b, x1, x2, wn, we;
  zIndex index;
  zCVec eigval;
  zCMat eigbase;
  bool result;

  a = zMatCreateList( 3, 3, 4.0, 1.0, 2.0, 1.0, 5.0, -1.0, 2.0, -1.0, 6.0 );
  b = zVecCreateList( 3, 1.0, -2.0, 3.0 );
  x1 = zVecAlloc( 3 ); x2 = zVecAlloc( 3 );
  wn = zVecAlloc( 3 ); we = zVecAlloc( 3 );
  zVecSetAll( wn, 1 ); zVecSetAll( we, 1 );
  zm::le::solveGauss( a, b, x1 );
  zLESolveGauss( a, b, x2 );
  result = zVecEqual( x1, x2, zTOL );
  zm::le::solveSR( a, b, wn, we, x1 );
  zLESolveSR( a, b, wn, we, x2 );
  result = result && zVecEqual( x1, x2, zTOL );
  zm::le::solveSR( a, b, wn, we, 0.1, x1 );
  zLESolveSRBias( a, b, wn, we, 0.1, x2 );
  result = result && zVecEqual( x1, x2, zTOL );
  zAssert( C++::zm::le, result );

  inv = zMatAlloc( 3, 3 );
  l = zMatAlloc( 3, 3 ); u = zMatAlloc( 3, 3 );
  index = zIndexCreate( 3 );
  zm::matrix::inv( a, inv );
  zLESolveGauss( a, b, x1 );
  zMulMatVec( inv, b, x2 );
  result = zVecEqual( x1, x2, zTOL ) && zm::matrix::det( a ) == zMatDet( a );
  result = result && zm::matrix::decompLU( a, l, u, index ) == 3;
  eigval = zCVecAlloc( 3 );
  eigbase = zCMatAllocSqr( 3 );
  result = result && zm::matrix::eig( a, eigval, eigbase, 0 ) && zm::matrix::condNum( a ) == zMatCondNum( a );
  zAssert( C++::zm::matrix, result );
  zMatFreeAtOnce( 4, a, inv, l, u );
  zVecFreeAtOnce( 5, b, x1, x2, wn, we );
  zIndexFree( index );
  zCVecFree( eigval );
  zCMatFree( eigbase );
}

double f_nle(double x, void *){ return x*x - 2; }
double f_opt(const zVec x, void *){ return zSqr( zVecElem(x,0) - 1 ) + zSqr( zVecElem(x,1) + 2 ); }

void assert_nle_opt()
{
  zVec min, max, ans;
  double x, eval;
  bool result;

  zm::nle::bisec( f_nle, &x, 0, 2, NULL, zTOL, zTOL, 0 );
  result = zIsTol( x - sqrt(2), 1e-6 );
  zAssert( C++::zm::nle, result );

  min = zVecCreateList( 2, -5.0, -5.0 );
  max = zVecCreateList( 2,  5.0,  5.0 );
  ans = zVecAlloc( 2 );
  zm::opt::solveNM( f_opt, NULL, min, max, 0, zTOL, ans, &eval );
  result = zIsTol( zVecElem(ans,0) - 1, 1e-4 ) && zIsTol( zVecElem(ans,1) + 2, 1e-4 );
  result = result && zIsTol( zm::opt::lineGoldenSection( f_nle, -1, 1, NULL, 0 ), 1e-6 );
  /* overload resolution of the default and the full versions (not evaluated) */
  (void)sizeof( zm::opt::solvePSO( f_opt, NULL, min, max, 0, zTOL, ans, &eval ) );
  (void)sizeof( zm::opt::solvePSO( f_opt, NULL, min, max, 0, zTOL, 10, 0.5, 0.5, 0.5, ans, &eval ) );
  (void)sizeof( zm::opt::solveGA( f_opt, NULL, min, max, 0, zTOL, ans, &eval ) );
  (void)sizeof( zm::opt::solveGA( f_opt, NULL, min, max, 0, zTOL, 10, 0.5, 0.1, ans, &eval ) );
  zAssert( C++::zm::opt, result );
  zVecFreeAtOnce( 3, min, max, ans );
}

void assert_pex()
{
  zComplex ans[2];
  zPex p;
  zCVec root;
  bool result;

  zm::complex::solveQE( 1, -3, 2, ans );
  result = ( zIsTiny( ans[0].re - 1 ) && zIsTiny( ans[1].re - 2 ) ) || ( zIsTiny( ans[0].re - 2 ) && zIsTiny( ans[1].re - 1 ) );
  p = zPexCreateList( 2, 2.0, -3.0, 1.0 );
  root = zCVecAlloc( 2 );
  result = result && zm::pex::solveBH( p, root, zTOL, 0 ) && zm::pex::solveDKA( p, root, zTOL, 0 );
  zAssert( C++::zm::complex + zm::pex, result );
  zPexFree( p );
  zCVecFree( root );
}

void assert_mva()
{
  zVecList list;
  zVec mean1, mean2;
  bool result;

  zListInit( &list );
  mean1 = zVecCreateList( 2, 1.0, 2.0 );
  zVecListInsertHead( &list, mean1 );
  zVecSetElemList( mean1, 3.0, -2.0 );
  zVecListInsertHead( &list, mean1 );
  mean2 = zVecAlloc( 2 );
  result = zm::mva::meanVar( &list, mean1 ) == zVecListMeanVar( &list, mean2 ) && zVecEqual( mean1, mean2, zTOL );
  result = result && zVecElem(mean1,0) == 2 && zVecElem(mean1,1) == 0;
  result = result && zm::mva::var( &list, mean1 ) == zVecListVar( &list, mean2 );
  /* overload resolution of the versions with and without inliers (not evaluated) */
  (void)sizeof( zm::mva::ransac( mean1, &list, NULL, NULL, NULL, 2, 10, 0.1 ) );
  (void)sizeof( zm::mva::ransac( mean1, &list, NULL, NULL, NULL, 2, 10, 0.1, &list ) );
  (void)sizeof( zm::mva::ransacAuto( mean1, &list, NULL, NULL, NULL, 0.99, 0.5 ) );
  (void)sizeof( zm::mva::ransacAuto( mean1, &list, NULL, NULL, NULL, 0.99, 0.5, &list ) );
  zAssert( C++::zm::mva, result );
  zVecFreeAtOnce( 2, mean1, mean2 );
  zVecListDestroy( &list );
}

int main()
{
  assert_zm();
  assert_sf();
  assert_random();
  assert_statistics_data();
  assert_savgol();
  assert_fft();
  assert_expansion();
  assert_le_matrix();
  assert_nle_opt();
  assert_pex();
  assert_mva();
  return 0;
}

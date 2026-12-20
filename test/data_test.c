#include <zm/zm_data.h>
#include <zm/zm_savgol.h>
#include <zm/zm_fft.h>
#include <zm/zm_fourier.h>

void assert_sort(void)
{
  const int n = 1000;
  int i;
  double *data;
  bool result = true;

  data = zAlloc( double, n );
  for( i=0; i<n; i++ )
    data[i] = zRandF(-10,10);
  zDataSort( data, n );
  for( i=1; i<n; i++ )
    if( data[i-1] > data[i] ) result = false;
  free( data );
  zAssert( zDataSort, result );
}

void assert_sort_index(void)
{
  const int n = 1000;
  int i;
  double *data_org, *data, *data_sorted;
  zIndex index;
  bool result1 = true, result2;

  data_org = zAlloc( double, n );
  data = zAlloc( double, n );
  data_sorted = zAlloc( double, n );
  index = zIndexCreate( n );
  for( i=0; i<n; i++ )
    data_org[i] = data[i] = data_sorted[i] = zRandF(-10,10);
  zDataSort( data_sorted, n );
  zDataSortIndex( data, n, index );
  for( i=0; i<n; i++ ){
    if( data[zIndexElem(index,i)] != data_sorted[i] ) result1 = false;
  }
  result2 = memcmp( data, data_org, n ) == 0;
  free( data_org );
  free( data );
  free( data_sorted );
  zIndexFree( index );
  zAssert( zDataSortIndex, result1 && result2 );
}

void assert_data_select(void)
{
  const int n = 1000;
  int i;
  double *data_org, *data, *data_sorted, val;
  bool result1 = true, result2;

  data_org = zAlloc( double, n );
  data = zAlloc( double, n );
  data_sorted = zAlloc( double, n );
  for( i=0; i<n; i++ )
    data_org[i] = data[i] = data_sorted[i] = zRandF(-100,100);
  zDataSort( data_sorted, n );
  for( i=0; i<n; i++ ){
    val = zDataSelect( data, n, i );
    if( val != data_sorted[i] ) result1 = false;
  }
  result2 = memcmp( data, data_org, n ) == 0;
  free( data_org );
  free( data );
  free( data_sorted );
  zAssert( zDataSelect, result1 && result2 );
}

void assert_data_median(void)
{
  int i, n;
  double *data;
  bool result;

  data = zAlloc( double, ( n = 11 ) );
  for( i=0; i<n; i++ )
    data[i] = i;
  result = zDataMedian( data, n ) == 5;
  free( data );
  zAssert( zDataMedian (odd members case), result );

  data = zAlloc( double, ( n = 10 ) );
  for( i=0; i<n; i++ )
    data[i] = i;
  result = zDataMedian( data, n ) == 4.5;
  free( data );
  zAssert( zDataMedian (even members case), result );
}

#define FFT_TEST_N   100
#define FFT_TEST_DIM  10
/* the errors of FFT are evaluated relative to the maximum magnitude of the data or the spectrum, since
 * the rounding errors spread over all components. */
#define FFT_TEST_TOL  1.0e-13

void assert_fft(void)
{
  zFourier f;
  zVec data;
  zCVec res;
  zVec inv;
  zComplex c;
  double err, cmax;
  int i;
  bool result1 = true;
  bool result2 = true;

  zFourierAlloc( &f, FFT_TEST_DIM );
  for( i=0; i<f.n; i++ ){
    zFourierSetSinCoeff( &f, i, zRandF(-10,10) );
    zFourierSetCosCoeff( &f, i, zRandF(-10,10) );
  }
  data = zVecAlloc( FFT_TEST_N );
  res = zCVecAlloc( FFT_TEST_N );
  inv = zVecAlloc( FFT_TEST_N );
  for( i=0; i<FFT_TEST_N; i++ )
    zVecSetElemNC( data, i, zFourierVal( &f, 2*zPI*i/FFT_TEST_N ) );

  zFFT( data, res );
  for( cmax=err=0, i=0; i<FFT_TEST_DIM; i++ ){
    zComplexCreate( &c, f.cc[i], f.sc[i] );
    cmax = zMax( cmax, zComplexAbs( &c ) );
    zComplexSubDRC( &c, zCVecElemNC(res,i) );
    err = zMax( err, zComplexAbs( &c ) );
  }
  if( !( err <= FFT_TEST_TOL * cmax ) ){
    eprintf( "zFFT: relative error = %g\n", err / cmax );
    result1 = false;
  }
  zFFTInv( res, inv );
  zVecSubDRC( inv, data );
  if( !( ( err = zVecElemAbsMax( inv, NULL ) ) <= FFT_TEST_TOL * zVecElemAbsMax( data, NULL ) ) ){
    eprintf( "zFFTInv: relative error = %g\n", err / zVecElemAbsMax( data, NULL ) );
    result2 = false;
  }
  zVecFree( data );
  zCVecFree( res );
  zVecFree( inv );
  zFourierFree( &f );
  zAssert( zFFT, result1 );
  zAssert( zFFTInv, result2 );
}

void assert_fft2(void)
{
  zFourier f1, f2;
  zMat data;
  zCMat res;
  zMat inv;
  zComplex c1, c2, c;
  double err, cmax;
  int i, j;
  bool result1 = true;
  bool result2 = true;

  zFourierAlloc( &f1, FFT_TEST_DIM );
  zFourierAlloc( &f2, FFT_TEST_DIM );
  for( i=0; i<f1.n; i++ ){
    zFourierSetSinCoeff( &f1, i, zRandF(-10,10) );
    zFourierSetCosCoeff( &f1, i, zRandF(-10,10) );
    zFourierSetSinCoeff( &f2, i, zRandF(-10,10) );
    zFourierSetCosCoeff( &f2, i, zRandF(-10,10) );
  }
  data = zMatAlloc( FFT_TEST_N, FFT_TEST_N );
  res = zCMatAlloc( FFT_TEST_N, FFT_TEST_N );
  inv = zMatAlloc( FFT_TEST_N, FFT_TEST_N );
  for( i=0; i<FFT_TEST_N; i++ )
    for( j=0; j<FFT_TEST_N; j++ )
      zMatSetElemNC( data, i, j, zFourierVal( &f1, 2*zPI*j/FFT_TEST_N ) * zFourierVal( &f2, 2*zPI*i/FFT_TEST_N ) );

  zFFT2( data, res );
  for( cmax=err=0, i=0; i<FFT_TEST_DIM; i++ ){
    zComplexCreate( &c2, f2.cc[i], f2.sc[i] );
    for( j=0; j<FFT_TEST_DIM; j++ ){
      zComplexCreate( &c1, f1.cc[j], f1.sc[j] );
      zComplexCMul( &c1, &c2, &c );
      cmax = zMax( cmax, zComplexAbs( &c ) );
      zComplexSubDRC( &c, zCMatElemNC(res,i,j) );
      err = zMax( err, zComplexAbs( &c ) );
    }
  }
  if( !( err <= FFT_TEST_TOL * cmax ) ){
    eprintf( "zFFT2: relative error = %g\n", err / cmax );
    result1 = false;
  }
  zFFT2Inv( res, inv );
  zMatSubDRC( inv, data );
  if( !( ( err = zMatElemAbsMax( inv, NULL, NULL ) ) <= FFT_TEST_TOL * zMatElemAbsMax( data, NULL, NULL ) ) ){
    eprintf( "zFFT2Inv: relative error = %g\n", err / zMatElemAbsMax( data, NULL, NULL ) );
    result2 = false;
  }

  zMatFree( data );
  zCMatFree( res );
  zMatFree( inv );
  zFourierFree( &f1 );
  zFourierFree( &f2 );
  zAssert( zFFT2, result1 );
  zAssert( zFFT2Inv, result2 );
}

/* a polynomial whose dimension is not greater than that of the fitting polynomial is preserved by
 * Savitzky-Golay's smoothing. */
#define N_SG 50
void assert_smooth_sg(void)
{
  double src[N_SG], dest[N_SG], scale = 0;
  int i, w;
  bool result = true;

  for( i=0; i<N_SG; i++ ){
    src[i] = 0.01*i*i*i - 0.2*i*i + i + 3;
    if( fabs( src[i] ) > scale ) scale = fabs( src[i] );
  }
  for( w=4; w<=8; w++ ){ /* both odd and even window sizes */
    if( !zSavGol( src, N_SG, w, 3, dest ) ) result = false;
    for( i=0; i<N_SG; i++ )
      if( fabs( dest[i] - src[i] ) > zTOL * scale ) result = false;
  }
  zAssert( zSavGol, result );
  eprintf( "(the following error messages are expected.)\n" );
  zAssert( zSavGol (invalid window), !zSavGol( src, N_SG, 0, 3, dest ) && !zSavGol( src, N_SG, N_SG+1, 3, dest ) );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_sort();
  assert_sort_index();
  assert_data_select();
  assert_data_median();
  assert_smooth_sg();

  assert_fft();
  assert_fft2();
  return EXIT_SUCCESS;
}

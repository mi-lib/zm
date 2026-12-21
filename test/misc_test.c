#include <zm/zm.h>
#include <float.h>

#undef zCbrt /* test the function in the library */
#undef zFMA /* test the function in the library */

void assert_equal(void)
{
  zAssert( zEqual (ordinary case), zEqual( 1.0, 1.1, 0.1 ) );
  zAssert( zEqual (large case),    zEqual( 1.0e10, 1.1e10, 0.1 ) );
  zAssert( zEqual (huge case),    !zEqual( 1.0, HUGE_VAL, zTOL ) );
}

void assert_sgn(void)
{
  zAssert( zSgn,
    zSgn( 2.0 ) == 1 && zSgn( -2.0 ) == -1 && zSgn( 0.0 ) == 0 && zSgn( -0.0 ) == 0 &&
    zSgn( DBL_MIN*DBL_EPSILON ) == 1 && zSgn( -DBL_MIN*DBL_EPSILON ) == -1 &&
    zSgn( HUGE_VAL ) == 1 && zSgn( -HUGE_VAL ) == -1 && zSgn( NAN ) == 0 );
}

void assert_deg2rad(void)
{
  double val;

  val = zRandF( -10, 10 );
  zAssert( zDeg2Rad, zEqual( zRad2Deg( zDeg2Rad(val) ), val, zTOL ) );
  zAssert( zRad2Deg, zEqual( zDeg2Rad( zRad2Deg(val) ), val, zTOL ) );
}

void assert_is_even_odd(void)
{
  zAssert( zIsEven, zIsEven( 0 ) && zIsEven( 2 ) && zIsEven( -2 ) && !zIsEven( 1 ) );
  zAssert( zIsOdd, !zIsOdd( 0 ) && zIsOdd( 1 ) && zIsOdd( -1 ) );
}

void assert_is_max_min(void)
{
  zAssert( zIsMax,
    zIsMax( 1, NAN ) &&
    zIsMax( 1, 0 ) &&
    zIsMax( 0,-1 ) &&
    zIsMax( HUGE_VAL, 0 ) &&
   !zIsMax( NAN, 0 ) &&
   !zIsMax( 0, 1 ) &&
   !zIsMax(-1, 0 ) &&
   !zIsMax( 0, HUGE_VAL ) );
  zAssert( zIsMin,
    zIsMin( 0, NAN ) &&
    zIsMin( 0, 1 ) &&
    zIsMin(-1, 0 ) &&
    zIsMin(-HUGE_VAL, 0 ) &&
   !zIsMin( NAN, 0 ) &&
   !zIsMin( 1, 0 ) &&
   !zIsMin( 0,-1 ) &&
   !zIsMin( 0,-HUGE_VAL ) );
  zAssert( zIsAbsMax,
    zIsAbsMax( 1, NAN ) &&
    zIsAbsMax( 1, 0 ) &&
    zIsAbsMax(-1, 0 ) &&
    zIsAbsMax( HUGE_VAL, 0 ) &&
    zIsAbsMax(-HUGE_VAL, 0 ) &&
   !zIsAbsMax( NAN, 1 ) &&
   !zIsAbsMax( 0, 1 ) &&
   !zIsAbsMax( 0,-1 ) &&
   !zIsAbsMax( 0, HUGE_VAL ) &&
   !zIsAbsMax( 0,-HUGE_VAL ) );
  zAssert( zIsAbsMin,
    zIsAbsMin( 0, NAN ) &&
    zIsAbsMin( 0, 1 ) &&
    zIsAbsMin( 0,-1 ) &&
    zIsAbsMin( 0, HUGE_VAL ) &&
    zIsAbsMin( 0,-HUGE_VAL ) &&
   !zIsAbsMin( NAN, 0 ) &&
   !zIsAbsMin( 1, 0 ) &&
   !zIsAbsMin(-1, 0 ) &&
   !zIsAbsMin( HUGE_VAL, 0 ) &&
   !zIsAbsMin(-HUGE_VAL, 0 ) );
}

void assert_phase_normalize(void)
{
  zAssert( zPhaseNormalize,
    zEqual( zPhaseNormalize(3*zPI), zPI, zTOL ) &&
    zEqual( zPhaseNormalize(-zPI-zTOL), zPI, zTOL ) );
}

void assert_ceil(void)
{
  zAssert( zCeil, zCeil(0.5) == 1.0 && zCeil(-0.5) == -1.0 );
  zAssert( zRound,
    zRound( 1.499999 ) == 1.0 && zRound( 1.50000001 ) == 2.0 &&
    zRound(-1.499999 ) ==-1.0 && zRound(-1.50000001 ) ==-2.0 );
  zAssert( zFruct, zFruct( zPI, 2 ) == zPI - 2 && zFruct( zPIx2, 2 ) == zPIx2 - 6 );
}

void assert_cube_cbrt(void)
{
  double val;

  val = zRandF( 1, 10 );
  zAssert( zCbrt, zIsTiny( zCube( zCbrt( val ) ) - val ) );
}

/* zPow2Floor(x) has to be a power of two p such that |x|/p is in [1,2), including for the extreme
 * values, and zero, infinity and NaN have to be returned as they are (in absolute values). */
void assert_pow2floor(void)
{
  struct{
    double x, p;
  } *c, val[] = {
    { 1.0, 1.0 }, { 1.5, 1.0 }, { 3.0, 2.0 }, { 0.75, 0.5 }, { -5.0, 4.0 },
    { DBL_MAX, 0x1p1023 }, { DBL_MIN, DBL_MIN }, { 0x3p-1074, 0x1p-1073 }, { 0x1.3p-1060, 0x1p-1060 },
    { 0, 0 }, { -HUGE_VAL, HUGE_VAL }, { HUGE_VAL, HUGE_VAL },
  };
  double x, p;
  int i, e;
  bool result = true;

  for( c=val; c<val+sizeof(val)/sizeof(val[0]); c++ )
    if( zPow2Floor( c->x ) != c->p ){
      eprintf( "zPow2Floor(%a) = %a (expected %a)\n", c->x, zPow2Floor( c->x ), c->p );
      result = false;
    }
  if( !zIsNan( zPow2Floor( NAN ) ) ) result = false;
  for( i=0; i<1000; i++ ){
    x = zRandF(-1,1) * pow( 10, zRandF(-300,300) );
    p = zPow2Floor( x );
    if( x != 0 && !( fabs( x ) / p >= 1 && fabs( x ) / p < 2 && frexp( p, &e ) == 0.5 ) ) result = false;
  }
  zAssert( zPow2Floor, result );
}

void assert_log(void)
{
  double val;

  val = zRandF( zTOL, 1.0e10 );
  zAssert( zLog,
    zEqual( zLog(2,val), log2(val), zTOL ) &&
    zEqual( zLog(10,val), log10(val), zTOL ) );
}

void assert_permutation(void)
{
  zAssert( zPermutation (zFactorial),
    zFactorial( 3 ) == 6 &&
    zFactorial( 4 ) == 24 &&
    zFactorial( 5 ) == 120 &&
    zFactorial( 6 ) == 720 );
}

void assert_combination(void)
{
  zAssert( zCombination,
    zCombination( 2, 0 ) == 1 &&
    zCombination( 2, 1 ) == 2 &&
    zCombination( 2, 2 ) == 1 &&
    zCombination( 3, 0 ) == 1 &&
    zCombination( 3, 1 ) == 3 &&
    zCombination( 3, 2 ) == 3 &&
    zCombination( 3, 3 ) == 1 &&
    zCombination( 4, 0 ) == 1 &&
    zCombination( 4, 1 ) == 4 &&
    zCombination( 4, 2 ) == 6 &&
    zCombination( 4, 3 ) == 4 &&
    zCombination( 4, 4 ) == 1 &&
    zCombination( 5, 0 ) == 1 &&
    zCombination( 5, 1 ) == 5 &&
    zCombination( 5, 2 ) == 10 &&
    zCombination( 5, 3 ) == 10 &&
    zCombination( 5, 4 ) == 5 &&
    zCombination( 5, 5 ) == 1 );
}

void assert_combination_recursive(void)
{
  int n, i, k;
  const int testnum = 100;
  bool result = true;

  for( k=0; k<testnum; k++ ){
    n = zRandI( 1, 20 );
    i = zRandI( 0, n );
    if( !zEqual( zCombination( n, i ), zCombinationRecursive( n, i ), zTOL ) ) result = false;
  }
  zAssert( zCombination & zCombinationRecursive, result );
}

#define COMBI_MAX_N 100
void assert_combination_pascaltriangle(void)
{
  const int n = 8;
  int i, j;
  double c[COMBI_MAX_N];
  bool result = true;

  for( i=0; i<=n; i++ ){
    zCombinationSeries( i, COMBI_MAX_N, c );
    for( j=0; j<=i; j++ ){
      if( !zEqual( c[j], zCombination(i,j), zTOL ) ) result = false;
      if( !zEqual( c[j], zCombinationRecursive(i,j), zTOL ) ) result = false;
    }
  }
  zAssert( zCombinationSeries (pascal triangle), result );
}

/* error-free transformations, which are checked by independent exact computations: the rounding error
 * of a sum by Dekker's FastTwoSum, which is exact for |x| >= |y|, and that of a product by fma(). */
void assert_error_free_transformation(void)
{
  const int testnum = 10000;
  double a, b, x, y, s, p, e, u, l;
  int i, k, ex;
  bool result_add = true, result_add_fast = true, result_mul = true, result_split = true, result_fma = true;
  double c, v;

  for( i=0; i<testnum; i++ ){
    a = zRandF(-1,1) * pow( 10, zRandF(-100,100) );
    b = zRandF(-1,1) * pow( 10, zRandF(-100,100) );
    if( i % 4 == 0 ) b = -a * ( 1 + zRandF(-1,1)*1.0e-10 ); /* nearly cancelling */
    if( i % 4 == 1 ) b = a * zRandF(-1,1)*1.0e-15; /* much smaller */
    /* sum */
    s = zAdd( a, b, &e );
    if( fabs( a ) >= fabs( b ) ){ x = a; y = b; } else{ x = b; y = a; }
    if( s != a + b || e != y - ( s - x ) ) result_add = false;
    if( zAddFast( x, y, &u ) != s || u != e ) result_add_fast = false;
    /* fused multiply-add, which may be rounded twice if fma() is not available in ZM */
    c = zRandF(-1,1) * pow( 10, zRandF(-100,100) );
    if( i % 4 == 2 ) c = -a * b * ( 1 + zRandF(-1,1)*1.0e-10 ); /* nearly cancelling */
    v = fma( a, b, c );
    if( fabs( zFMA( a, b, c ) - v ) > DBL_EPSILON * fabs( v ) + 0.25 * DBL_EPSILON * DBL_EPSILON * fabs( a * b ) ) result_fma = false;
    if( zFMA( a, b, -a * b ) != fma( a, b, -a * b ) ) result_fma = false;
    /* product */
    p = zMul( a, b, &e );
    if( p != a * b || e != fma( a, b, -p ) ) result_mul = false;
    /* splitting of the mantissa into halves with at most DBL_MANT_DIG/2 significant bits */
    u = zSplitMant( a, &l );
    if( u + l != a ) result_split = false;
    for( k=0; k<2; k++ ){
      if( ( x = k == 0 ? u : l ) == 0 ) continue;
      frexp( x, &ex );
      if( fmod( ldexp( x, DBL_MANT_DIG/2 - ex ), 1 ) != 0 ) result_split = false; /* x 2^(DBL_MANT_DIG/2-ex) has to be an integer */
    }
  }
  zAssert( zAdd, result_add );
  zAssert( zAddFast, result_add_fast );
  zAssert( zFMA, result_fma );
  zAssert( zMul, result_mul );
  zAssert( zSplitMant, result_split );
}

int main(void)
{
  zRandInit();
  assert_equal();
  assert_sgn();
  assert_deg2rad();
  assert_is_even_odd();
  assert_is_max_min();
  assert_phase_normalize();
  assert_ceil();
  assert_cube_cbrt();
  assert_pow2floor();
  assert_error_free_transformation();
  assert_log();
  assert_permutation();
  assert_combination();
  assert_combination_recursive();
  assert_combination_pascaltriangle();
  return EXIT_SUCCESS;
}

/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_misc - miscellanies.
 */

#include <zm/zm_misc.h>

/* sign function. */
int zSgn(double x)
{
  return _zSgn( x );
}

/* check if a test value is less than a base value. */
bool zIsLess(double testval, double baseval)
{
  return testval < baseval;
}

/* check if a test value is greater than a base value. */
bool zIsGreater(double testval, double baseval)
{
  return testval > baseval;
}

/* check if two values are equal. */
bool zEqual(double a, double b, double tol)
{
  if( !zIsFinite( a ) || !zIsFinite( b ) ) return false;
  return zIsTol( a-b, tol*zMax( 1, zMax( fabs(a), fabs(b) ) ) );
}

/* a pair of sine and cosine values of an angle */
void zSinCos(double angle, double *s, double *c)
{
  _zSinCos( angle, s, c );
}

/* normalize phase within the range from minus pi to pi. */
double zPhaseNormalize(double angle)
{
  double s, c;

  _zSinCos( angle, &s, &c );
  return atan2( s, c );
}

/* retain phase within the given range.
 * If the range has no equivalent angle, the ends are compared with x on the circle. This also absorbs
 * round-off errors of an angle equivalent to an end, so that no tolerance is needed. */
double zPhaseRetain(double angle, double angle_min, double angle_max)
{
  double x;

  if( angle > angle_max ){
    x = angle - zPIx2 * ceil( ( angle - angle_max ) / zPIx2 );
    if( x >= angle_min ) return _zLimit( x, angle_min, angle_max );
    return angle_min - x < x - ( angle_max - zPIx2 ) ? angle_min : angle_max;
  }
  if( angle < angle_min ){
    x = angle + zPIx2 * ceil( ( angle_min - angle ) / zPIx2 );
    if( x <= angle_max ) return _zLimit( x, angle_min, angle_max );
    return x - angle_max < ( angle_min + zPIx2 ) - x ? angle_max : angle_min;
  }
  return angle;
}

/* square a value. */
double zSqr(double x){ return _zSqr(x); }

/* cube a value. */
double zCube(double x){ return _zCube(x); }

/* a non-negative integer power. */
double zPowN(double x, unsigned int n)
{
  double ret = 1;

  while( n > 0 ){
    if( n % 2 == 0 ){
      x *= x;
      n >>= 1;
    } else{
      ret *= x;
      n--;
    }
  }
  return ret;
}

/* internal division. */
double zInterDiv(double x0, double x1, double ratio)
{
  return x0 + ( x1 - x0 ) * ratio;
}

/* planer line connecting two points. */
double zLine(double x, double x0, double y0, double x1, double y1)
{
  return ( (y1-y0) * x - x0*y1-x1*y0 ) / ( x1 - x0 );
}

/* x-displacement of cycloid. */
double zCycloidX(double phase)
{
  return phase - sin( zPIx2 * phase ) / zPIx2;
}

/* y-displacement of cycloid. */
double zCycloidY(double phase)
{
  return 0.5 * ( 1 - cos( zPIx2 * phase ) );
}

/* sigmoid function. */
double zSigmoid(double x)
{
  return 1.0 / ( 1 + exp(-x) );
}

/* cubic root. */
#undef zCbrt /* zCbrt might be defined as cbrt in the header */
double zCbrt(double x)
{
#if defined( __cplusplus ) || ( defined( __STDC_VERSION__ ) && __STDC_VERSION__ >= 199901L )
  return cbrt( x );
#else
  double w;

  if( x == 0 ) return 0;
  w = ( x > 0 ) ? pow( x, 1.0/3.0 ) : -pow( -x, 1.0/3.0 );
  return 0.5 * ( w + 3.0*x / (2.0*w*w + x/w) );
#endif
}

/* the power of two 2^(e-1) such that |x| divided by it is in [1,2). */
double zPow2Floor(double x)
{
  int e;

  if( x == 0 || !_zIsFinite( x ) ) return fabs( x );
  frexp( x, &e );
  return ldexp( 1.0, e - 1 );
}

/* error-free transformation of a sum (Knuth's TwoSum). */
double zAdd(double a, double b, double *error)
{
  double s, z;

  s = a + b;
  z = s - a;
  *error = ( a - ( s - z ) ) + ( b - z );
  return s;
}

/* the factor for splitting the mantissa, which is 2^s + 1 for s = ceil(DBL_MANT_DIG/2), i.e., 2^27 + 1
 * for IEEE 754 double-precision floating-point numbers. */
#define _ZM_SPLIT_MANT_FACTOR ( (double)( 1UL << ( ( DBL_MANT_DIG + 1 ) / 2 ) ) + 1 )

/* split the mantissa of a value into the upper and the lower halves (Veltkamp's splitting). */
double zSplitMant(double a, double *lower)
{
  /* "volatile" prevents the compiler from contracting the multiplication and the subtraction */
  volatile double c;
  double upper;

  c = _ZM_SPLIT_MANT_FACTOR * a;
  upper = c - ( c - a );
  *lower = a - upper;
  return upper;
}

/* fused multiply-add. it is computed by fma(), which rounds only once by definition, if it is available
 * (C99 or C++11 and later). otherwise, a b = p + e is computed exactly by Dekker's TwoProduct, p + c =
 * s + t by TwoSum, and s + ( t + e ) is returned, in which only t + e and the last addition round.
 * if c = -p, then s = t = 0 and e is returned exactly. */
#undef zFMA /* zFMA might be defined as fma in the header */
double zFMA(double a, double b, double c)
{
#if defined( __cplusplus ) || ( defined( __STDC_VERSION__ ) && __STDC_VERSION__ >= 199901L )
  return fma( a, b, c );
#else
  /* "volatile" prevents the compiler from contracting a b with the following additions */
  volatile double p;
  double e, s, t, au, al, bu, bl;

  p = a * b;
  au = zSplitMant( a, &al );
  bu = zSplitMant( b, &bl );
  e = al * bl - ( ( ( p - au * bu ) - al * bu ) - au * bl );
  s = zAdd( p, c, &t );
  return s + ( t + e );
#endif
}

/* error-free transformation of a product. */
double zMul(double a, double b, double *error)
{
  double p;

  p = a * b;
  *error = zFMA( a, b, -p );
  return p;
}

/* error-free transformation of a sum of two values with the larger first (Dekker's FastTwoSum). */
double zAddFast(double a, double b, double *error)
{
  double s;

  s = a + b;
  *error = b - ( s - a );
  return s;
}

/* permutation. */
double zPermutation(int n, int i)
{
  double result = 1.0;

  if( i > n || i < 0 ) return 0;
  for( ; i>0; i--, n-- ) result *= n;
  return result;
}

/* factorial. */
double zFactorial(int n)
{
  return zPermutation( n, n );
}

/* combination. */
double zCombination(int n, int i)
{
  double val;
  int j;

  if( n - i < i ) i = n - i;
  if( i == 0 ) return 1;
  for( val=1.0, j=0; j<i; j++ ){
    val *= (double)( n - j ) / ( i - j );
  }
  return val;
}

/* combination (recursive version). */
double zCombinationRecursive(int n, int i)
{
  if( n <= 0 ) return 1;
  if( i == 0 || i == n ) return 1;
  if( i < 0 || i > n ) return NAN;
  return zCombinationRecursive( n-1, i-1 ) + zCombinationRecursive( n-1, i );
}

/* series of combination. */
double *zCombinationSeries(uint n, size_t size, double c[])
{
  uint i;
  int j;

  if( n >= size ){
    ZRUNERROR( ZM_ERR_OUTOFRANGE );
    return NULL;
  }
  for( i=0; i<=n; i++ ){
    c[i] = 1.0;
    for( j=i-1; j>0; j-- )
      c[j] += c[j-1];
  }
  return c;
}

/* smoothstep function. */
double zSmoothStep(double x, uint order)
{
  uint k;
  double c, val;

  if( x <= 0 ) return 0;
  if( x >= 1 ) return 1;
  for( val=0, k=0; k<=order; k++ ){
    c = zCombination( order+k, k ) * zCombination( 2*order+1, order-k ) * pow( x, k );
    val += k % 2 ? -c : c;
  }
  return val * pow( x, order+1 );
}

/* derivative of smoothstep function. */
double zSmoothStepDiff(double x, uint order)
{
  uint k;
  double c, val;

  if( x <= 0 || x >= 1 ) return 0;
  for( val=0, k=0; k<=order; k++ ){
    c = ( order + k + 1 ) * zCombination( order+k, k ) * zCombination( 2*order+1, order-k ) * pow( x, k );
    val += k % 2 ? -c : c;
  }
  return val * pow( x, order );
}

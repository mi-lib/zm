/* ZM - Z's Mathematics Toolbox
 * Copyright (C) 1998 Tomomichi Sugihara (Zhidao)
 *
 * zm_stat - statistics.
 */

#include <zm/zm_stat.h>
#include <zm/zm_sf.h>

/* basic distribution functions */

/* normal distribution. */
double zNormalDistrib(double x, double mu, double sigma)
{
  return zND / sigma * exp( -0.5 * zSqr( ( x - mu ) / sigma ) );
}

/* normal cumulative distribution. */
#define ZM_ND_CUM_MAX 200
double zNormalCumDistrib(double x, double mu, double sigma)
{
  int i;
  double x2, p, pp, t;

  x -= mu;
  x2 = zSqr( x / sigma );
  t = p = pp = x * exp(-0.5*x2) / ( sqrt(zPIx2) * sigma );
  for( i=3; i<ZM_ND_CUM_MAX; pp=p, i+=2 )
    if( ( p += ( t *= x2 / i ) ) == pp ) return 0.5 + p;
  return x > 0 ? 1.0 : 0.0;
}

/* Poisson distribution. */
double zPoissonDistrib(int x, double lambda)
{
  return exp( -lambda ) * pow( lambda, x ) / zFactorial( x );
}

/* binomial distribution. */
double zBinDistrib(int x, int n, double p)
{
  return zCombination( n, x ) * pow( p, x ) * pow( 1-p, n-x );
}

/* chi-squared distribution. */
double zChi2Distrib(double x, int k)
{
  double kd;

  kd = 0.5 * k;
  return pow(0.5,kd)*pow(x,kd-1)*exp(-0.5*x)/zGamma(kd);
}

/* chi-squared cumulative distribution. */
double zChi2CumDistrib(double x, int k)
{
  int i;
  double s, t, chi;

  if( k == 1 )
    return 2 * zNormalCumDistrib(sqrt(x),0,1) - 1;
  if( k % 2 == 1 ){
    s = t = ( chi = sqrt(x) ) * exp(-0.5*x) / sqrt(zPIx2);
    for( i=3; i<k; i+=2 )
      s += ( t *= x / i );
    return 2 * zNormalCumDistrib(chi,0,1) - 1 - 2 * s;
  }
  s = t = exp(-0.5*x);
  for( i=2; i<k; i+=2 )
    s += ( t *= x / i );
  return 1 - s;
}

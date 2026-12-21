#include <zm/zm_mva.h>

/* plane */

int q_size_plane = 2;

double y_test_plane(double x)
{
  /* plane: y = 5 ( x - 2 ) */
  return 5 * ( x - 2 );
}

double error_case_plane(const zVec q, const zVec sample, void *util)
{
  return zVecInnerProd( q, sample ) - 1;
}

zVec fit_case_plane(zVec q, zVecData *data, void *util)
{
  zMat m;
  zVec p;
  zVec sp;

  m = zMatAllocSqr( zVecSizeNC(q) );
  p = zVecAlloc( zVecSizeNC(q) );
  if( !m || !p ){
    q = NULL;
    goto TERMINATE;
  }
  zVecDataRewind( data );
  while( ( sp = zVecDataFetch( data ) ) ){
    zMatAddDyadNC( m, sp, sp );
    zVecAddDRC( p, sp );
  }
  zLESolveGauss( m, p, q );

 TERMINATE:
  zMatFree( m );
  zVecFree( p );
  return q;
}

/* parabola */

int q_size_parabola = 3;

double y_test_parabola(double x)
{
  /* parabola: y = ( x - 0.5 )^2 - 1 = x^2 - x - 0.75 */
  return zSqr( x - 0.5 ) - 1;
}

double error_case_parabola(const zVec q, const zVec sample, void *util)
{
  return zVecElemNC(q,0)*zSqr(zVecElemNC(sample,0)) +
         zVecElemNC(q,1)*zVecElemNC(sample,0) +
         zVecElemNC(q,2) - zVecElemNC(sample,1);
}

zVec fit_case_parabola(zVec q, zVecData *data, void *util)
{
  zMat m;
  zVec p, pi;
  zVec sp;

  m = zMatAllocSqr( zVecSizeNC(q) );
  p = zVecAlloc( zVecSizeNC(q) );
  pi = zVecAlloc( zVecSizeNC(q) );
  if( !m || !p || !pi ){
    q = NULL;
    goto TERMINATE;
  }
  zVecDataRewind( data );
  while( ( sp = zVecDataFetch( data ) ) ){
    zVecSetElemList( pi, zSqr(zVecElemNC(sp,0)), zVecElemNC(sp,0), 1.0 );
    zMatAddDyadNC( m, pi, pi );
    zVecCatDRC( p, zVecElemNC(sp,1), pi );
  }
  zLESolveGauss( m, p, q );

 TERMINATE:
  zMatFree( m );
  zVecFree( p );
  zVecFree( pi );
  return q;
}

void print_case(const zVec q_plane, const zVec q_parabola)
{
  printf( "plot [-10:10] 's' u 1:2 w p lt 2, (%.10g)*x+(%.10g) w l lt 7, (%.10g)*x*x+(%.10g)*x+(%.10g) w l lt 7\n", -zVecElemNC(q_plane,0)/zVecElemNC(q_plane,1), 1.0/zVecElemNC(q_plane,1), zVecElemNC(q_parabola,0), zVecElemNC(q_parabola,1), zVecElemNC(q_parabola,2) );
}

void sample_list_case(FILE *fp, zVecData *sample, double (* y_test)(double), int n, double r, double nl)
{
  zVec v;
  double x, y;
  int i;

  v = zVecAlloc( 2 );
  for( i=0; i<n; i++ ){
    y = y_test( ( x = zRandF( -10, 10 ) ) ) + zRandF(-nl,nl);
    /* an outlier model with a probability of r */
    if( zRandF(0,1) < r ) y += zRandF(-50,50);
    zVecSetElemList( v, x, y );
    zVecValueNLFPrint( fp, v );
    zVecDataAdd( sample, v ); /* a copy of v is added */
  }
  zVecFree( v );
}

void sample_list(zVecData *sample, int n, double r, double nl)
{
  FILE *fp;

  zVecDataInitList( sample );
  fp = fopen( "s", "w" );
  sample_list_case( fp, sample, y_test_plane, n, r, nl );
  sample_list_case( fp, sample, y_test_parabola, n, r, nl );
  fclose( fp );
}

#define N  300
#define R    0.2
#define NL   5.0

/* make a set of samples that are not in another set. */
zVecData *exclude(zVecData *sample, zVecData *excluded, zVecData *rest)
{
  zVec v, e;

  zVecDataClear( rest );
  zVecDataRewind( sample );
  while( ( v = zVecDataFetch( sample ) ) ){
    zVecDataRewind( excluded );
    while( ( e = zVecDataFetch( excluded ) ) )
      if( e == v ) break;
    if( !e ) zVecDataAdd( rest, v );
  }
  return rest;
}

/* RANSAC for samples that are not in another set, where inliers are saved to a new set. */
void ransac(zVec q, zVecData *sample, zVecData *excluded, zVecData *rest, zVec (* fit_fp)(zVec,zVecData*,void*), double (* error_fp)(const zVec,const zVec,void*), zVecData *inlier)
{
  exclude( sample, excluded, rest );
  zVecDataClear( inlier );
  zRANSACSaveInlierAuto( q, rest, fit_fp, error_fp, NULL, R, NL, inlier );
}

int main(int argc, char *argv[])
{
  zVecData sample, rest, inlier_plane, inlier_parabola;
  zVec q_plane, q_parabola;

  zRandInit();
  sample_list( &sample, N, R, NL );
  zVecDataInitAddrList( &rest );
  zVecDataInitAddrList( &inlier_plane );
  zVecDataInitAddrList( &inlier_parabola );
  q_plane = zVecAlloc( q_size_plane );
  q_parabola = zVecAlloc( q_size_parabola );
  /* the plane and the parabola are alternately identified from samples except inliers of the other */
  ransac( q_plane, &sample, &inlier_parabola, &rest, fit_case_plane, error_case_plane, &inlier_plane );
  ransac( q_parabola, &sample, &inlier_plane, &rest, fit_case_parabola, error_case_parabola, &inlier_parabola );
  ransac( q_plane, &sample, &inlier_parabola, &rest, fit_case_plane, error_case_plane, &inlier_plane );
  ransac( q_parabola, &sample, &inlier_plane, &rest, fit_case_parabola, error_case_parabola, &inlier_parabola );
  print_case( q_plane, q_parabola );

  zVecFree( q_plane );
  zVecFree( q_parabola );
  zVecDataDestroy( &rest );
  zVecDataDestroy( &inlier_plane );
  zVecDataDestroy( &inlier_parabola );
  zVecDataDestroy( &sample );
  return 0;
}

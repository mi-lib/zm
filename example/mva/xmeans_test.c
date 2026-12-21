#include <zm/zm_mva.h>
#include <zm/zm_rand.h>

void gen_vec(zVecList *vl, int np, int nc, double xmin, double ymin, double xmax, double ymax)
{
  int i, j;
  zVec vc;
  double xc, yc, rmax;
  double r, t;

  zListInit( vl );
  vc = zVecAlloc( 2 );
  rmax = sqrt( zSqr( xmax - xmin ) + zSqr( ymax - ymin ) ) / ( 2 * nc );
  for( i=0; i<nc; i++ ){
    xc = zRandF( xmin, xmax );
    yc = zRandF( ymin, ymax );
    for( j=0; j<np; j++ ){
      r = zRandND( NULL, 0, 0.5*rmax );
      t = zRandF( 0, zPIx2 );
      zVecSetElem( vc, 0, xc + r * cos(t) );
      zVecSetElem( vc, 1, yc + r * sin(t) );
      zVecListInsertHead( vl, vc );
    }
  }
  zVecFree( vc );
}

#define NP 1000
#define NC 10

int main(int argc, char *argv[])
{
  zVecMultiCluster mc;
  zVecClusterListCell *vcc;
  zVecList points;
  zVecData data;
  FILE *fp;
  char filename[BUFSIZ];
  int np, nc, i = 0;

  zRandInit();
  np = argc > 1 ? atoi( argv[1] ) : NP;
  nc = argc > 2 ? atoi( argv[2] ) : NC;
  gen_vec( &points, np, nc, 0, 0, 10, 10 );
  zVecDataAssignList( &data, &points );
  zVecMultiClusterInit( &mc, 2 );
  printf( "X-means completed in %d times of iteration.\n",
    zVecMultiClusterXMeansDensity( &mc, &data ) );

  zListForEach( zVecMultiClusterClusterList(&mc), vcc ){
    sprintf( filename, "%d", i++ );
    fp = fopen( filename, "w" );
    zVecClusterValueFPrint( fp, &vcc->data );
    fclose( fp );
  }
  zVecMultiClusterDestroy( &mc );
  zVecListDestroy( &points );
  return 0;
}

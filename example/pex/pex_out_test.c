#include <zm/zm_pex.h>

int main(void)
{
  double x;
  zPex p;

  p = zPexCreateList( 3, 1.0,-1.0, 3.0,-1.0 );
  zPexExprXFPrint( stderr, p );

  for( x=-2.0; x<=3.0; x+=0.01 )
    printf( "%f %f %f %f %f %f\n",
      zPexDiffVal( p, 0, x ),
      zPexDiffVal( p, 1, x ),
      zPexDiffVal( p, 2, x ),
      zPexDiffVal( p, 3, x ),
      zPexDiffVal( p, 4, x ),
      zPexDiffVal( p, 5, x ) );

  zPexFree( p );
  return 0;
}

#include <zm/zm_pex.h>

int main(void)
{
  zPex p, pd, pi;

  p = zPexCreateList( 5, 1.0,-3.0, 7.0, 3.0,-4.0, 2.0 );

  pd = zPexDiff( p );
  pi = zPexIntg( p );

  printf( "f(x) = " );
  zPexExprXPrint( p );
  printf( "f'(x) = " );
  zPexExprXPrint( pd );
  printf( "F(x) = " );
  zPexExprXPrint( pi );

  zPexFree( p );
  zPexFree( pd );
  zPexFree( pi );
  return 0;
}

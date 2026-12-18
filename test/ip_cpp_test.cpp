#include <zm/zm_ip.h>
#include <zm/zm_fourier.h>

static bool clothoid_check(const zClothoid &cl, double x0, double y0, double x1, double y1)
{
  double x, y;

  return cl.xy( 0, &x, &y ) && zIsTiny( x - x0 ) && zIsTiny( y - y0 ) &&
         cl.xy( 1, &x, &y ) && zIsTol( x - x1, 1.0e-6 ) && zIsTol( y - y1, 1.0e-6 );
}

void assert_clothoid()
{
  zClothoid cl0{ 0, 0, -0.5*zPI, 2, 1, 0.5*zPI }, cl1{ 1, 2, -0.5*zPI, 3, 3, 0.5*zPI }, cl2;

  cl2.createSegment( -1, 3, 0.2, 2, 2, -0.3 );
  zAssert( C++::zClothoid (end points), clothoid_check( cl0, 0, 0, 2, 1 ) && clothoid_check( cl1, 1, 2, 3, 3 ) && clothoid_check( cl2, -1, 3, 2, 2 ) );
}

void assert_fourier()
{
  zFourier f{ 3 }, g, empty;
  bool result, result_n = false;
  double t = 0.7;

  result = f.setCosCoeff( 0, 1 ) && f.setSinCoeff( 1, 2 ) && f.setSinCoeff( 0, 5 ) && !f.setSinCoeff( 3, 1 ) && !f.setCosCoeff( -1, 1 );
  result = result && f.sc[0] == 0 && zIsTiny( f.val( t ) - ( 1 + 2*sin(t) ) ) && zIsTiny( f.vel( t ) - 2*cos(t) ) && zIsTiny( f.acc( t ) + 2*sin(t) );
  zAssert( C++::zFourier (coefficients + val + vel + acc), result );
  zFourier h{ std::move( f ) };
  result = f.n == 0 && !f.sc && h.n == 3 && zIsTiny( h.val( t ) - ( 1 + 2*sin(t) ) );
  result = result && g.alloc( 2 ) && g.n == 2 && g.val( t ) == 0 && g.alloc( 4 ) && g.n == 4 && empty.val( t ) == 0;
  g._free();
  g._free();
  try{ zFourier e{ 0 }; } catch( std::invalid_argument & ){ result_n = true; }
  zAssert( C++::zFourier (move + alloc + free + invalid), result && g.n == 0 && result_n );
}

int main()
{
  assert_clothoid();
  assert_fourier();
  return 0;
}

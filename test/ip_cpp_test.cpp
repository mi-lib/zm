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

void assert_ip()
{
  zSeq seq;
  zIP ip1, ip2, ip3;
  zVec v1, v, w;
  double tp[] = { 0, 1, 1.5, 2.7, 3.2 }, t = 0;
  bool result;
  int i;

  zSeqInit( &seq );
  for( i=0; i<5; i++ ){
    zSeqEnqueue( &seq, zVecCreateList( 2, sin(tp[i]), cos(tp[i]) ), tp[i] - t );
    t = tp[i];
  }
  v1 = zVecCreateList( 2, 1.0, 0.0 );
  v = zVecAlloc( 2 ); w = zVecAlloc( 2 );
  zEchoOff();
  result = !ip1.typestr() && !ip1.create( seq );
  zEchoOn();
  result = result && ip1.queryAssign( "spline" ) == &ip1 && strcmp( ip1.typestr(), "spline" ) == 0 && ip1.create( seq );
  result = result && zm::ip::createSpline( ip2, seq, NULL, NULL ) && strcmp( ip2.typestr(), "spline" ) == 0;
  result = result && zVecEqual( ip1.vec( 2.0, v ), ip2.vec( 2.0, w ), zTOL );
  result = result && zm::ip::createSpline( ip3, seq, v1, NULL ) && zVecEqual( ip3.vel( 0, v ), v1, zTOL ) && zVecIsTol( ip3.acc( t, v ), zTOL );
  zAssert( C++::zIP (queryAssign + create + zm::ip::createSpline), result );
  ip1.destroy(); ip2.destroy();
  result = zm::ip::createLinear( ip1, seq ) && ip2.queryAssign( "linear" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  ip1.destroy(); ip2.destroy();
  result = result && zm::ip::createLagrange( ip1, seq ) && ip2.queryAssign( "lagrange" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  ip1.destroy(); ip2.destroy();
  result = result && zm::ip::createChebyshev( ip1, seq ) && ip2.queryAssign( "chebyshev" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  ip1.destroy(); ip2.destroy();
  result = result && zm::ip::createPCHIP( ip1, seq ) && ip2.queryAssign( "pchip" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  ip1.destroy(); ip2.destroy();
  result = result && zm::ip::createAkima( ip1, seq ) && ip2.queryAssign( "akima" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  ip1.destroy(); ip2.destroy();
  result = result && zm::ip::createModifiedAkima( ip1, seq ) && ip2.queryAssign( "modified_akima" ) && ip2.create( seq ) && zVecEqual( ip1.vec( 1.2, v ), ip2.vec( 1.2, w ), zTOL );
  zAssert( C++::zIP (zm::ip::create*), result );
  result = zm::ip::ferguson( 0, 2, 1, 3, 5, -1 ) == 1 && zm::ip::ferguson( 2, 2, 1, 3, 5, -1 ) == 5 && zm::ip::ferguson( 0.7, 2, 1, 3, 5, -1 ) == zFergusonVal( 0.7, 2, 1, 3, 5, -1 );
  zAssert( C++::zm::ip::ferguson, result );
  ip1.destroy(); ip3.destroy();
  result = ip1.queryCreate( seq, "akima" ) == &ip1 && strcmp( ip1.typestr(), "akima" ) == 0;
  result = result && zm::ip::createAkima( ip3, seq ) && zVecEqual( ip1.vec( 1.2, v ), ip3.vec( 1.2, w ), zTOL );
  zAssert( C++::zIP (queryCreate), result );
  zVecFreeAtOnce( 3, v1, v, w );
  ip1.destroy(); ip2.destroy(); ip3.destroy();
  zSeqFree( &seq );
}

int main()
{
  assert_ip();
  assert_clothoid();
  assert_fourier();
  return 0;
}

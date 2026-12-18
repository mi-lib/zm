#include <zm/zm.h>
#include <type_traits>
#include <sstream>

void assert_complex_operator()
{
  zComplex a{ 1, 2 }, b{ 3, -4 }, c;

  c = a - b;
  zAssert( C++::zComplex (binary -), c.re == -2 && c.im == 6 );
  c = a + b;
  zAssert( C++::zComplex (binary +), c.re == 4 && c.im == -2 );
}

void assert_complex_const()
{
  const zComplex a{ 3, 4 }, b{ 3, -4 }, r{ 2, 0 };
  zComplex c;

  c = -a;
  zAssert( C++::zComplex (const methods),
    c.re == -3 && c.im == -4 && a.sqrAbs() == 25 && a.abs() == 5 && a.arg() == atan2( 4, 3 ) &&
    a.conj() == b && a.isCoconj( b ) && !a.isTol() && !a.isReal() && r.isReal() && a != b && a == a &&
    zIsTiny( a.pow( 2.0 ).re + 7 ) && zIsTiny( a.pow( 2.0 ).im - 24 ) && zIsTiny( a.pow( r ).re + 7 ) &&
    zIsTiny( a.pow( 2.0, a ).im - 24 ) && zIsTiny( a.normalize().abs() - 1 ) &&
    zIsTiny( a.log( exp( 1.0 ) ).re - log( 5.0 ) ) && zIsTiny( a.log( zComplex{ exp( 1.0 ), 0 } ).re - log( 5.0 ) ) );
}

void assert_complex_equal()
{
  const zComplex a{ 1, 2 }, b{ 1 + 1.0e-14, 2 }, z{ 0, 0 }, mz{ -0.0, 0 };
  zComplex nan{ NAN, 0 };

  zAssert( C++::zComplex (== and !=), a == a && !( a == b ) && a != b && z == mz && !( nan == nan ) && nan != nan );
  zAssert( C++::zComplex (equal), a.equal( b ) && !a.equal( b, 1.0e-15 ) && !a.equal( zComplex{ 1, 2.1 } ) && a.equal( zComplex{ 1, 2.1 }, 0.2 ) );
}

void assert_complex_ostream()
{
  std::ostringstream os;

  os << zComplex{ 1, -2 } << ' ' << zComplex{ 1, 2.5 } << ' ' << zComplex{ 0, -2 } << ' ' << zComplex{ 0, -1 } << ' ' << zComplex{ 0, 1 } << ' ' << zComplex{ 3, 0 } << ' ' << zComplex{ 0, 0 };
  zAssert( C++::zComplex (operator<<), os.str() == "1-2i 1+2.5i -2i -i i 3 0" );
}

void assert_ip_copy()
{
  zAssert( C++::zIP (no copy),
    !std::is_copy_constructible<zIP>::value && !std::is_copy_assignable<zIP>::value );
}

void assert_trvelprof_const()
{
  const zTRVelProf p{ 0, 0, 1, 1, 2 };
  zAssert( C++::zTRVelProf (const methods),
    p.term() > 0 && zIsTiny( p.distance( p.term() ) - 2 ) && p.velocity( 0 ) == 0 && p.acceleration( 0.1 ) > 0 );
}

int main()
{
  assert_complex_operator();
  assert_complex_const();
  assert_complex_equal();
  assert_complex_ostream();
  assert_ip_copy();
  assert_trvelprof_const();
  return 0;
}

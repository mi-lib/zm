#include <zm/zm_ode.h>

/* x' = -y, y' = x (unit circle) */
static zVec circle(double, zVec x, void *, zVec dx)
{
  zVecSetElemNC( dx, 0,-zVecElemNC(x,1) );
  zVecSetElemNC( dx, 1, zVecElemNC(x,0) );
  return dx;
}

/* x'' = -x (harmonic oscillator) */
static zVec oscillator(double, zVec x, zVec, void *, zVec ddx)
{
  return zVecRev( x, ddx );
}

/* integrate the unit circle from t=0 to t=1, and return the error from the exact solution. */
static double circle_error(zODE &ode, bool dc)
{
  zVec x;
  int i;
  double err;

  x = zVecCreateList( 2, 1.0, 0.0 );
  ode.initHistory( 0, x );
  for( i=0; i<100; i++ )
    dc ? ode.updateDC( i*0.01, x, 0.01 ) : ode.update( i*0.01, x, 0.01 );
  err = sqrt( zSqr( zVecElemNC(x,0) - cos(1.0) ) + zSqr( zVecElemNC(x,1) - sin(1.0) ) );
  zVecFree( x );
  return err;
}

void assert_ode()
{
  bool result, result_size = false, result_method = false;

  zODE ode{ "RK4", 2, 0, circle };
  result = strcmp( ode.typestr(), "RK4" ) == 0 && ode.order == 4 && circle_error( ode, false ) < 1e-10;
  zAssert( C++::zODE (constructor + update), result );
  result = ode.queryAssign( "Euler" ) && ode.createDC( 2, 0, circle ) && circle_error( ode, true ) < 1e-5;
  result = result && ode.queryAssign( "Adams" ) && ode.create( 2, 4, circle ) && ode.order == 4 && circle_error( ode, false ) < 1e-4;
  zAssert( C++::zODE (queryAssign + create + createDC), result );
  result = ode.assignCom( &zm_ode_rk4_com ) == &ode && ode.com == &zm_ode_rk4_com && ode.order == 4 && ode.create( 2, 0, circle ) && circle_error( ode, false ) < 1e-10;
  zAssert( C++::zODE (assignCom), result );
  ode.destroy();
  ode.destroy();
  zODE empty;
  zEchoOff();
  result = empty.typestr() == NULL && !empty.create( 2, 0, circle ) && !empty.queryAssign( "rk4" );
  zEchoOn();
  zAssert( C++::zODE (destroy + without method), result );
  zEchoOff();
  try{ zODE o{ "rk4", 2, 0, circle }; } catch( std::invalid_argument & ){ result_method = true; }
  zEchoOn();
  try{ zODE o{ "RK4", 0, 0, circle }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zODE (invalid), result_method && result_size );
}

/* integrate the harmonic oscillator from t=0 to t=1, and return the error from the exact solution. */
static double oscillator_error(zODE2 &ode)
{
  zVec x, v;
  int i;
  double err;

  x = zVecCreateList( 1, 1.0 );
  v = zVecCreateList( 1, 0.0 );
  ode.initHistory( 0, x, v );
  for( i=0; i<100; i++ )
    ode.update( i*0.01, x, v, 0.01 );
  err = fabs( zVecElemNC(x,0) - cos(1.0) ) + fabs( zVecElemNC(v,0) + sin(1.0) );
  zVecFreeAtOnce( 2, x, v );
  return err;
}

void assert_ode2()
{
  bool result, result_size = false, result_method = false;

  zODE2 ode{ "Leapfrog", 1, 0, oscillator };
  result = strcmp( ode.typestr(), "Leapfrog" ) == 0 && oscillator_error( ode ) < 1e-2;
  zAssert( C++::zODE2 (constructor + update), result );
  result = ode.queryAssign( "RK4" ) && ode.create( 1, 0, oscillator ) && strcmp( ode.typestr(), "RK4" ) == 0 && oscillator_error( ode ) < 1e-9;
  result = result && ode.queryAssign( "Gear" ) && ode.create( 1, 3, oscillator ) && oscillator_error( ode ) < 1e-2;
  result = result && ode.queryAssign( "Symplectic" ) && ode.create( 1, 0, oscillator ) && oscillator_error( ode ) < 1e-2;
  zAssert( C++::zODE2 (queryAssign + create with first- and second-order methods), result );
  ode.destroy();
  ode.destroy();
  zODE2 empty;
  zEchoOff();
  result = empty.typestr() == NULL && !empty.create( 1, 0, oscillator ) && !empty.queryAssign( "leapfrog" );
  zEchoOn();
  zAssert( C++::zODE2 (destroy + without method), result );
  zEchoOff();
  try{ zODE2 o{ "leapfrog", 1, 0, oscillator }; } catch( std::invalid_argument & ){ result_method = true; }
  zEchoOn();
  try{ zODE2 o{ "Leapfrog", 0, 0, oscillator }; } catch( std::invalid_argument & ){ result_size = true; }
  zAssert( C++::zODE2 (invalid), result_method && result_size );
}

int main()
{
  assert_ode();
  assert_ode2();
  return 0;
}

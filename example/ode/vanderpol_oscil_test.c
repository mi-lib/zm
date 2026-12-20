/* van der Pol oscillator
 *   x'' - mu ( 1 - x^2 ) x' + x = 0
 * integrated as a first-order equation of ( x, x' ).
 * The state converges to a limit cycle of which the amplitude is about 2 from any initial state except
 * the origin. The equation gets stiff as mu grows; try mu = 100 with an explicit method (e.g. "RK4")
 * and an implicit method (e.g. "Radau").
 *
 * usage: vanderpol_oscil_test [mu [method [dt [x0 [v0]]]]]
 * output: t x x'
 */
#include <zm/zm.h>

#define T 50.0

zVec vanderpol(double t, zVec x, void *mu, zVec dx)
{
  zVecSetElem( dx, 0, zVecElem(x,1) );
  zVecSetElem( dx, 1, *(double *)mu * ( 1 - zSqr(zVecElem(x,0)) ) * zVecElem(x,1) - zVecElem(x,0) );
  return dx;
}

int main(int argc, char *argv[])
{
  zODE ode;
  zVec x;
  double mu, dt;
  const char *method;
  int i, n;

  mu     = argc > 1 ? atof( argv[1] ) : 1.0;
  method = argc > 2 ? argv[2] : "RK4";
  dt     = argc > 3 ? atof( argv[3] ) : 0.01;
  if( dt <= 0 ){
    ZRUNERROR( "time step has to be positive" );
    return EXIT_FAILURE;
  }
  zODEInit( &ode );
  if( !zODEQueryAssign( &ode, method ) || !zODECreate( &ode, 2, 0, vanderpol ) ) return EXIT_FAILURE;
  x = zVecCreateList( 2, argc > 4 ? atof( argv[4] ) : 0.5, argc > 5 ? atof( argv[5] ) : 0.0 );
  n = T / dt;
  for( i=0; i<=n; i++ ){
    printf( "%f %.10f %.10f\n", i*dt, zVecElem(x,0), zVecElem(x,1) );
    zODEUpdate( &ode, i*dt, x, dt, &mu );
  }
  zVecFree( x );
  zODEDestroy( &ode );
  return EXIT_SUCCESS;
}

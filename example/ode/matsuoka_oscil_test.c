/* Matsuoka oscillator: two neurons with self-adaptation inhibiting each other
 *   tr x1' = s - a y2 - x1 - b f1,  ta f1' = y1 - f1,  y1 = max( x1, 0 )
 *   tr x2' = s - a y1 - x2 - b f2,  ta f2' = y2 - f2,  y2 = max( x2, 0 )
 * where x1 and x2 are the membrane potentials, f1 and f2 are the degrees of fatigue, y1 and y2 are the
 * firing rates, s is the tonic input, tr is the rise time constant, ta is the adaptation time constant,
 * a is the strength of the mutual inhibition, and b is the strength of the self-adaptation.
 * The two neurons fire alternately, and y1 - y2 oscillates. The amplitude is proportional to s.
 *
 * usage: matsuoka_oscil_test [s [method]]
 * output: t y1 y2 y1-y2
 */
#include <zm/zm.h>

#define TR 1.0
#define TA 6.0
#define A  1.5
#define B  2.5

#define DT 0.005
#define T  100.0

#define firing_rate(x) zMax( x, 0 )

zVec matsuoka(double t, zVec x, void *s, zVec dx)
{
  double y1, y2;

  y1 = firing_rate( zVecElem(x,0) );
  y2 = firing_rate( zVecElem(x,1) );
  zVecSetElem( dx, 0, ( *(double *)s - A * y2 - zVecElem(x,0) - B * zVecElem(x,2) ) / TR );
  zVecSetElem( dx, 1, ( *(double *)s - A * y1 - zVecElem(x,1) - B * zVecElem(x,3) ) / TR );
  zVecSetElem( dx, 2, ( y1 - zVecElem(x,2) ) / TA );
  zVecSetElem( dx, 3, ( y2 - zVecElem(x,3) ) / TA );
  return dx;
}

int main(int argc, char *argv[])
{
  zODE ode;
  zVec x;
  double s, y1, y2;
  int i, n;

  s = argc > 1 ? atof( argv[1] ) : 1.0;
  zODEInit( &ode );
  if( !zODEQueryAssign( &ode, argc > 2 ? argv[2] : "RK4" ) || !zODECreate( &ode, 4, 0, matsuoka ) ) return EXIT_FAILURE;
  x = zVecCreateList( 4, 0.1, 0.0, 0.0, 0.0 ); /* asymmetric initial state */
  n = T / DT;
  for( i=0; i<=n; i++ ){
    y1 = firing_rate( zVecElem(x,0) );
    y2 = firing_rate( zVecElem(x,1) );
    printf( "%f %f %f %f\n", i*DT, y1, y2, y1 - y2 );
    zODEUpdate( &ode, i*DT, x, DT, &s );
  }
  zVecFree( x );
  zODEDestroy( &ode );
  return EXIT_SUCCESS;
}

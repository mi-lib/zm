#include <zm/zm_ode.h>

/* sample: unit circle function */
zVec dp(double t, zVec p, void *dummy, zVec v)
{
  zVecSetElem( v, 0,-zVecElem(p,1) );
  zVecSetElem( v, 1, zVecElem(p,0) );
  return v;
}

#define DT 0.5
#define T  100.0

#define N_METHOD 13

void output_all(FILE *fp, zVec *x)
{
  int i;

  for( i=0; i<N_METHOD; i++ )
    fprintf( fp, "%g %g %g ", zVecElemNC(x[i],0), zVecElemNC(x[i],1), zVecNorm(x[i])-1 );
  fprintf( fp, "\n" );
}

int main(int argc, char *argv[])
{
  zODE ode[N_METHOD];
  zVec x[N_METHOD];
  double t;
  int i;
  FILE *fp;

  /* explicit Runge-Kutta methods */
  zODEQueryAssign( &ode[0],  "Euler"  ); zODECreate( &ode[0],  2, 0, dp ); /* Euler method */
  zODEQueryAssign( &ode[1],  "Heun"   ); zODECreate( &ode[1],  2, 0, dp ); /* Heun method */
  zODEQueryAssign( &ode[2],  "RK4"    ); zODECreate( &ode[2],  2, 0, dp ); /* classical Runge-Kutta method */
  zODEQueryAssign( &ode[3],  "RKG"    ); zODECreate( &ode[3],  2, 0, dp ); /* Runge-Kutta-Gill method */
  /* embedded Runge-Kutta methods */
  zODEQueryAssign( &ode[4],  "RKF45"  ); zODECreate( &ode[4],  2, 0, dp ); /* Runge-Kutta_Fehlberg method */
  zODEQueryAssign( &ode[5],  "CK45"   ); zODECreate( &ode[5],  2, 0, dp ); /* Cash-Karp method */
  zODEQueryAssign( &ode[6],  "DP45"   ); zODECreate( &ode[6],  2, 0, dp ); /* Dormand-Prince method */
  /* predicter-corrector methods */
  zODEQueryAssign( &ode[7],  "Adams"  ); zODECreate( &ode[7],  2, 5, dp ); /* PC on AB/AM formula */
  /* implicit Runge-Kutta methods */
  zODEQueryAssign( &ode[8],  "BEuler" ); zODECreate( &ode[8],  2, 0, dp ); /* backward Euler method */
  zODEQueryAssign( &ode[9],  "Gauss"  ); zODECreate( &ode[9],  2, 0, dp ); /* Gauss method */
  zODEQueryAssign( &ode[10], "Radau"  ); zODECreate( &ode[10], 2, 0, dp ); /* Radau method */
  /* other implicit methods */
  zODEQueryAssign( &ode[11], "Gear"   ); zODECreate( &ode[11], 2, 3, dp ); /* Gear method */
  zODEQueryAssign( &ode[12], "TR"     ); zODECreate( &ode[12], 2, 0, dp ); /* trapezoidal method */

  x[0] = zVecCreateList( 2, 1.0, 0.0 );
  for( i=1; i<N_METHOD; i++ )
    x[i] = zVecClone( x[0] );
  zODEInitHistory( &ode[11], 0, x[11], NULL );

  fp = fopen( "result.dat", "w" );
  output_all( fp, x );
  for( t=0; t<T; t+=DT ){
    for( i=0; i<N_METHOD; i++ )
      zODEUpdate( &ode[i], t, x[i], DT, NULL );
    output_all( fp, x );
  }
  fclose( fp );
  for( i=0; i<N_METHOD; i++ ){
    zVecFree( x[i] );
    zODEDestroy( &ode[i] );
  }
  eprintf( "[methods] 0:Euler, 1:Heun, 2:RK4, 3:RKG, 4:RKF45, 5:CK45, 6:DP45, 7:Adams, 8:Backward-Euler, 9:Gauss(BK4), 10:Radau, 11:Gear, 12:Trapezoidal\n" );
  return 0;
}

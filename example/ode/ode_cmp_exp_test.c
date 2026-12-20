#include <zm/zm_ode.h>

#define A  100.0
#define A0 10.0

/* sample: exponential function */
zVec dp(double t, zVec p, void *dummy, zVec dp)
{
  zVecSetElem( dp, 0, -A*zVecElem(p,0) );
  return dp;
}

#define DT   0.01
#define STEP 20

#define N_METHOD 13

void output(FILE *fp, double t, zVec *x)
{
  int i;
  double a;

  a = A0*exp(-A*t);
  fprintf( fp, "%g ", a );
  for( i=0; i<N_METHOD; i++ )
    fprintf( fp, "%g %g ", zVecElem(x[i],0), zVecElem(x[i],0)-a );
  fprintf( fp, "\n" );
}

int main(void)
{
  zODE ode[N_METHOD];
  zVec x[N_METHOD];
  double t;
  int i, j;
  FILE *fp;

  /* explicit Runge-Kutta methods */
  zODEQueryAssign( &ode[0],  "Euler"  ); zODECreate( &ode[0],  1, 0, dp ); /* Euler method */
  zODEQueryAssign( &ode[1],  "Heun"   ); zODECreate( &ode[1],  1, 0, dp ); /* Heun method */
  zODEQueryAssign( &ode[2],  "RK4"    ); zODECreate( &ode[2],  1, 0, dp ); /* classical Runge-Kutta method */
  zODEQueryAssign( &ode[3],  "RKG"    ); zODECreate( &ode[3],  1, 0, dp ); /* Runge-Kutta-Gill method */
  /* embedded Runge-Kutta methods */
  zODEQueryAssign( &ode[4],  "RKF45"  ); zODECreate( &ode[4],  1, 0, dp ); /* Runge-Kutta_Fehlberg method */
  zODEQueryAssign( &ode[5],  "CK45"   ); zODECreate( &ode[5],  1, 0, dp ); /* Cash-Karp method */
  zODEQueryAssign( &ode[6],  "DP45"   ); zODECreate( &ode[6],  1, 0, dp ); /* Dormand-Prince method */
  /* predicter-corrector methods */
  zODEQueryAssign( &ode[7],  "Adams"  ); zODECreate( &ode[7],  1, 5, dp ); /* PC on AB/AM formula */
  /* implicit Runge-Kutta methods */
  zODEQueryAssign( &ode[8],  "BEuler" ); zODECreate( &ode[8],  1, 0, dp ); /* backward Euler method */
  zODEQueryAssign( &ode[9],  "Gauss"  ); zODECreate( &ode[9],  1, 0, dp ); /* Gauss method */
  zODEQueryAssign( &ode[10], "Radau"  ); zODECreate( &ode[10], 1, 0, dp ); /* Radau method */
  /* other implicit methods */
  zODEQueryAssign( &ode[11], "Gear"   ); zODECreate( &ode[11], 1, 3, dp ); /* Gear method */
  zODEQueryAssign( &ode[12], "TR"     ); zODECreate( &ode[12], 1, 0, dp ); /* trapezoidal method */

  x[0] = zVecCreateList( 1, A0 );
  for( i=1; i<N_METHOD; i++ )
    x[i] = zVecClone( x[0] );
  zODEInitHistory( &ode[11], 0, x[11], NULL );

  fp = fopen( "result.dat", "w" );
  output( fp, 0, x );
  for( i=0; i<STEP; i++ ){
    t = i * DT;
    for( j=0; j<N_METHOD; j++ )
      zODEUpdate( &ode[j], t, x[j], DT, NULL );
    output( fp, t+DT, x );
  }
  fclose( fp );
  for( i=0; i<N_METHOD; i++ ){
    zVecFree( x[i] );
    zODEDestroy( &ode[i] );
  }
  eprintf( "[methods] 0:Euler, 1:Heun, 2:RK4, 3:RKG, 4:RKF45, 5:CK45, 6:DP45, 7:Adams, 8:Backward-Euler, 9:Gauss(BK4), 10:Radau, 11:Gear, 12:Trapezoidal\n" );
  return 0;
}

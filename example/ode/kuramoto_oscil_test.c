/* synchronization of Kuramoto oscillators
 *   theta_i' = omega_i + K / N sum_j sin( theta_j - theta_i ), i = 1, ..., N
 * which is rewritten with the order parameter r e^{i psi} = 1 / N sum_j e^{i theta_j} as
 *   theta_i' = omega_i + K r sin( psi - theta_i ).
 * The natural frequencies omega_i are distributed by the Lorentzian distribution with the half width
 * GAMMA centered at zero, for which r in the steady state is known to be
 *   r = sqrt( 1 - Kc / K ) for K > Kc = 2 GAMMA, and r = 0 otherwise
 * in the limit of N -> infinity. The oscillators are not synchronized for weak coupling, and get
 * synchronized more as K grows beyond Kc.
 *
 * usage: kuramoto_oscil_test [K [N]]
 * output: t r psi
 *   time history of the order parameter from random initial phases.
 *
 * usage: kuramoto_oscil_test sweep [N]
 * output: K r (simulated) r (theoretical)
 *   order parameter in the steady state averaged over the latter half of the simulation for K = 0 to 4Kc.
 */
#include <zm/zm.h>

#define GAMMA 0.5
#define DT    0.02
#define T     100.0

typedef struct{
  int n;       /* number of oscillators */
  double k;    /* coupling strength */
  zVec omega;  /* natural frequencies */
} kuramoto_t;

/* order parameter */
double order_param(zVec theta, double *psi)
{
  double c = 0, s = 0;
  int i;

  for( i=0; i<zVecSizeNC(theta); i++ ){
    c += cos( zVecElemNC(theta,i) );
    s += sin( zVecElemNC(theta,i) );
  }
  c /= zVecSizeNC(theta);
  s /= zVecSizeNC(theta);
  *psi = atan2( s, c );
  return sqrt( c*c + s*s );
}

zVec kuramoto(double t, zVec theta, void *util, zVec dtheta)
{
  kuramoto_t *kura;
  double r, psi;
  int i;

  kura = (kuramoto_t *)util;
  r = order_param( theta, &psi );
  for( i=0; i<kura->n; i++ )
    zVecSetElemNC( dtheta, i, zVecElemNC(kura->omega,i) + kura->k * r * sin( psi - zVecElemNC(theta,i) ) );
  return dtheta;
}

/* natural frequencies at quantiles of the Lorentzian distribution, which are less biased than random samples */
void kuramoto_init(kuramoto_t *kura, zVec theta)
{
  int i;

  for( i=0; i<kura->n; i++ ){
    zVecSetElemNC( kura->omega, i, GAMMA * tan( zPI * ( ( i + 0.5 ) / kura->n - 0.5 ) ) );
    zVecSetElemNC( theta, i, zRandF( -zPI, zPI ) );
  }
}

/* simulate from random initial phases, and return the average of the order parameter over the latter half. */
double kuramoto_simulate(zODE *ode, kuramoto_t *kura, zVec theta, bool print)
{
  double r, psi, r_sum = 0;
  int i, n, count = 0;

  kuramoto_init( kura, theta );
  n = T / DT;
  for( i=0; i<=n; i++ ){
    r = order_param( theta, &psi );
    if( print ) printf( "%f %f %f\n", i*DT, r, psi );
    if( i >= n / 2 ){
      r_sum += r;
      count++;
    }
    zODEUpdate( ode, i*DT, theta, DT, kura );
  }
  return r_sum / count;
}

int main(int argc, char *argv[])
{
  zODE ode;
  kuramoto_t kura;
  zVec theta;
  bool sweep;
  double kc = 2 * GAMMA, r;
  int i, ret = EXIT_FAILURE;

  zRandInit();
  sweep = argc > 1 && strcmp( argv[1], "sweep" ) == 0;
  kura.k = argc > 1 && !sweep ? atof( argv[1] ) : 2 * kc;
  kura.n = argc > 2 ? atoi( argv[2] ) : ( sweep ? 500 : 1000 );
  if( kura.n <= 0 ){
    ZRUNERROR( "number of oscillators has to be positive" );
    return EXIT_FAILURE;
  }
  zODEInit( &ode );
  kura.omega = zVecAlloc( kura.n );
  theta = zVecAlloc( kura.n );
  if( !kura.omega || !theta ||
      !zODEQueryAssign( &ode, "RK4" ) || !zODECreate( &ode, kura.n, 0, kuramoto ) ) goto TERMINATE;
  if( sweep ){
    for( i=0; i<=20; i++ ){
      kura.k = 0.2 * i * kc;
      r = kuramoto_simulate( &ode, &kura, theta, false );
      printf( "%f %f %f\n", kura.k, r, kura.k > kc ? sqrt( 1 - kc / kura.k ) : 0 );
    }
  } else{
    eprintf( "K = %g (Kc = %g), theoretical r in the steady state = %g\n", kura.k, kc, kura.k > kc ? sqrt( 1 - kc / kura.k ) : 0 );
    kuramoto_simulate( &ode, &kura, theta, true );
  }
  ret = EXIT_SUCCESS;
 TERMINATE:
  zVecFree( kura.omega );
  zVecFree( theta );
  zODEDestroy( &ode );
  return ret;
}

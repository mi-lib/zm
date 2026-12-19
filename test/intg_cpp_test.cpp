#include <zm/zm_intg.h>

static double f_lin(double t){ return 2*t + 1; }
static double f_quad(double t){ return 3*t*t - 2*t + 1; }
static double F_quad(double t){ return t*t*t - t*t + t; }

void assert_intg()
{
  zIntg ir, it, iq( 1, f_quad( 0 ) ), i0;
  double t = 0, dt, s_prev, s_rect = 0;
  bool result = true, result_quad = true;

  ir.init( 0, f_lin( 0 ) );
  it.init( 0, f_lin( 0 ) );
  for(int i=0; i<10; i++ ){
    dt = 0.1 + 0.01*i; /* non-uniform steps */
    s_rect += f_lin( t ) * dt;
    t += dt;
    if( !zIsTiny( ir.rect( f_lin( t ), dt ) - s_rect ) ) result = false; /* left Riemann sum */
    if( !zIsTiny( it.trapezoid( f_lin( t ), dt ) - ( t*t + t ) ) ) result = false; /* exact for a linear function */
  }
  zAssert( C++::zIntg (rect + trapezoid), result && i0.s == 0 && i0.x0 == 0 );
  for( t=0, iq.quad( f_quad( 0.1 ), 0.1 ), t=0.1, s_prev=iq.s; t<1; ){
    dt = 0.05 + 0.1*t; /* non-uniform steps */
    iq.quad( f_quad( t+dt ), dt );
    if( !zIsTiny( iq.s - s_prev - ( F_quad( t+dt ) - F_quad( t ) ) ) ) result_quad = false; /* exact for a quadratic function after the first step */
    s_prev = iq.s;
    t += dt;
  }
  zAssert( C++::zIntg (quad), result_quad );
}

int main()
{
  assert_intg();
  return 0;
}

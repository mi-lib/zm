#include <zm/zm_opt.h>

/* constraints tangent to a circle of radius 5 centered at (5,0), which approximate the circle */
static void add_circle(zLPMegiddoDyer &lp, int n)
{
  for(int j=0; j<n; j++ ){
    double theta = zPIx2 * j / n;
    lp.addConstraint( cos(theta), sin(theta), 5 + 5*cos(theta) );
  }
}

void assert_lp_megiddo_dyer()
{
  double x1, x2, cost, x1_ans, x2_ans, cost_ans, c1, c2;
  bool result = true, result_cost = false;

  for(int i=0; i<100; i++ ){
    c1 = zRandF(-5,5);
    c2 = zRandF(1,5) * ( zRandF(-1,1) > 0 ? 1 : -1 );
    zLPMegiddoDyer lp( c1, c2 );
    add_circle( lp, 100 );
    if( !lp.solve( &x1, &x2, &cost ) || !lp.solveDirect( &x1_ans, &x2_ans, &cost_ans ) ||
        !zEqual( x1, x1_ans, 1.0e-10 ) || !zEqual( x2, x2_ans, 1.0e-10 ) || !zIsTol( c1*x1 + c2*x2 - cost, 1.0e-10 ) ||
        !zIsTol( zSqr( x1 - 5 ) + x2*x2 - 25, 0.1 ) ) result = false; /* close to the circle */
  }
  zAssert( C++::zLPMegiddoDyer (solve + solveDirect), result );
  zLPMegiddoDyer lp;
  add_circle( lp, 8 ); /* constraints before the cost function */
  eprintf( "(the following error messages are expected.)\n" );
  result = !lp.solve( &x1, &x2 ) && !lp.setCostCoefficient( 1, 0 ) && lp.cost_c1 == 0 && lp.cost_c2 == 0; /* not modified */
  result = result && lp.setCostCoefficient( 0.1, 1 ); /* the optimum is the left vertex of the bottom edge of an octagon */
  result = result && lp.solve( &x1, &x2 ) && zIsTiny( x1 - 5 + 5*tan(zPI/8) ) && zIsTiny( x2 + 5 );
  result = result && lp.setCostCoefficient( 0.1, -1 ); /* changed after constraints are added: the left vertex of the top edge */
  result = result && lp.solve( &x1, &x2 ) && zIsTiny( x1 - 5 + 5*tan(zPI/8) ) && zIsTiny( x2 - 5 );
  result = result && lp.addConstraint( 1, 0, 1 ) && lp.solve( &x1, &x2 ) && zIsTiny( x1 - 1 ); /* a constraint only on x1 */
  lp.destroy();
  lp.destroy();
  result = result && zListIsEmpty( &lp.clist ) && lp.cost_c2 == 0 && lp.x_min == -HUGE_VAL && lp.x_max == HUGE_VAL;
  zAssert( C++::zLPMegiddoDyer (order of cost function and constraints + destroy), result );
  try{ zLPMegiddoDyer l( 1, 0 ); } catch( std::invalid_argument & ){ result_cost = true; }
  zAssert( C++::zLPMegiddoDyer (invalid), result_cost );
}

int main()
{
  zRandInit();
  assert_lp_megiddo_dyer();
  return 0;
}
